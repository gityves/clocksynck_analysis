"""A470 single-cell, cancer, skin and mouse-atlas examples: E2a (lymphocytes in 9 healthy atlases), E2b (fetal organs),
E3 (cancer cells vs tumour fibroblasts, per cancer), E4 (psoriatic lesions, GSE154200) and C4 (colon and aorta cell
types against their recorded ZT).

Inputs are the old analyses' tables (A150 / A281 atlas loader, A243 fetal table, A441 genome-wide cache, A183 loader,
A273 / A279 tables), handed to `cs.compass` as pseudobulk tables. Usage:
    python e_cells.py e2a|e2b|e3|e4|c4 [--jobs 4] [--only NAME ...]
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
import warnings

from _inputs import OUT, PAPER, friction, log, run

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402

DATA = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"
EXP = PAPER / "exploratory"


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


# ---- E2a: lymphocytes ------------------------------------------------------------------------------------------
ATLAS_TISSUE = {"lung_hlca": "lung", "heart": "heart", "organ_breast": "breast", "organ_colon": "colon",
                "organ_optic_nerve": "optic nerve", "kong_ileum": "ileum", "kong_colon": "colon", "ibd_ileum": "ileum",
                "ibd_rectum": "rectum"}


def e2a(jobs, only=None):
    A281 = module("a470_a281", EXP / "A281_lymphocyte_clock/scripts/score_a281.py")
    A150 = A281.A150
    A150.ATLASES.update(A281.ATLASES)
    for name, tissue in ATLAS_TISSUE.items():
        if only and name not in only:
            continue
        A = A150.load_atlas(name, None, 0)
        pb = A["pb"].reset_index(drop=True)
        log(f"E2a {name}: {pb.donor.nunique()} donors, {pb.compartment.nunique()} compartments; A17 anchors "
            f"{A['anchors']}")
        run(f"e2a_{name}", pb, tissue=tissue, anchors="auto", sampling="hospital hours", n_jobs=jobs)


# ---- E2b: fetal organs -----------------------------------------------------------------------------------------

def read_wide(path, chunk=4000):
    """A 204-row x 88,885-column parquet costs > 20 GB through pandas (per-column overhead): read it in column chunks,
    keeping genes with mean count >= 1 (the A243 rule for the companion gene sets) and every clock gene."""
    import pyarrow.parquet as pq
    from clocksync import gtex
    f = pq.ParquetFile(path)
    names = [n for n in f.schema_arrow.names if n != "__index_level_0__"]
    clock = set(gtex().genes)
    idx = f.read(columns=["__index_level_0__"]).column(0).to_pylist()
    parts = []
    for i in range(0, len(names), chunk):
        x = f.read(columns=names[i:i + chunk]).to_pandas().astype(np.float32)
        parts.append(x.loc[:, (x.mean() >= 1) | x.columns.isin(clock)])
    out = pd.concat(parts, axis=1)
    out.index = idx
    log(f"read {path}: {len(names)} genes, {out.shape[1]} kept (mean count >= 1 or clock)")
    return out


def e2b(jobs):
    pb = read_wide(f"{DATA}/natexp/fetal_organs_pooled/pseudobulk.parquet")
    s = pd.read_csv(f"{DATA}/natexp/fetal_organs_pooled/samples.csv")
    log(f"E2b: table {pb.shape}; meta columns {[c for c in pb.columns if not c.isupper()][:12]}")
    key = "id" if "id" in pb.columns else None
    if key is None:  # the parquet is indexed by the sample id
        pb = pb.reset_index().rename(columns={"index": "id"})
    pb = pb.merge(s[["id", "cohort", "organ", "fetus", "age_weeks", "depth"]].rename(columns={"depth": "depth_s"}),
                  on="id", how="inner", suffixes=("", "_s"))
    pb["donor"] = pb.fetus.astype(str) + "@" + pb.cohort.astype(str)
    pb["compartment"] = pb.organ
    pb["stratum"] = pb.cohort.astype(str)
    if "depth" not in pb.columns:
        pb["depth"] = pb.depth_s
    n = pb.groupby("donor").compartment.nunique()
    friction("E2b", "inputs", "design limit", f"compass needs >= 2 compartments per donor: {int((n == 1).sum())} of "
             f"{len(n)} fetuses carry one organ; the per-organ pattern (stage 1) would not need it")
    don = pb.drop_duplicates("donor").set_index("donor")[["age_weeks"]]
    pb = pb.drop(columns=[c for c in ("id", "cohort", "organ", "fetus", "age_weeks", "depth_s") if c in pb.columns])
    return run("e2b_fetal", pb, donors=don, adjust=["age_weeks"], anchors=None, sampling="around the clock",
               n_jobs=jobs)


# ---- E3: cancer cells ------------------------------------------------------------------------------------------

def e3_frames():
    """Per-cancer genome-wide tables (cancer cells + tumour fibroblast, endothelial, mural), built once through the
    A401 pool (`a401.pool_sources`, the A441 code path, deduplicated) and cached in output/e3_frames/."""
    d = OUT / "e3_frames"
    if (d / "donors.csv").exists():
        return d
    d.mkdir(exist_ok=True)
    U = module("a470_a401", EXP / "A401_cancer_timekeeping/scripts/a401.py")
    args = argparse.Namespace(smoke=False, genome_jobs=2, jobs=2)
    frames, donors, _ = U.pool_sources(args, d / "pool")
    donors = donors[donors.cancer.notna()].reset_index(drop=True)
    keep = list(U.ANCH) + [U.MALT]
    for c in sorted(donors.cancer.unique()):
        ids = set(donors[donors.cancer == c].donor)
        parts = [f[f.donor.isin(ids) & f.compartment.isin(keep) & (f.n_cells >= U.MIN_CELLS)] for f in frames.values()]
        parts = [p for p in parts if len(p)]
        if parts:
            pd.concat(parts, join="inner", ignore_index=True).to_parquet(d / f"{c}.parquet")
            log(f"E3 frame {c}: {sum(len(p) for p in parts)} rows")
    donors.to_csv(d / "donors.csv", index=False)
    return d


def e3(jobs, only=None):
    d = e3_frames()
    for f in sorted(d.glob("*.parquet")):
        c = f.stem
        if only and c not in only:
            continue
        pb = pd.read_parquet(f)
        mal = set(pb.donor[pb.compartment == "tumour:malignant"])
        anc = [a for a in ("tumour:fibroblast", "tumour:endothelial", "tumour:mural")
               if pb[pb.compartment == a].donor.nunique() >= 5]
        pb = pb[pb.donor.isin(mal) & pb.compartment.isin(anc + ["tumour:malignant"])]
        n = pb.groupby("donor").compartment.nunique()
        pb = pb[pb.donor.isin(n.index[n >= 2])]
        both = pb[pb.compartment == "tumour:malignant"].donor.nunique()
        if both < 10 or len(anc) < 2:
            log(f"E3 {c}: {both} patients, anchors {anc}: skipped (old A441 needs >= 10 patients)")
            continue
        log(f"E3 {c}: {both} patients, anchors {anc}, {pb.shape[1]} columns, strata {pb.stratum.nunique()}")
        try:
            run(f"e3_{c}", pb, anchors=anc, sampling="hospital hours", n_jobs=jobs)
        except Exception as e:  # noqa: BLE001
            friction("E3", f"run {c}", "error", f"{type(e).__name__}: {e}"[:400])


# ---- E4: psoriatic lesions -------------------------------------------------------------------------------------

def e4(jobs):
    sys.path.insert(0, str(EXP / "scouts_2026-11-01/prep_gse154200/scripts"))
    A183 = module("a470_a183", EXP / "A183_skin_gse154200/scripts/score_a183.py")
    s = A183.load()
    ps = s[s.diagnosis == "psoriasis"].copy()
    pb = ps.rename(columns={"unit": "donor", "condition": "compartment", "cohort": "stratum"}).drop(columns="diagnosis")
    pb = pb.reset_index(drop=True)
    log(f"E4: {pb.donor.nunique()} persons, strata {sorted(pb.stratum.unique())}")
    friction("E4", "inputs", "note", "paired lesion / non-lesion biopsies enter compass as two compartments of one "
             "donor; with two compartments the host is the pair itself (no anchor beyond the reference)")
    friction("E4", "stage 3", "design limit", "anchors=['nonlesional'] (the reference of the pair) stops compass at "
             "stage 3 ('anchored estimates need >= 2 anchor compartments') before the `pairs` stage; rerun with a free "
             "host (anchors=None)")
    return run("e4_psoriasis_gse154200", pb, anchors=None, pairs={"lesional": "nonlesional"},
               sampling="hospital hours", n_jobs=jobs)


# ---- C4: colon and aorta cell types ----------------------------------------------------------------------------

def c4(jobs, only=None):
    from common import data
    if not only or "colon" in only:
        A273 = module("a470_a273", EXP / "A273_pairwise_offset_truth/scripts/score_a273.py")
        pb, donors = data.load("colon_chrono_genome")
        donors = donors.set_axis(donors.index.astype(str))
        for arm in A273.ARMS:
            t = A273.arm_table(pb, donors, arm)
            log(f"C4 colon {arm}: {t.donor.nunique()} mice, {t.compartment.nunique()} compartments, {t.shape[1]} cols")
            run(f"c4_colon_{arm}", t, donors=donors.loc[sorted(t.donor.unique())], anchors=None, times="zt",
                sampling="around the clock", species="mouse", n_jobs=jobs)
    if not only or "aorta" in only:
        A279 = module("a470_a279", EXP / "A279_aorta_pairwise_truth/scripts/score_a279.py")
        tabs = A279.tables()
        t, don, need = tabs["aligned"]
        log(f"C4 aorta aligned: {t.donor.nunique()} libraries, {t.compartment.nunique()} compartments")
        run("c4_aorta_aligned", t, donors=don, anchors=None, times="zt", sampling="around the clock", species="mouse",
            gene_sets=False, n_jobs=jobs)


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["e2a", "e2b", "e3", "e4", "c4"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    limit_threads(1 if a.jobs > 1 else 4)
    f = {"e2a": e2a, "e2b": e2b, "e3": e3, "e4": e4, "c4": c4}[a.which]
    f(a.jobs, a.only) if a.which in ("e2a", "e3", "c4") else f(a.jobs)
