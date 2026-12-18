"""A513: registered per-cancer classification of purified cancer cells, and the pooled cross-cancer statement.

Purified cancer cells are the A423 HIGH halves (`tumour:epi_high`, the more aberrant half of each patient's tumour
epithelium, genome-wide, `A401.../output/a423/cache/split_*.parquet`). They are read with the tumour fibroblast,
endothelial and mural pseudobulks of the same patients (the de-duplicated E3 frames of A470/A478, whose cohort x
chemistry strata are used) by `cs.compass` in paper mode, one run per cancer; the classes, the cross-cancer BH and the
pools follow the registration (docs/registered_experiments.md, A513).

    python a513.py inputs                 # tables and counts only (output/inputs.csv); no statistic
    python a513.py run [--jobs 6] [--only STAD ...]   # per-cancer compass runs: output/cancer/<cancer>/
    python a513.py cohorts [--jobs 6]     # per-cohort runs for the sensitivity pool: output/cohort/<cancer>__<cohort>/
    python a513.py score                  # classes.csv, pool.csv, pool_cohorts.csv, summary.txt
"""
from __future__ import annotations

import argparse
import json
import subprocess
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

import clocksync as cs
from clocksync.config import limit_threads

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
EXP = HERE.parents[1]
SPLIT = EXP / "A401_cancer_timekeeping/output/a423/cache"
FRAMES = EXP / "A470_compass_port_check/output/e3_frames"
TARGET = "tumour:epi_high"
STROMA = ("tumour:fibroblast", "tumour:endothelial", "tumour:mural")
MIN_PATIENTS, MIN_ANCHOR, MIN_COHORT = 10, 5, 10
DETACHED_C, ANCHOR_REGIME = 0.30, 0.40  # A469 threshold; anchors' median coupling for the amplitude-2 regime (A509)
SMALL_N = 20  # below it a detached clock is missed in about 0.4 of cases (A509): "not decidable for detachment"
JOBS = 6


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def commit() -> str:
    return subprocess.run(["git", "-C", str(Path(cs.__file__).resolve().parents[2]), "rev-parse", "--short", "HEAD"],
                          capture_output=True, text=True).stdout.strip()


def split_high() -> pd.DataFrame:
    """Every A423 HIGH-half pseudobulk (genome-wide)."""
    parts = [pd.read_parquet(p) for p in sorted(SPLIT.glob("split_*.parquet"))]
    h = pd.concat([p[p.compartment == TARGET] for p in parts], join="inner", ignore_index=True)
    return h.drop(columns=["median_umi"], errors="ignore")


def table(cancer: str, high: pd.DataFrame) -> pd.DataFrame | None:
    """The compass input of one cancer: epi_high + stroma of the patients with an epi_high row, strata of the E3 frame."""
    f = FRAMES / f"{cancer}.parquet"
    if not f.exists():
        return None
    fr = pd.read_parquet(f)
    st = fr[fr.compartment.isin(STROMA)]
    h = high[high.donor.isin(set(fr.donor))].copy()
    if h.empty:
        return None
    strata = fr.drop_duplicates("donor").set_index("donor").stratum
    h["stratum"] = h.donor.map(strata)
    st = st[st.donor.isin(set(h.donor))]
    genes = sorted((set(h.columns) & set(st.columns)) - {"donor", "compartment", "stratum", "n_cells", "depth",
                                                          "median_umi"})
    meta = ["donor", "compartment", "stratum", "n_cells", "depth"]
    t = pd.concat([h[meta + genes], st[meta + genes]], ignore_index=True)
    n = t.groupby("donor").compartment.nunique()
    return t[t.donor.isin(n.index[n >= 2])].reset_index(drop=True)


def anchors_of(t: pd.DataFrame) -> list[str]:
    return [a for a in STROMA if t[t.compartment == a].donor.nunique() >= MIN_ANCHOR]


def cancers() -> list[str]:
    return sorted(p.stem for p in FRAMES.glob("*.parquet"))


def inputs() -> pd.DataFrame:
    high, rows = split_high(), []
    for c in cancers():
        t = table(c, high)
        if t is None:
            continue
        anc = anchors_of(t)
        tt = t[t.compartment == TARGET]
        coh = tt.donor.str.split("|").str[0].value_counts()  # cohort = source
        rows.append(dict(cancer=c, patients=tt.donor.nunique(), anchors=";".join(anc), n_anchors=len(anc),
                         **{f"n_{a.split(':')[1]}": t[t.compartment == a].donor.nunique() for a in STROMA},
                         cohorts=";".join(f"{k}:{v}" for k, v in coh.items()),
                         cohorts_ge10=";".join(coh.index[coh >= MIN_COHORT]),
                         read=tt.donor.nunique() >= MIN_PATIENTS and len(anc) >= 2))
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "inputs.csv", index=False)
    return df


def run_one(name: str, t: pd.DataFrame, anc: list[str], out: Path) -> None:
    t0 = time.time()
    log(f"compass {name}: {t.donor.nunique()} patients, anchors {anc}, {t.shape[1]} columns, "
        f"{t.stratum.nunique()} strata (clocksync {commit()})")
    res = cs.compass(t, donor="donor", compartment="compartment", stratum="stratum", anchors=anc,
                     sampling="hospital hours", mode="paper", seed=0, n_jobs=JOBS, out_dir=out)
    res.to_dir(out)
    log(f"compass {name}: done in {(time.time() - t0) / 60:.1f} min")


def run_cancers(only=None) -> None:
    inp, high = inputs(), split_high()
    for _, r in inp[inp.read].iterrows():
        if only and r.cancer not in only:
            continue
        out = OUT / "cancer" / r.cancer
        if (out / "reading.csv").exists():
            log(f"{r.cancer}: done, skipped")
            continue
        t = table(r.cancer, high)
        run_one(r.cancer, t, anchors_of(t), out)


def run_cohorts() -> None:
    inp, high = inputs(), split_high()
    for _, r in inp[inp.read].iterrows():
        coh = [c for c in str(r.cohorts_ge10).split(";") if c and c != "nan"]
        if len(coh) < 2:
            continue
        t = table(r.cancer, high)
        for c in coh:
            tc = t[t.donor.str.split("|").str[0] == c].reset_index(drop=True)
            anc = anchors_of(tc)
            out = OUT / "cohort" / f"{r.cancer}__{c}"
            if len(anc) < 2 or tc[tc.compartment == TARGET].donor.nunique() < MIN_COHORT:
                log(f"{r.cancer} {c}: anchors {anc}: not read")
                continue
            if (out / "reading.csv").exists():
                continue
            run_one(f"{r.cancer} {c}", tc, anc, out)


def _row(d: Path) -> dict:
    """The target's compass outputs of one run folder."""
    pat = pd.read_csv(d / "pattern.csv", index_col="compartment")
    sh = pd.read_csv(d / "shared.csv", index_col=0, header=None)[1]
    rd = pd.read_csv(d / "reading.csv", index_col="compartment") if (d / "reading.csv").exists() else None
    p, r = pat.loc[TARGET], (rd.loc[TARGET] if rd is not None and TARGET in rd.index else None)
    anc = rd[rd.anchor.astype(bool)] if rd is not None else pd.DataFrame()
    out = dict(n=int(p.n), LR=p.LR, p_LR=p.p_LR, p_LR_adj_run=p.p_LR_adj, pattern_run=p.pattern,
               p_LR_core=p.get("p_LR_core", np.nan), beats_gene_sets=bool(p.get("beats_gene_sets", False)),
               gene_sets_readable=p.get("gene_sets_readable", np.nan), bound=p.get("bound", np.nan),
               gate=str(sh.get("passes")) == "True", pairing_z=float(sh.get("pairing_z", np.nan)),
               anchors_final=";".join(anc.index), anchor_median_c=float(anc.coupling.median()) if len(anc) else np.nan)
    if r is not None:
        out.update(coupling=r.coupling, coupling_lo=r.coupling_lo, coupling_hi=r.coupling_hi,
                   rel_volume=r.get("rel_volume", np.nan), offset_h=r.offset_h, shape_limited=bool(r.get("shape_limited", False)),
                   vol_ratio=r.get("vol_ratio", np.nan), capture=r.get("capture", np.nan),
                   capture_hi=r.get("capture_hi", np.nan), p_shared=r.get("p_shared", np.nan),
                   shared_time=r.get("shared_time", ""), detached_compass=bool(r.get("detached", False)),
                   is_anchor=bool(r.anchor))
    return out


def classify(df: pd.DataFrame) -> pd.DataFrame:
    """Registered classes (first that applies), with BH over the read cancers on the target's raw LR' p and p_shared."""
    df = df.copy().infer_objects()  # rows were transposed: restore numeric / boolean columns
    for c in df.columns:
        if df[c].dtype == object:
            num = pd.to_numeric(df[c], errors="coerce")
            if num.notna().sum() == df[c].notna().sum():
                df[c] = num
    df["q_LR"] = multipletests(df.p_LR, method="fdr_bh")[1]
    ok = df.p_shared.notna() & df.gate
    df["q_shared"] = np.nan
    if ok.any():
        df.loc[ok, "q_shared"] = multipletests(df.loc[ok, "p_shared"], method="fdr_bh")[1]
    words, notes = [], []
    for _, x in df.iterrows():
        shaped = x.q_LR < 0.05
        beyond = shaped and x.beats_gene_sets
        note = []
        if not x.gate:
            w = "not readable"
        elif not shaped:
            w = "unpatterned"
        elif not beyond:
            w = "not beyond gene sets"
        elif x.shape_limited:
            w = "shape-limited"
        elif x.coupling_hi < DETACHED_C and not x.is_anchor:
            w = "detached" if x.anchor_median_c >= ANCHOR_REGIME else "detached, weak design"
        elif str(x.shared_time).startswith("shares the host's time beyond") and x.q_shared < 0.05:
            w = "coupled"
        else:
            w = "unresolved"
        if x.gate and x.n < SMALL_N and w != "detached":
            note.append("not decidable for detachment (n < 20)")
        if x.gate and str(x.shared_time).startswith("shares the host's time beyond") and w != "coupled":
            note.append(f"shares the host's time beyond gene sets (q {x.q_shared:.3g})")
        if np.isfinite(x.get("p_LR_core", np.nan)):
            note.append(f"core loop p_LR {x.p_LR_core:.3g}")
        words.append(w)
        notes.append("; ".join(note))
    df["class"], df["notes"] = words, notes
    return df


def score() -> None:
    rows = {}
    for d in sorted((OUT / "cancer").iterdir()):
        if (d / "pattern.csv").exists():
            rows[d.name] = _row(d)
    df = classify(pd.DataFrame(rows).T.rename_axis("cancer"))
    # beside: the superseded intervals (A423 purified bootstrap, A478 E3 / A509 compass on loose labels)
    a423 = pd.read_csv(EXP / "A401_cancer_timekeeping/output/a423/score/per_cancer.csv")
    a423 = a423[(a423.readout.astype(str) == "14") & (a423.target == "epi_high")].set_index("cancer")
    df["a423_c"], df["a423_lo90"], df["a423_hi90"] = (a423.coupling.reindex(df.index), a423.c_lo90.reindex(df.index),
                                                       a423.c_hi90.reindex(df.index))
    e3 = {}
    for c in df.index:
        f = EXP / "A478_full_rerun/output_a509" / f"e3_{c}" / "reading.csv"
        if f.exists():
            r = pd.read_csv(f, index_col="compartment")
            if "tumour:malignant" in r.index:
                e3[c] = dict(e3_c=r.coupling["tumour:malignant"], e3_hi=r.coupling_hi["tumour:malignant"],
                             e3_detached=bool(r.detached["tumour:malignant"]))
    df = df.join(pd.DataFrame(e3).T)
    df.to_csv(OUT / "classes.csv")
    # cross-cancer pool (runs whose gate passes)
    runs = {c: str(OUT / "cancer" / c) for c in df.index[df.gate.astype(bool)]}
    P = cs.pool(runs)
    P.reading.to_csv(OUT / "pool.csv")
    P.pattern.to_csv(OUT / "pool_pattern.csv")
    (OUT / "pool_summary.txt").write_text(P.summary())
    # per-cancer pools across cohorts (sensitivity)
    pc = []
    cdir = OUT / "cohort"
    if cdir.exists():
        by = {}
        for d in sorted(cdir.iterdir()):
            if (d / "reading.csv").exists():
                by.setdefault(d.name.split("__")[0], {})[d.name.split("__")[1]] = str(d)
        for c, rr in by.items():
            if len(rr) < 2:
                continue
            Pc = cs.pool(rr)
            if Pc.reading is not None and TARGET in Pc.reading.index:
                pc.append(dict(cancer=c, cohorts=";".join(rr), **Pc.reading.loc[TARGET].to_dict()))
            (OUT / f"pool_cohorts_{c}.txt").write_text(Pc.summary())
    pd.DataFrame(pc).to_csv(OUT / "pool_cohorts.csv", index=False)
    cols = ["n", "gate", "q_LR", "beats_gene_sets", "coupling", "coupling_lo", "coupling_hi", "anchor_median_c",
            "shape_limited", "q_shared", "class", "notes"]
    txt = [df[cols].to_string(), "", P.summary()]
    (OUT / "summary.txt").write_text("\n".join(txt))
    print("\n".join(txt))
    if TARGET in P.reading.index:
        log(f"pooled: {P.reading.loc[TARGET].to_dict()}")
    (OUT / "meta.json").write_text(json.dumps(dict(clocksync=commit(), time=time.strftime("%F %T")), indent=1))


def main():
    global JOBS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=("inputs", "run", "cohorts", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    JOBS = a.jobs
    limit_threads(1 if JOBS > 1 else 4)
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    if a.what == "inputs":
        print(inputs().to_string())
    elif a.what == "run":
        run_cancers(a.only)
    elif a.what == "cohorts":
        run_cohorts()
    else:
        score()


if __name__ == "__main__":
    main()
