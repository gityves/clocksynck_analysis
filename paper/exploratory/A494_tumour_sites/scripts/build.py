"""A494 data build (BLIND: no clock-gene statistic of any kind; only cell typing and summed counts).

Per patient x tumour SITE (region / lesion) x unit pseudobulks of patients with >= 2 tumour sites, for a test of whether the
cancer cells at two sites of one patient share a clock state. Units follow A441 / A486:
  cancer       tumour epithelial cells (marker rule `cancer_common.compartments`); where stored copy-number calls exist for
               the sample (`a423.stored_calls`), only the cells called malignant; where the authors' labels are the typing
               (SPECTRUM / Census copies, GSE167036) the authors' epithelial / malignant cells
  fibroblast, endothelial, myeloid
Rules: sorted fractions (CD45+ / CD45-), library replicates and cells / nuclei of one site are merged into one site; treated
samples and low-depth samples are kept and flagged (`treated`, `median_umi`), filtering is done later; fluids (ascites,
pleural effusion) are excluded for SPECTRUM and pleural effusion, kept and flagged `fluid` for the gastric peritoneal
ascites of GSE239676.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A494_tumour_sites/scripts/build.py --jobs 3
-> output/cache/sites_<source>.parquet, output/build/{patients.csv,errors.csv,summary.md}
"""
from __future__ import annotations

import argparse
import gc
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
A401 = PAPER / "exploratory/A401_cancer_timekeeping"
sys.path.insert(0, str(A401 / "scripts"))
sys.path.insert(0, str(A401 / "build_geo"))
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "common" / "datasets"))
import anndata  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
import scipy.io  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical, read_counts  # noqa: E402

OUT = HERE.parents[1] / "output"
CACHE = OUT / "cache"
DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
NEW = DATA / "tumour_sites"
MIN_CELLS = 20
UNITS = ("cancer", "fibroblast", "endothelial", "myeloid")
UNIT_OF = {"epithelial": "cancer", "fibroblast": "fibroblast", "endothelial": "endothelial", "myeloid": "myeloid"}
ALIAS = {"mskspectrumallcell_b252b015": "SRP329496"}  # same patients; the pool keeps the scBaseCount copy
META = ["donor", "source", "patient", "site", "site_class", "unit", "stratum", "n_cells", "depth", "median_umi", "treated",
        "fluid", "cancer_def", "n_samples"]


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- accumulator -------------------------------------------------------------------------------------------------------

class Acc:
    """Summed raw counts per (patient, site, unit) on one canonical-symbol gene axis."""

    def __init__(self, source):
        self.source, self.ids, self.names, self.rows = source, {}, [], {}

    def gene_ids(self, sym):
        out = []
        for s in sym:
            c = canonical(str(s))
            if c not in self.ids:
                self.ids[c] = len(self.names)
                self.names.append(c)
            out.append(self.ids[c])
        return np.array(out)

    def add(self, X, sym, umi, patient, site, unit, stratum="", treated=False, cancer_def="", sample=""):
        """X cells x genes counts; patient / site / unit per cell (unit None = skipped); scalars for the rest."""
        X = sp.csr_matrix(X)
        gi = self.gene_ids(sym)
        n = len(self.names)
        P = sp.csr_matrix((np.ones(len(gi), np.float32), (np.arange(len(gi)), gi)), shape=(len(gi), n))
        umi = np.asarray(umi, float)
        patient, site, unit = (np.asarray(v, object) for v in (patient, site, unit))
        cdef = np.broadcast_to(np.asarray(cancer_def, object), unit.shape)
        ok = np.array([u is not None for u in unit])
        key = pd.Series(list(zip(patient[ok], site[ok], unit[ok])))
        idx = np.flatnonzero(ok)
        for k, g in key.groupby(key, sort=False):
            i = idx[g.index.to_numpy()]
            vec = np.asarray((X[i].sum(0) @ P)).ravel().astype(np.float64)
            r = self.rows.get(k)
            if r is None:
                r = self.rows[k] = dict(vec=np.zeros(n), umi=[], n=0, chem={}, treated=False, cdef=set(), samples=set())
            if len(r["vec"]) < n:
                r["vec"] = np.pad(r["vec"], (0, n - len(r["vec"])))
            r["vec"] += np.pad(vec, (0, n - len(vec)))
            r["umi"].append(umi[i])
            r["n"] += len(i)
            r["chem"][stratum] = r["chem"].get(stratum, 0) + len(i)
            r["treated"] |= bool(treated)
            if k[2] == "cancer":
                r["cdef"] |= set(np.unique(cdef[i]).tolist())
            r["samples"].add(sample)

    def frame(self, cancer_of, site_class, fluid=lambda s: False):
        recs, mat = [], []
        n = len(self.names)
        for (p, s, u), r in self.rows.items():
            if r["n"] < MIN_CELLS:
                continue
            umi = np.concatenate(r["umi"])
            chem = max(r["chem"], key=r["chem"].get)
            recs.append(dict(donor=f"{self.source}|{p}", source=self.source, patient=p, site=s, site_class=site_class(s), unit=u,
                             stratum=f"{self.source}|{chem}" if chem != "" else f"{self.source}|", n_cells=r["n"],
                             depth=float(umi.sum()), median_umi=float(np.median(umi)), treated=r["treated"], fluid=bool(fluid(s)),
                             cancer_def="+".join(sorted(r["cdef"])) if u == "cancer" else "marker", n_samples=len(r["samples"])))
            mat.append(np.pad(r["vec"], (0, n - len(r["vec"]))).astype(np.float32))
        if not recs:
            return None
        F = pd.concat([pd.DataFrame(recs), pd.DataFrame(np.vstack(mat), columns=self.names)], axis=1)
        # keep patients with >= 2 sites having >= MIN_CELLS cancer cells
        ns = F[F.unit == "cancer"].groupby("donor").site.nunique()
        F = F[F.donor.isin(ns[ns >= 2].index)].reset_index(drop=True)
        F["cancer"] = F.donor.map(lambda d: cancer_of(d))
        cols = META + ["cancer"] + self.names
        return F[cols] if len(F) else None


def marker_units(X, sym, umi, min_genes=0):
    """Marker-rule units. min_genes > 0: use only the marker groups with at least that many genes on the matrix (gene-reduced
    releases such as GSE239676 lack all fibroblast / mural / mast markers)."""
    from cancer_common.compartments import MARKERS, marker_compartments
    have = {canonical(g) for g in sym}
    markers = {k: v for k, v in MARKERS.items() if sum(canonical(g) in have for g in v) >= min_genes}
    comp = marker_compartments(X, np.asarray(sym), np.asarray(umi, float), markers=markers)
    return np.array([UNIT_OF.get(c) for c in comp], object), comp


def call_patients(calls, pairs):
    """Patients whose every sample (pairs of (patient, sample)) has stored copy-number calls: only for them is cancer = called
    malignant, so that all sites of a patient share one definition (marker epithelial for the others)."""
    if calls is None:
        return set()
    have = set(calls.index.get_level_values(0))
    by = {}
    for p, smp in pairs:
        by.setdefault(p, set()).add(smp)
    return {p for p, ss in by.items() if ss <= have}


def apply_calls(unit, comp, calls, sample, bcs, use=True):
    """Cancer = marker epithelial cells; called malignant where the patient's samples all have stored calls (`use`).
    Returns (unit, cancer_def per cell)."""
    cdef = np.full(len(unit), "marker_epithelial", object)
    if use and calls is not None and sample in calls.index.get_level_values(0):
        m = calls.reindex(pd.MultiIndex.from_arrays([np.full(len(bcs), sample), np.asarray(bcs).astype(str)]))
        mal = m.cnv_call.to_numpy(object) == "malignant"
        epi = comp == "epithelial"
        unit = unit.copy()
        unit[epi & ~mal] = None
        cdef[:] = "cnv_malignant"
    return unit, cdef


# ---- source configurations ---------------------------------------------------------------------------------------------

def _sfx(o):
    return o["sample"].astype(str).str.split("_", n=1).str[1]


H5 = {  # source -> dict(path, types, site(obs) -> Series|None, cls(site) -> class)
    "GSE184362": dict(path=DATA / "geo/GSE184362/GSE184362.h5ad", types=("tumour", "lymph_node", "metastasis"),
                      site=lambda o: _sfx(o).map({"T": "primary", "LeftLN": "LN left", "RightLN": "LN right", "SC": "subcutaneous"}),
                      cls=lambda s: "primary" if s == "primary" else "metastasis"),
    "GSE167297": dict(path=DATA / "geo/GSE167297/GSE167297.h5ad", types=("tumour",), site=lambda o: o.tumour_layer.astype(str),
                      cls=lambda s: "region"),
    "GSE200972": dict(path=DATA / "geo/GSE200972/GSE200972.h5ad", types=("tumour",), site=lambda o: "T" + o.lesion.astype(str),
                      cls=lambda s: "lesion"),
    "GSE164789": dict(path=DATA / "geo/GSE164789/GSE164789.h5ad", types=("tumour",), site=lambda o: o.lesion.astype(str),
                      cls=lambda s: "lesion"),
    "GSE308103": dict(path=DATA / "a226/GSE308103/GSE308103.h5ad", types=("tumour",), site=lambda o: o["sample"].astype(str),
                      cls=lambda s: "region"),
    "GSE183904": dict(path=DATA / "geo/GSE183904/GSE183904.h5ad", types=("tumour", "metastasis"),
                      site=lambda o: np.where(o.sample_type == "tumour", "primary gastric", "peritoneum"),
                      cls=lambda s: "primary" if s == "primary gastric" else "metastasis"),
    "GSE293189": dict(path=DATA / "geo/GSE293189/GSE293189.h5ad", types=("tumour",),
                      site=lambda o: o.histology.astype(str) + " " + o.tissue_label.astype(str), cls=lambda s: "region"),
    "RCC_5af90777": dict(path=DATA / "a226/RCC_5af90777/RCC_5af90777.h5ad", types=("tumour",),
                         site=lambda o: "region " + o.region.astype(str), cls=lambda s: "region"),
    "GSE144735": dict(path=DATA / "geo/GSE144735/GSE144735.h5ad", types=("tumour", "border"), site=lambda o: o.sample_type.astype(str),
                      cls=lambda s: "region"),
    "GSE178341": dict(path=DATA / "geo/GSE178341/GSE178341.h5ad", types=("tumour",), site=lambda o: o.specimen.astype(str),
                      cls=lambda s: "region"),
    "GSE181919": dict(path=DATA / "geo/GSE181919/GSE181919.h5ad", types=("tumour", "lymph_node", "other"),
                      site=lambda o: o.tissue_label.astype(str).where(o.tissue_label.astype(str).isin(["CA", "LN", "LP"])),
                      cls=lambda s: {"CA": "primary", "LN": "metastasis"}.get(s, "lesion")),
    "GSE131907": dict(path=DATA / "geo/GSE131907/GSE131907.h5ad", types=("tumour", "lymph_node", "metastasis", "other"),
                      site=lambda o: o.sample_origin.astype(str).where(o.sample_origin.astype(str).isin(["tLung", "tL/B", "mLN", "mBrain", "PE"])),
                      cls=lambda s: "primary" if s in ("tLung", "tL/B") else "metastasis", fluid=lambda s: s == "PE"),
}
GEO_RAW = {  # raw GEO builds through a423.geo_samples: site from the sample name
    "GSE191288": (lambda sample: sample[-1], lambda s: "region"),
    "GSE155698": (lambda sample: sample.split("TISSUE_")[-1], lambda s: "region"),
}
SCBC = {  # scBaseCount studies (a388 units): site from the inventory
    "ERP149257": dict(site=lambda r: "region " + str(r.sample_title)[-1], cls=lambda s: "region"),
    "ERP156718": dict(site=lambda r: ("central margin" if "central" in str(r.arc_tissue) else
                                      "subpleural margin" if "subpleural" in str(r.arc_tissue) else None), cls=lambda s: "region"),
}
CENSUS = {"mskspectrumallcell_b252b015": "OV", "combinedsamples_576f193c": "LUAD", "thesinglecelllungc_1e6a6ef9": "LUAD",
          "frozensamples_34f5307e": "BRCA"}
CANCER_DEFAULT = {"GSE239676": "STAD", "GSE167036": "BRCA", "GSE131907": "lung_mixed", "GSE200972": "lung_mixed",
                  "GSE184362": "THCA", "GSE183904": "STAD", "RCC_5af90777": "kidney_unspecified", "ERP156718": "lung_mixed"}


def donors_table():
    d = pd.read_csv(A401 / "output/a441/cache/donors.csv")
    return d


def cancer_lookup(source, donors):
    by = dict(zip(donors.donor, donors.cancer))
    mode = donors[donors.source == source].cancer.mode()
    default = CANCER_DEFAULT.get(source) or (mode.iloc[0] if len(mode) else CENSUS.get(source, ""))
    return lambda d: by.get(d, default)


# ---- builders -------------------------------------------------------------------------------------------------------------

def build_h5ad(source, cfg, donors):
    import a423 as S
    calls = S.stored_calls(source)
    o = anndata.read_h5ad(cfg["path"], backed="r").obs.copy()
    o["patient"] = o.patient.astype(str)
    o["_site"] = pd.Series(np.asarray(cfg["site"](o), object), index=o.index)
    sel = (o.sample_type.isin(cfg["types"]) & o._site.notna() & o.patient.ne("")).to_numpy()
    ns = o[sel].groupby("patient", observed=True)._site.nunique()
    sel = sel & o.patient.isin(ns[ns >= 2].index).to_numpy()
    log(source, "cells selected", int(sel.sum()), "patients", int((ns >= 2).sum()))
    idx = np.flatnonzero(sel)
    a = read_counts(cfg["path"])
    X = a.X[idx]
    sym = a.var_names.astype(str).to_numpy()
    del a
    gc.collect()
    ob = o.iloc[idx]
    umi = ob.total_umi.to_numpy(float)
    unit, comp = marker_units(X, sym, umi)
    acc = Acc(source)
    chem = ob["chemistry"].astype(str).to_numpy() if "chemistry" in ob else np.full(len(ob), "")
    treated = (ob.treatment.astype(str) == "treated").to_numpy() if "treatment" in ob else np.zeros(len(ob), bool)
    smp = ob["sample"].astype(str).to_numpy()
    bcs = ob.index.astype(str).to_numpy()
    usec = call_patients(calls, set(zip(ob.patient, smp)))
    for s in pd.unique(smp):
        i = np.flatnonzero(smp == s)
        u, cd = apply_calls(unit[i], comp[i], calls, s, bcs[i], use=ob.patient.iloc[i[0]] in usec)
        acc.add(X[i], sym, umi[i], ob.patient.to_numpy()[i], ob._site.to_numpy()[i], u, stratum=chem[i[0]],
                treated=treated[i[0]], cancer_def=cd, sample=s)
    return acc.frame(cancer_lookup(source, donors), cfg["cls"], fluid=cfg.get("fluid", lambda s: False))


def build_geo_raw(source, donors):
    import a423 as S
    sitefn, cls = GEO_RAW[source]

    class All:
        def __contains__(self, x):
            return True
    calls = S.stored_calls(source)
    acc = Acc(source)
    smps = S.geo_samples(source, All())
    usec = call_patients(calls, {(p, s_) for s_, p, _ in smps})
    for sample, patient, load in smps:
        X, _g, umi, comp, bcs, sym = load()
        unit = np.array([UNIT_OF.get(c) for c in comp], object)
        u, cd = apply_calls(unit, comp, calls, sample, bcs, use=patient in usec)
        n = len(umi)
        acc.add(X, sym, umi, np.full(n, patient, object), np.full(n, sitefn(sample), object), u, cancer_def=cd, sample=sample)
        del X
        gc.collect()
    return acc.frame(cancer_lookup(source, donors), cls)


def build_scbc(source, donors):
    import a423 as S
    cfg = SCBC[source]
    S.B.K.install()
    inv = pd.read_csv(DATA / "inventory/inventory_samples.csv", low_memory=False)
    inv = inv[inv.study == source].set_index("srx")
    calls = S.stored_calls(source)
    us, _ = S.B.L.ST.units(source)
    acc = Acc(source)
    us = [u_ for u_ in us if u_[2] == "tumour" and u_[0] in inv.index and cfg["site"](inv.loc[u_[0]]) is not None]
    usec = call_patients(calls, {(u_[1], u_[0]) for u_ in us})
    for sample, patient, kind, load, chem, _n in us:
        site = cfg["site"](inv.loc[sample])
        X, _g, umi, comp, bcs, sym = load()
        unit = np.array([UNIT_OF.get(c) for c in comp], object)
        u, cd = apply_calls(unit, comp, calls, sample, bcs, use=patient in usec)
        n = len(umi)
        acc.add(X, sym, umi, np.full(n, patient, object), np.full(n, site, object), u, stratum=chem, cancer_def=cd, sample=sample)
    return acc.frame(cancer_lookup(source, donors), cfg["cls"])


def build_census(source, donors):
    """Census pseudobulks (donor x sample-tissue x author compartment), genome-wide summed counts; site = tissue_general;
    rows whose tissue lists ascitic fluid are dropped (fluids are not solid tumour sites)."""
    f = DATA / f"cellxgene_tumour_a401/{source}.parquet"
    names = pq.read_schema(f).names
    gene0 = names.index("obs_raw_sum") + 1 if "obs_raw_sum" in names else 12
    meta = names[:gene0]
    m = pq.read_table(f, columns=meta).to_pandas()
    keep = m.compartment.str.startswith("tumour:") & ~m.tissue.astype(str).str.contains("ascit", case=False)
    m = m[keep]
    ns = m.groupby("donor").tissue_general.nunique()
    m = m[m.donor.isin(ns[ns >= 2].index)]
    log(source, "census rows", len(m), "patients", m.donor.nunique())
    tbl = pq.read_table(f, columns=names[gene0:]).to_pandas().loc[m.index].to_numpy(np.float32)
    acc = Acc(source)
    gi = acc.gene_ids(names[gene0:])
    organ = {"OV": {"ovary", "fallopian tube", "uterus"}, "LUAD": {"lung"}, "BRCA": {"breast"}}
    cancer = CENSUS[source]
    comp_unit = {"tumour:epithelial": "cancer", "tumour:fibroblast": "fibroblast", "tumour:endothelial": "endothelial",
                 "tumour:myeloid": "myeloid"}
    for k, (_, r) in enumerate(m.iterrows()):
        u = comp_unit.get(r.compartment)
        if u is None:
            continue
        p = r.donor.split("|", 1)[1]
        site = str(r.tissue_general)
        rec = acc.rows.setdefault((p, site, u), dict(vec=np.zeros(len(acc.names)), umi=[], n=0, chem={}, treated=False,
                                                     cdef=set(["author_epithelial"]), samples=set(), med=[]))
        rec["vec"] += np.bincount(gi, weights=tbl[k].astype(np.float64), minlength=len(acc.names))
        rec["n"] += int(r.n_cells)
        rec["umi"].append(np.full(int(r.n_cells), float(r.median_umi)))  # per-row median repeated: weighted median across rows
        rec["chem"][str(r.stratum).split("|", 1)[-1]] = rec["chem"].get(str(r.stratum).split("|", 1)[-1], 0) + int(r.n_cells)
        rec["samples"].add(str(r.tissue))
        rec["depth"] = rec.get("depth", 0.0) + float(r.depth)
    # depth: the table's own sum of UMI (the repeated medians above are only for the median)
    org = organ.get(cancer, set())
    F = acc.frame(cancer_lookup(source, donors), lambda s: "primary" if s in org else "metastasis")
    if F is not None:
        dep = {(f"{source}|{p}", s, u): r.get("depth", np.nan) for (p, s, u), r in acc.rows.items()}
        F["depth"] = [dep.get((d, s, u), np.nan) for d, s, u in zip(F.donor, F.site, F.unit)]
        F["cancer_def"] = np.where(F.unit == "cancer", "author_epithelial", "marker")
        F["cancer_def"] = np.where(F.unit == "cancer", "author_epithelial", "author_label")
    return F


def read_mtx(path, barcodes, features):
    M = scipy.io.mmread(path).tocsr()
    if M.shape[0] == len(features) and M.shape[1] == len(barcodes):
        M = M.T.tocsr()
    assert M.shape == (len(barcodes), len(features)), M.shape
    return M


def build_gse239676(donors):
    d = NEW / "GSE239676"
    meta = pd.read_csv(d / "GSE239676_meta.tsv.gz", sep="\t", compression=None)
    bc = pd.read_csv(d / "GSE239676_barcodes.tsv.gz", header=None, sep="\t", compression=None)[0].astype(str)
    ft = pd.read_csv(d / "GSE239676_features.tsv.gz", header=None, sep="\t", compression=None)
    sym = ft.iloc[:, 1 if ft.shape[1] > 1 else 0].astype(str).to_numpy()
    log("GSE239676 meta", meta.shape, "barcodes", len(bc), "features", len(ft))
    assert len(meta) == len(bc) and (bc.str.rsplit("_", n=1).str[0].to_numpy() == meta.Sample.to_numpy()).all(), "meta / barcode order"
    tissue = meta.Tissue.map({"P": "primary", "Li": "liver metastasis", "Ov": "ovarian metastasis", "As": "peritoneal ascites"})
    sel = tissue.notna().to_numpy()
    ns = meta[sel].assign(t=tissue[sel]).groupby("Patient").t.nunique()
    sel = sel & meta.Patient.isin(ns[ns >= 2].index).to_numpy()
    X = read_mtx(d / "GSE239676_count_matrix.mtx.gz", bc, ft)
    idx = np.flatnonzero(sel)
    X = X[idx]
    umi = np.asarray(X.sum(1)).ravel()
    unit, _comp = marker_units(X, sym, umi, min_genes=2)  # fibroblast / endothelial / mural / mast markers absent
    log('GSE239676 marker groups used: epithelial, T_NK, B_plasma, myeloid')
    m = meta.iloc[idx]
    acc = Acc("GSE239676")
    acc.add(X, sym, umi, m.Patient.astype(str).to_numpy(), tissue.iloc[idx].to_numpy(), unit, stratum="10x",
            cancer_def="marker_epithelial", sample="all")
    return acc.frame(cancer_lookup("GSE239676", donors),
                     lambda s: "primary" if s == "primary" else "metastasis", fluid=lambda s: s == "peritoneal ascites")


def build_gse167036(donors):
    d = NEW / "GSE167036"
    meta = pd.read_csv(d / "GSE167036_meta_all.csv.gz")
    bc = pd.read_csv(d / "GSE167036_barcodes.csv.gz")
    bc = bc.iloc[:, -1].astype(str)
    ft = pd.read_csv(d / "GSE167036_features.csv.gz")
    sym = ft.iloc[:, -1].astype(str).to_numpy()
    log("GSE167036 meta", meta.shape, "barcodes", len(bc), "features", len(ft), "cols", ft.columns.tolist(), bc.iloc[:2].tolist(),
        meta.cell_id.iloc[:2].tolist())
    X = read_mtx(d / "GSE167036_cell_counts_matrix.mtx.gz", bc, ft)
    pos = pd.Series(np.arange(len(bc)), index=bc.to_numpy())
    meta = meta[meta.cell_id.isin(pos.index)]
    X = X[pos.loc[meta.cell_id].to_numpy()]
    umi = np.asarray(X.sum(1)).ravel()
    lab = {"Epithelial Cells": "cancer", "CAFs": "fibroblast", "TECs": "endothelial", "Macrophage": "myeloid", "DCs": "myeloid"}
    unit = meta.main_label.map(lab).to_numpy(object)
    unit = np.array([u if isinstance(u, str) else None for u in unit], object)
    site = meta.sample_type.map({"Tumor": "primary tumour", "Lymph Node": "lymph node"}).to_numpy()
    acc = Acc("GSE167036")
    acc.add(X, sym, umi, meta.patient_id.astype(str).to_numpy(), site, unit, stratum="10x", cancer_def="author_epithelial", sample="all")
    return acc.frame(cancer_lookup("GSE167036", donors), lambda s: "primary" if s == "primary tumour" else "metastasis")


# ---- driver ---------------------------------------------------------------------------------------------------------------

def run_source(source, donors):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    f = CACHE / f"sites_{source}.parquet"
    if f.exists():
        return source, len(pd.read_parquet(f, columns=["donor"])), ""
    try:
        t0 = time.time()
        if source in H5:
            F = build_h5ad(source, H5[source], donors)
        elif source in GEO_RAW:
            F = build_geo_raw(source, donors)
        elif source in SCBC:
            F = build_scbc(source, donors)
        elif source in CENSUS:
            F = build_census(source, donors)
        elif source == "GSE239676":
            F = build_gse239676(donors)
        elif source == "GSE167036":
            F = build_gse167036(donors)
        else:
            raise KeyError(source)
        if F is None:
            return source, 0, "no patient with >= 2 sites having >= 20 cancer cells"
        F.to_parquet(f, index=False)
        log(source, f"done {(time.time() - t0) / 60:.1f} min", F.donor.nunique(), "patients", len(F), "rows")
        return source, F.donor.nunique(), ""
    except Exception as e:  # noqa: BLE001
        import traceback
        traceback.print_exc()
        return source, None, f"{type(e).__name__}: {e}"[:300]


ORDER = ["mskspectrumallcell_b252b015", "GSE239676", "RCC_5af90777", "GSE191288", "GSE184362", "GSE167297", "GSE167036",
         "GSE200972", "GSE164789", "GSE308103", "GSE183904", "GSE155698", "GSE144735", "GSE178341", "ERP149257", "GSE181919",
         "GSE131907", "combinedsamples_576f193c", "thesinglecelllungc_1e6a6ef9", "GSE293189", "ERP156718", "frozensamples_34f5307e"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--collect-only", action="store_true")
    args = ap.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    (OUT / "build").mkdir(parents=True, exist_ok=True)
    donors = donors_table()
    srcs = args.only or ORDER
    errs = []
    if not args.collect_only:
        res = Parallel(n_jobs=args.jobs, return_as="generator")(delayed(run_source)(s, donors) for s in srcs)
        for s, n, e in res:
            log(f"{s}: {n} patients {e}")
            if e:
                errs.append(dict(source=s, note=e))
    prev = OUT / "build/errors.csv"
    pd.DataFrame(errs, columns=["source", "note"]).to_csv(prev, index=False)
    log("done")


if __name__ == "__main__":
    main()
