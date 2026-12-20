"""A533 stage 1 (labels): per-cell labels of the A441 patients, taken from the A441 / A388 pipeline itself.

For each A441 source with scBaseCount Velocyto files, enumerate the pipeline's tumour samples (`cancer_common.studies.units`,
majority chemistry, patients of A441 `donors.csv`), label every cell as the pipeline does (`cancer_sc.build._labels`: marker
compartments; copy-number calls where the cohort's cancer-cell compartment is `tumour:malignant`), map the sample to its SRX
(scbc_full studies: the sample is the SRX; GEO studies: `inventory_samples.csv`), and keep the 16-mer barcode.
No clock-gene statistic is computed (marker compartments use non-clock genes; nothing relates patients through clock genes).

    python a533_labels.py --studies SRP567887 GSE160269 SRP327758
Output: $SCCC_DATA/scbasecount_a533/labels/<study>.parquet  (sample, srx, patient, chem, barcode, label, mal)
        output/inventory/labels_<study>_units.csv
"""
from __future__ import annotations

import argparse
import re
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(EXP / "A388_malignant_tumour_host/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
OUTD = DATA / "scbasecount_a533"
INV = HERE.parents[1] / "output" / "inventory"
DONORS = EXP / "A401_cancer_timekeeping/output/a441/cache/donors.csv"
BC = re.compile(r"[ACGT]{16}")
KEEP = {"fibroblast": "tumour:fibroblast", "endothelial": "tumour:endothelial"}


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def bare(name: str):
    m = BC.findall(str(name))
    return m[-1] if m else None


def srx_resolver(study, inv):
    """sample name (pipeline) -> SRX. Studies of scbc_full: identity. GEO: gsm, title, normalised title."""
    x = inv[(inv.study == study) | (inv.gse == study)]
    norm = lambda s: re.sub(r"[^a-z0-9]", "", str(s).lower())  # noqa: E731
    tab = {}
    for r in x.itertuples():
        for k in (r.gsm, r.sample_title, r.srx):
            if isinstance(k, str):
                tab.setdefault(k, set()).add(r.srx)
                tab.setdefault(norm(k), set()).add(r.srx)

    def f(sample):
        s = str(sample)
        cands = [s, norm(s)]
        if study == "GSE160269":  # h5ad sample 'P1T_CD45-' = GEO title 'P1T-E' (CD45neg library)
            cands.insert(0, s.replace("_CD45-", "-E"))
        for c in cands:
            for k in (c, norm(c)):
                if k in tab:
                    return sorted(tab[k])
        # fallback: the sample name contained in exactly one GEO title (e.g. 'Pt1_Deep' in 'Pt1_deep_cancer'; 'pt8' ~ 'p8')
        for c in {norm(s), re.sub(r"pt(\d)", r"p\1", norm(s))}:
            hit = {x for k, v in tab.items() if k == norm(k) and len(c) >= 4 and c in k for x in v}
            if len(hit) == 1:
                return sorted(hit)
        return []
    return f


def one(study):
    import warnings as w
    w.filterwarnings("ignore")
    from clocksync.config import limit_threads
    limit_threads(2)
    import a388 as B
    L, K = B.L, B.K
    K.install()
    don = pd.read_csv(DONORS)
    don = don[don.source == study]
    pts = set(don.id.astype(str))
    inv = pd.read_csv(DATA / "inventory/inventory_samples.csv", low_memory=False)
    res = srx_resolver(study, inv)
    out = B.cohort_table(study, None, 1)
    if isinstance(out, str):
        return study, None, None, out
    pb, _allp, mal = out
    log(study, "cancer-cell compartment:", mal, "| A441 patients", len(pts))
    us, cancer = L.ST.units(study)
    us = [u for u in L.ST.majority_chemistry(us) if u[1] in pts]
    calls = None
    if mal == L.MAL:
        calls = L.new_calls(study) if study in L.NEW else L.ST.read_calls(study)
    rows, units = [], []
    for sample, patient, kind, load, chem, n in us:
        if kind != "tumour":
            continue
        srx = res(sample) if study[:3] not in ("SRP", "ERP") else [sample]
        X, _g, umi, comp, barcodes, sym = load()
        lab = L.B._labels(comp, kind, sample, barcodes, calls)
        bcs = [bare(b) for b in barcodes]
        ok = np.array([b is not None for b in bcs])
        keep = np.isin(lab, [mal, *KEEP.values()])
        d = pd.DataFrame({"barcode": bcs, "label": lab, "umi": np.asarray(umi, float)})[keep & ok]
        d["label"] = d.label.where(d.label != mal, "cancer").replace({v: k for k, v in KEEP.items()})
        n_dup = int(d.barcode.duplicated().sum())
        units.append(dict(study=study, sample=sample, patient=patient, chem=chem, srx=";".join(srx), n_srx=len(srx),
                          n_cells=len(lab), n_bc_parsed=int(ok.sum()), n_dup_barcode=n_dup,
                          **{f"n_{k}": int((d.label == k).sum()) for k in ("cancer", *KEEP)}))
        if len(srx) == 1:
            rows.append(d.assign(sample=sample, srx=srx[0], patient=patient, chem=chem, mal=mal))
        log(f"  {sample} {patient} {chem} srx={srx} cells={len(lab)} kept={len(d)}")
    U = pd.DataFrame(units)
    D = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    return study, D, U, mal


def gse212527():
    """GSE212527 (sarcoma): GEO build of A401 (`build_geo/build_GSE212527.py`): author Cell.Annotations (Sample, Cell_Barcode,
    Cell_Type); malignant = 'Malignant fibroblasts' + 'Malignant epithelial-like cells'."""
    study = "GSE212527"
    raw = DATA / "geo_tumour_a401" / study / "raw"
    a = pd.read_csv(raw / "GSE212527_Cell.Annotations.txt.gz", sep="\t")
    M = {"Malignant fibroblasts": "cancer", "Malignant epithelial-like cells": "cancer", "Cancer-associated fibroblasts": "fibroblast",
         "Endothelial cells": "endothelial"}
    inv = pd.read_csv(DATA / "inventory/inventory_samples.csv", low_memory=False)
    inv = inv[inv.gse == study].set_index("gsm").srx
    don = pd.read_csv(DONORS)
    pts = set(don[don.source == study].id.astype(str))
    rows, units = [], []
    for s in ["SRC164", "SRC147", "SRC141", "SRC171", "SRC241", "SRC242_biceps", "SRC242_pectoralis"]:
        f = next((raw / "x").glob(f"GSM*_{s}_barcodes.tsv.gz")).name
        gsm = f.split("_")[0]
        srx = inv.get(gsm)
        patient = s.split("_")[0]
        t = a[a.Sample == s]
        d = pd.DataFrame({"barcode": [bare(b) for b in t.Cell_Barcode], "label": t.Cell_Type.map(M)}).dropna()
        d = d[d.barcode.notna()]
        units.append(dict(study=study, sample=s, patient=patient, chem="3p", srx=srx, n_srx=int(isinstance(srx, str)), n_cells=len(t),
                          n_bc_parsed=len(d), n_dup_barcode=int(d.barcode.duplicated().sum()),
                          **{f"n_{k}": int((d.label == k).sum()) for k in ("cancer", "fibroblast", "endothelial")}))
        if isinstance(srx, str) and patient in pts:
            rows.append(d.assign(sample=s, srx=srx, patient=patient, chem="3p", mal="tumour:malignant", umi=np.nan))
    return pd.concat(rows, ignore_index=True), pd.DataFrame(units)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--studies", nargs="+", required=True)
    a = ap.parse_args()
    (OUTD / "labels").mkdir(parents=True, exist_ok=True)
    for s in a.studies:
        t0 = time.time()
        if s == "GSE212527":
            D, U = gse212527()
            D.to_parquet(OUTD / "labels" / f"{s}.parquet")
            U.to_csv(INV / f"labels_{s}_units.csv", index=False)
            log(s, "done", len(U), "samples,", len(D), "labelled cells")
            continue
        study, D, U, mal = one(s)
        if D is None:
            log(study, "FAILED:", mal)
            continue
        D.to_parquet(OUTD / "labels" / f"{study}.parquet")
        U.to_csv(INV / f"labels_{study}_units.csv", index=False)
        log(study, "done", len(U), "samples,", len(D), "labelled cells,", f"{time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
