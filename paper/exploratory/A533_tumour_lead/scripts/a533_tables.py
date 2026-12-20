"""A533 stage 3 (tables): per-SRX sums -> patient x compartment x layer x gene pseudobulks (parquet), match-rate and cell-count
inventories, and per-gene mean spliced / unspliced counts of the 14 clock genes (means across patients only).
No statistic relating patients through clock genes (no correlation, covariance, projection, coherence, lead).

    python a533_tables.py --studies ...   (default: every labelled study with counts)
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve()
DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
OUTD = DATA / "scbasecount_a533"
INV = HERE.parents[1] / "output" / "inventory"
DONORS = HERE.parents[3] / "exploratory/A401_cancer_timekeeping/output/a441/cache/donors.csv"
COMPS = ("cancer", "fibroblast", "endothelial")
LAYERS = ("spliced", "unspliced", "ambiguous")
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP RORA TEF CIART".split()
MIN = 50


TECH = pd.read_csv(INV / "hits_tech10x.csv").set_index("srx_accession").tech_10x.to_dict()


def chem(x):
    m = re.search(r"([35])", str(x))
    return f"{m.group(1)}p" if m else "?"


def study_tables(study, don):
    lab = pd.read_parquet(OUTD / "labels" / f"{study}.parquet", columns=["srx", "patient", "sample", "chem", "label"])
    units = pd.read_csv(INV / f"labels_{study}_units.csv")
    metas, acc = [], {}
    for srx in sorted(lab.srx.unique()):
        j = OUTD / "srx" / f"{srx}.json"
        if not j.exists():
            continue
        m = json.loads(j.read_text())
        metas.append(m)
        S = sp.load_npz(OUTD / "srx" / f"{srx}.npz").tocsr()
        for ci, c in enumerate(COMPS):
            for li, L in enumerate(LAYERS):
                row = S[ci * 3 + li]
                k = (m["patient"], c, L)
                acc[k] = acc[k] + row if k in acc else row
    M = pd.DataFrame(metas)
    # per-patient inventory
    rows = []
    for p, g in M.groupby("patient"):
        c0 = chem(g.chem.iloc[0])
        if c0 == "?":
            c0 = chem(TECH.get(g.srx.iloc[0], ""))
        r = dict(study=study, patient=p, chem=c0, n_srx=len(g), n_vel_cells=int(g.n_vel_cells.sum()))
        for c in COMPS:
            r[f"labelled_{c}"] = int(g[f"n_labelled_{c}"].sum())
            r[f"matched_{c}"] = int(g[f"n_matched_{c}"].sum())
        rows.append(r)
    P = pd.DataFrame(rows)
    if len(P):
        P["matched_stroma"] = P.matched_fibroblast + P.matched_endothelial
        P["labelled_stroma"] = P.labelled_fibroblast + P.labelled_endothelial
        P["ok_cancer50"] = P.matched_cancer >= MIN
        P["ok_stroma50"] = P.matched_stroma >= MIN
        P["ok_both"] = P.ok_cancer50 & P.ok_stroma50
    # A441 patients with no counts: unresolved SRX / not in scBaseCount
    d = don[don.source == study][["donor", "id", "cancer"]].rename(columns={"id": "patient"})
    d["patient"] = d.patient.astype(str)
    P = d.merge(P.assign(patient=P.patient.astype(str)), on="patient", how="left")
    P["study"] = study
    # long sparse pseudobulk of patients present
    genes = pd.read_parquet(OUTD / "genes.parquet")
    parts = []
    for (p, c, L), row in acc.items():
        row = row.tocoo()
        parts.append(pd.DataFrame({"patient": p, "compartment": c, "layer": L, "gene_idx": row.col.astype(np.int32),
                                   "count": row.data.astype(np.float32)}))
    if parts:
        T = pd.concat(parts, ignore_index=True)
        T.insert(0, "donor", study + "|" + T.patient)
        for k in ("patient", "compartment", "layer"):
            T[k] = T[k].astype("category")
        T.to_parquet(OUTD / f"pseudobulk_{study}.parquet", index=False, compression="zstd")
    return M, P, acc, genes


def srx_inventory(M, units, study):
    U = units.assign(srx=units.srx.astype(str)).rename(columns={"srx": "srx_all"})
    M = M.copy()
    M["study"] = study
    M["rate_all"] = M.n_matched / M.n_labelled.replace(0, np.nan)
    for c in COMPS:
        M[f"rate_{c}"] = M[f"n_matched_{c}"] / M[f"n_labelled_{c}"].replace(0, np.nan)
    cols = ["study", "srx", "patient", "chem", "mal", "n_vel_cells", "n_labelled", "n_matched", "rate_all",
            *[f"n_labelled_{c}" for c in COMPS], *[f"n_matched_{c}" for c in COMPS], *[f"rate_{c}" for c in COMPS],
            "n_vel_dup_barcode", "size_bytes", "sha256"]
    return M[cols]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--studies", nargs="*")
    a = ap.parse_args()
    don = pd.read_csv(DONORS)
    studies = a.studies or sorted(p.stem for p in (OUTD / "labels").glob("*.parquet") if (INV / f"labels_{p.stem}_units.csv").exists())
    genes = None
    allsrx, allp, clock_rows = [], [], []
    for s in studies:
        if not any((OUTD / "srx").glob("*.json")):
            break
        M, P, acc, genes = study_tables(s, don)
        if not len(M):
            print(s, "no counts yet")
            continue
        allsrx.append(srx_inventory(M, None, s) if False else srx_inventory(M, pd.read_csv(INV / f"labels_{s}_units.csv"), s))
        allp.append(P)
        print(s, len(M), "SRX", P.ok_both.fillna(False).astype(bool).sum(), "patients with both >= 50")
    SX = pd.concat(allsrx, ignore_index=True)
    P = pd.concat(allp, ignore_index=True)
    for k in ("ok_cancer50", "ok_stroma50", "ok_both"):
        P[k] = P[k].fillna(False).astype(bool)
    SX.to_csv(INV / "match_by_srx.csv", index=False)
    P.to_csv(INV / "patients.csv", index=False)
    # per source match rates
    g = SX.groupby("study")
    src = pd.DataFrame({"n_srx": g.size(), "n_labelled": g.n_labelled.sum(), "n_matched": g.n_matched.sum()})
    for c in COMPS:
        src[f"labelled_{c}"] = g[f"n_labelled_{c}"].sum()
        src[f"matched_{c}"] = g[f"n_matched_{c}"].sum()
        src[f"rate_{c}"] = src[f"matched_{c}"] / src[f"labelled_{c}"]
    src["rate_all"] = src.n_matched / src.n_labelled
    src["min_srx_rate_all"] = g.rate_all.min()
    src["median_srx_rate_all"] = g.rate_all.median()
    src["n_srx_rate_lt_0.5"] = g.rate_all.apply(lambda x: int((x < 0.5).sum()))
    src = src.join(P.groupby("study").agg(a441_patients=("donor", "nunique"), patients_with_counts=("n_srx", lambda x: int(x.notna().sum())),
                                          patients_both50=("ok_both", lambda x: int(x.sum()))))
    cancer = don.groupby("source").cancer.agg(lambda x: "/".join(sorted(set(x))))
    src.insert(0, "cancer", cancer.reindex(src.index))
    src.to_csv(INV / "match_by_source.csv")
    # cancer x chemistry
    P2 = P[P.n_srx.notna()]
    cc = P2.groupby(["cancer", "chem"]).agg(patients_with_counts=("patient", "size"), cancer50=("ok_cancer50", "sum"),
                                            stroma50=("ok_stroma50", "sum"), both50=("ok_both", "sum"),
                                            sources=("study", lambda x: ";".join(sorted(set(x))))).reset_index()
    cc.to_csv(INV / "patients_by_cancer_chemistry.csv", index=False)
    ce = P2[P2.cancer == "ESCA"].groupby(["study", "chem"]).agg(patients_with_counts=("patient", "size"), cancer50=("ok_cancer50", "sum"),
                                                                 stroma50=("ok_stroma50", "sum"), both50=("ok_both", "sum")).reset_index()
    ce.to_csv(INV / "esca_by_source.csv", index=False)
    # per-gene mean spliced / unspliced counts of the clock genes (means across patients only)
    genes = pd.read_parquet(OUTD / "genes.parquet")
    idx = {gname: np.flatnonzero(genes.symbol.to_numpy() == gname) for gname in CLOCK}
    missing = [k for k, v in idx.items() if not len(v)]
    sel = P[P.ok_both][["study", "patient", "cancer", "chem"]]
    recs = []
    for s in sel.study.unique():
        pbt = pd.read_parquet(OUTD / f"pseudobulk_{s}.parquet")
        for p in sel[sel.study == s].patient:
            q = pbt[pbt.patient == p]
            for c in COMPS:
                for L in ("spliced", "unspliced"):
                    qq = q[(q.compartment == c) & (q.layer == L)].set_index("gene_idx")["count"]
                    for gname, ii in idx.items():
                        recs.append(dict(study=s, patient=p, cancer=sel[(sel.study == s) & (sel.patient == p)].cancer.iloc[0],
                                         compartment=c, layer=L, gene=gname, count=float(qq.reindex(ii).fillna(0).sum())))
    R = pd.DataFrame(recs)
    ncell = {}
    for _, r in P[P.ok_both].iterrows():
        ncell[(r.study, r.patient, "cancer")] = r.matched_cancer
        ncell[(r.study, r.patient, "fibroblast")] = r.matched_fibroblast
        ncell[(r.study, r.patient, "endothelial")] = r.matched_endothelial
    R["n_cells"] = [ncell[(a_, b_, c_)] for a_, b_, c_ in zip(R.study, R.patient, R.compartment)]
    R["per_cell"] = R["count"] / R.n_cells
    out = []
    for label, sub in (("ESCA", R[R.cancer == "ESCA"]), ("pooled", R)):
        t = sub.groupby(["compartment", "layer", "gene"]).agg(n_patients=("patient", "size"), mean_count=("count", "mean"),
                                                              median_count=("count", "median"), mean_per_cell=("per_cell", "mean")).reset_index()
        out.append(t.assign(set=label))
    pd.concat(out).to_csv(INV / "clock_gene_mean_counts.csv", index=False)
    print("clock genes missing from genes.parquet:", missing)


if __name__ == "__main__":
    main()
