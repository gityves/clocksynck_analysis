"""A539 stage 1 inventory (BLIND: cell counts and mean log fractions only; no covariance, CCD or coherence of any real profile).

Reads `build.py` pseudobulks (K cancer cells, S = fibroblast + endothelial + mural, W = all cells of the tumour sample(s)), copies the A423 `epi_high`
(purified cancer cell) pseudobulks of the same patients, and writes
  patients.csv   per patient: cohort (= cohort x chemistry stratum), cells K / S / W / per label, depths, observed purity w_p (K cells / W cells),
                 read share of K (K depth / W depth), kept flag (S >= MIN_S cells)
  cohorts.csv    per cohort: patients kept, purity quantiles, depth medians, kept flag (>= MIN_PATIENTS patients with K, S, W)
  mean_diff.csv  per cohort and gene (14 clock genes; `ccd` = 12-gene CCD reference): mean over patients of log fraction K minus log fraction S
  mean_diff_pooled.csv  patient-weighted over the kept cohorts

    python inventory.py
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "common/benchmark"))
from clocksync.genes import CLOCK_GENES, canonical  # noqa: E402
from ccd import reference  # noqa: E402

OUT = HERE.parents[1] / "output"
PB = OUT / "pseudobulks"
SET387 = PAPER / "exploratory/A537_shared_state/output/inventory/set387_patients.csv"
SPLIT = PAPER / "exploratory/A401_cancer_timekeeping/output/a423/cache"
MIN_S, MIN_PATIENTS = 30, 10
STROMA = ("fibroblast", "endothelial", "mural")
META = ["donor", "unit", "n_cells", "depth", "median_umi"]


def copy_epi_high(donors: set) -> pd.DataFrame:
    """A423 `tumour:epi_high` pseudobulks (purified cancer cells, upper half of the epithelial cells by clonality) of the set -> output/pseudobulks/high_<source>.parquet."""
    meta = []
    for f in sorted(SPLIT.glob("split_*.parquet")):
        g = pd.read_parquet(f)
        g = g[(g.compartment == "tumour:epi_high") & g.donor.isin(donors)]
        if len(g):
            g.to_parquet(PB / f"high_{f.stem.removeprefix('split_')}.parquet")
            meta.append(g[["donor", "n_cells", "depth", "median_umi"]])
    return pd.concat(meta).set_index("donor") if meta else pd.DataFrame(columns=["n_cells", "depth"])


def main():
    warnings.filterwarnings("ignore")
    OUT.joinpath("inventory").mkdir(parents=True, exist_ok=True)
    S387 = pd.read_csv(SET387).set_index("donor")
    cells = pd.concat([pd.read_csv(f) for f in sorted(PB.glob("pb_*_cells.csv"))])
    lab = cells.pivot_table(index="donor", columns="label", values="n_cells", aggfunc="sum", fill_value=0)
    meta = []
    for f in sorted(PB.glob("pb_*.parquet")):
        meta.append(pd.read_parquet(f, columns=META))
    meta = pd.concat(meta)
    P = pd.DataFrame(index=S387.index)
    for u in ("cancer", "all", *STROMA):
        m = meta[meta.unit == u].set_index("donor")
        P[f"cells_{u}"] = m.n_cells.reindex(P.index).fillna(0).astype(int)
        P[f"depth_{u}"] = m.depth.reindex(P.index)
    hi = copy_epi_high(set(P.index))
    P["cells_epi_high"] = hi.n_cells.reindex(P.index).fillna(0).astype(int)
    P["depth_epi_high"] = hi.depth.reindex(P.index)
    P["cells_stroma"] = P[[f"cells_{u}" for u in STROMA]].sum(1)
    P["depth_stroma"] = P[[f"depth_{u}" for u in STROMA]].sum(1, min_count=1)
    P["purity"] = P.cells_cancer / P.cells_all
    P["read_share_K"] = P.depth_cancer / P.depth_all
    P["cohort"] = S387.source + ":" + S387.strata.astype(str)  # source-qualified (two sources share the stratum "10x_cells")
    P["source"], P["cancer"] = S387.source, S387.cancer
    P["cancer_def"] = S387.cancer_def
    P = P.join(lab.add_prefix("label_"), how="left")
    P["has_KSW"] = (P.cells_cancer > 0) & (P.cells_all > 0) & (P.cells_stroma >= MIN_S)
    n_ok = P[P.has_KSW].groupby("cohort").size()
    P["cohort_ok"] = P.cohort.map(n_ok).fillna(0) >= MIN_PATIENTS
    P["kept"] = P.has_KSW & P.cohort_ok
    P.reset_index().to_csv(OUT / "inventory/patients.csv", index=False)
    kp = P[P.kept]
    C = kp.groupby("cohort").agg(source=("source", "first"), cancer=("cancer", "first"), patients=("cohort", "size"),
                                 purity_median=("purity", "median"), purity_q10=("purity", lambda x: x.quantile(.1)),
                                 purity_q90=("purity", lambda x: x.quantile(.9)), purity_sd=("purity", "std"),
                                 read_share_K_median=("read_share_K", "median"), cells_K_median=("cells_cancer", "median"),
                                 cells_S_median=("cells_stroma", "median"), cells_W_median=("cells_all", "median"),
                                 depth_W_median=("depth_all", "median"))
    C["patients_before_filter"] = P.groupby("cohort").size()
    allc = P.groupby("cohort").agg(source=("source", "first"), cancer=("cancer", "first"), n_all=("cohort", "size"), n_KSW=("has_KSW", "sum"))
    allc["kept"] = allc.index.isin(C.index)
    allc.join(C.drop(columns=["source", "cancer"])).to_csv(OUT / "inventory/cohorts.csv")
    # mean log-fraction differences K - S (clock genes only are read from the pseudobulks)
    genes = [canonical(g) for g in CLOCK_GENES]
    ccd = list(reference().index)
    cols = META + genes
    rows = []
    for src, g in kp.groupby("source"):
        pb = pd.read_parquet(PB / f"pb_{src}.parquet", columns=cols).set_index(["donor", "unit"])
        K = pb.xs("cancer", level="unit")
        St = sum(pb.xs(u, level="unit")[genes].reindex(g.index).fillna(0) for u in STROMA if u in pb.index.get_level_values("unit"))
        for c, gc in g.groupby("cohort"):
            k, ds = K.reindex(gc.index), gc.depth_stroma
            for gene in genes:
                lk = np.log((k[gene] + 0.5) / k.depth)
                ls = np.log((St.loc[gc.index, gene] + 0.5) / ds)
                rows.append(dict(cohort=c, gene=gene, measured=True, n=len(gc), in_ccd=gene in ccd, mean_logfrac_K=float(lk.mean()),
                                 mean_logfrac_S=float(ls.mean()), mean_diff=float((lk - ls).mean())))
    M = pd.DataFrame(rows)
    M.to_csv(OUT / "inventory/mean_diff.csv", index=False)
    w = M[M.measured].assign(w=lambda d: d.n)
    pooled = w.groupby("gene").apply(lambda d: pd.Series(dict(
        cohorts=len(d), in_ccd=bool(d.in_ccd.iloc[0]), mean_diff=np.average(d.mean_diff, weights=d.n),
        cohorts_K_higher=int((d.mean_diff > 0).sum()))), include_groups=False)
    pooled.to_csv(OUT / "inventory/mean_diff_pooled.csv")
    print(f"patients in the A486 set {len(P)}; with K, S (>= {MIN_S} cells), W: {int(P.has_KSW.sum())}; kept (cohort >= {MIN_PATIENTS}): "
          f"{int(P.kept.sum())} in {C.shape[0]} cohorts ({C.source.nunique()} sources, {C.cancer.nunique()} cancers)")
    print(C[["source", "cancer", "patients", "purity_median", "purity_q10", "purity_q90"]].round(3).to_string())
    print(pooled.round(3).to_string())


if __name__ == "__main__":
    main()
