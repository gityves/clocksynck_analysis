"""Shared pieces of A438 (registered in `paper/docs/registered_experiments.md`): the readouts (reused from A328 part a,
A243 and A340), the composition covariates, and the covariate wrappers that append them.

Readouts. C: `dv` (del Valle whole adrenal; tests `dv:all`, `dv:core`; A328 part a design) and `liver` (A243 pooled
prenatal liver, `liver:all`). iota: units `delvalle` and `liver` (Cardoso-Moreira prenatal liver) of A340 (A328 part b
covariates). Each readout has its own composition columns, computed from that readout's own rows and covariates.

Composition covariates. Class score = log((summed marker counts + 0.5) / depth) over the markers with mean count >= 5
in the unit (class kept if >= 1 marker kept), residualised on the readout's covariates, standardised. Variants:
`primary` = first 3 principal components of the class scores; `s1` = every class score; `s2`, `s3` = first 3 / 5
principal components of the log fractions of the 2,000 genes with the largest residual variance among those with mean
count >= 10 (the 14 clock genes and FKBP5, TSC22D3, ZBTB16, KLF9 excluded), residualised on the readout covariates.
Principal components are scaled to unit variance. The only gene values read are the non-clock genes of the marker
lists and the genome; no clock-gene statistic enters.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
sys.path.insert(0, str(HERE.parents[2] / "A328_fetal_running_loop" / "scripts"))
sys.path.insert(0, str(HERE.parents[2] / "A243_fetal_organs_pooled" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from common import development as dev  # noqa: E402

MARKERS = {
    "adrenal": {"cortex": "STAR CYP11A1 CYP17A1 CYP21A2 CYP11B1 NR5A1",
                "medulla": "CHGA CHGB TH DBH PHOX2B STMN2 ELAVL4 SOX10 PLP1",
                "mesenchyme": "COL1A1 COL1A2 COL3A1 PDGFRB", "endothelium": "PECAM1 CDH5",
                "erythroid": "HBG1 HBG2 HBA1 HBB", "immune": "PTPRC"},
    "liver": {"hepatoblast": "ALB AFP APOA1 TTR SERPINA1", "erythroid": "HBA1 HBB HBG1 HBG2 GYPA ALAS2",
              "myeloid": "PTPRC LYZ CD68 MPO", "megakaryocyte": "PF4 PPBP ITGA2B",
              "endothelium": "PECAM1 CDH5 KDR STAB2", "mesenchyme": "COL1A1 COL1A2 COL3A1 DCN PDGFRB",
              "cholangiocyte": "KRT19 KRT7"}}
MARKERS = {o: {k: v.split() for k, v in d.items()} for o, d in MARKERS.items()}
GC = ["FKBP5", "TSC22D3", "ZBTB16", "KLF9"]
WF = cs.gtex()
GENES = list(WF.genes)
EXCLUDE = GENES + GC
MIN_MARKER, MIN_GENOME, N_VAR = 5.0, 10.0, 2000
COMP = ["comp0", "comp1", "comp2", "comp3", "comp4", "comp5", "comp6", "comp7"]  # obs columns of the composition


def _std(a):
    return a / a.std(0, ddof=1)


def composition(counts: pd.DataFrame, depth, Z, organ: str) -> dict:
    """Composition variants of one readout (rows of `counts`, genes as symbols; `depth` the readout's depth, `Z` its
    covariate matrix). Returns {variants: {name: n x k array}, kept: {class: [markers]}, scores: DataFrame of the
    standardised class scores, var_pc: variance share of the class-score components, var_genome: of the genome
    components (5)}."""
    depth = np.asarray(depth, float)
    kept = {c: [g for g in gs if g in counts and counts[g].mean() >= MIN_MARKER] for c, gs in MARKERS[organ].items()}
    kept = {c: g for c, g in kept.items() if g}
    y = np.column_stack([np.log((counts[g].to_numpy(float).sum(1) + 0.5) / depth) for g in kept.values()])
    sc = _std(dev.residual(y, Z))
    u, s, _ = np.linalg.svd(sc - sc.mean(0), full_matrices=False)
    npc = min(3, sc.shape[1])
    x = counts.drop(columns=[g for g in EXCLUDE if g in counts])
    x = x.loc[:, x.notna().all() & (x.mean() >= MIN_GENOME)]  # genes present in every row (pooled cohorts)
    r = dev.residual(np.log((x.to_numpy(float) + 0.5) / depth[:, None]), Z)
    r = r[:, np.argsort(r.var(0))[::-1][:N_VAR]]
    ug, sg, _ = np.linalg.svd(r - r.mean(0), full_matrices=False)
    return dict(variants={"primary": _std(u[:, :npc]), "s1": sc, "s2": _std(ug[:, :3]), "s3": _std(ug[:, :5])},
                kept=kept, scores=pd.DataFrame(sc, columns=list(kept)),
                var_pc=s ** 2 / np.sum(s ** 2), var_genome=(sg ** 2 / np.sum(sg ** 2))[:5])


def with_columns(obs: pd.DataFrame, values: np.ndarray | None) -> pd.DataFrame:
    """`obs` with the composition columns `comp0..` appended (unchanged when `values` is None)."""
    if values is None or values.shape[1] == 0:
        return obs
    return obs.assign(**{COMP[j]: values[:, j] for j in range(values.shape[1])})


def cov_with(base, k: int):
    """Covariate function of `base` with the `k` composition columns of the table appended (column-stack); `base`
    when k = 0, so the unadjusted path is the original one."""
    if k == 0:
        return base
    return lambda g: np.column_stack([base(g), g[COMP[:k]].to_numpy(float)])


def write_composition(path, comp: dict, obs_ids) -> None:
    """Composition table of a readout (class scores, primary components, genome components) with its summary rows."""
    t = comp["scores"].copy()
    t.index = list(obs_ids)
    for v in ("primary", "s2", "s3"):
        for j in range(comp["variants"][v].shape[1]):
            t[f"{v}_pc{j + 1}"] = comp["variants"][v][:, j]
    t.to_csv(path)


def summary_row(readout: str, comp: dict, n: int) -> dict:
    p = comp["var_pc"]
    return dict(readout=readout, n=n, classes_kept=len(comp["kept"]),
                markers_kept="; ".join(f"{c}:{'+'.join(g)}" for c, g in comp["kept"].items()),
                var_primary_pcs=float(p[:3].sum()), var_pc1=float(p[0]), var_pc2=float(p[1]),
                var_pc3=float(p[2]) if len(p) > 2 else np.nan,
                var_genome_pc3=float(comp["var_genome"][:3].sum()), var_genome_pc5=float(comp["var_genome"].sum()))


# ---- readouts -------------------------------------------------------------------------------------------------------

def _parquet_rows(path, ids, step: int = 4000) -> pd.DataFrame:
    """Rows `ids` of a wide parquet table (A243 pseudobulk: 88,884 genes), read in column blocks (a whole-table read
    peaks at over 30 GB)."""
    import pyarrow.parquet as pq
    names = [n for n in pq.ParquetFile(path).schema_arrow.names if not n.startswith("__index")]
    return pd.concat([pd.read_parquet(path, columns=names[i:i + step]).loc[ids] for i in range(0, len(names), step)],
                     axis=1)


def c_readouts() -> dict:
    """{name: dict(counts, obs (rows of the readout), cov, strata, organ, waveforms {test: wf}, seed)} of the C tests."""
    import score_a328a as A
    import score_a243 as L
    counts, obs = A.load()
    out = {"dv": dict(counts=counts, obs=obs, cov=A.cov, strata="stage", organ="adrenal", seed=A.SEED,
                      waveforms={k: A.WAVEFORMS[k] for k in ("dv:all", "dv:core")})}
    lo = L.sheet()
    rows, cov, strata = L.all_tests(lo)["liver:all"]
    lo = lo[rows]
    out["liver"] = dict(counts=_parquet_rows(L.SRC / "pseudobulk.parquet", lo.index), obs=lo, cov=cov, strata=strata,
                        organ="liver", seed=L.SEED,
                        waveforms={"liver:all": WF})
    return out


def iota_units() -> dict:
    """{name: dict(obs, s (fetus x gene exon counts), organ)} of the A340 units `delvalle` and `liver` (spliced = exon)."""
    import score_a328b as B
    units = {"delvalle": B._pool("delvalle", [B._bulk("delvalle2023_fetal_adrenal", "delvalle", "adrenal gland", False)],
                                 True, "fetal"),
             "liver": B._pool("liver", [B._bulk("cardosomoreira2019_prenatal", "cardoso", "liver", False)], True, "fetal")}
    return {k: dict(obs=u["obs"], s=u["s"], organ="adrenal" if k == "delvalle" else "liver") for k, u in units.items()}


def iota_covariates(obs) -> np.ndarray:
    import score_a328b as B
    return B.covariates(obs)
