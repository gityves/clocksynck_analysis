"""A537 blocks: per patient and half covariates (B1 clonal genetics, B2 programmes, B3 patient's time, B4 technical, B* PCs)
of the A486 units, and the random blocks of the generic-absorption null.

NO CLOCK-GENE STATISTIC of any cancer / fibroblast compartment is computed here. Every expression score excludes the clock genes,
clock-like genes and every gene rhythmic in the A100 GTEx table (`rhythmic in >= 1 tissue`). B3 is the stroma anchors' clock-plane state
(a property of the stroma, never related to the unit's clock genes here).

    python blocks.py [--unit cancer|fibroblast|all]      -> output/blocks/<unit>_blocks.csv, blocks_summary.csv
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(EXP / "A486_cell_synchrony/scripts"))
sys.path.insert(0, str(PAPER))
import a486 as S  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from clocksync.paired import projector, pseudo_waveforms  # noqa: E402

OUT = HERE.parents[1] / "output"
REF = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference")
HALL = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/msigdb_hallmark/h.all.v2024.1.Hs.symbols.gmt")
CYTO = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/gencode_v29/cytoBand_hg38.txt.gz")
A100 = PAPER / "results/figure_3/output/gtex_cues/a100_rhythmic_pairs.csv.gz"
ANCHORS = EXP / "A401_cancer_timekeeping/output/a441/cache/anchors.parquet"
SET387 = HERE.parents[1] / "output/inventory/set387_patients.csv"
BASE = S.BASE
HALLMARKS = {"hypoxia": "HALLMARK_HYPOXIA", "mtorc1": "HALLMARK_MTORC1_SIGNALING", "myc": "HALLMARK_MYC_TARGETS_V1",
             "wnt": "HALLMARK_WNT_BETA_CATENIN_SIGNALING", "tgfb": "HALLMARK_TGF_BETA_SIGNALING",
             "emt": "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "ifna": "HALLMARK_INTERFERON_ALPHA_RESPONSE",
             "ifng": "HALLMARK_INTERFERON_GAMMA_RESPONSE", "tnfa": "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
             "g2m": "HALLMARK_G2M_CHECKPOINT", "e2f": "HALLMARK_E2F_TARGETS"}
IMMEDIATE_EARLY = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "IER3", "ATF3", "NR4A1", "DUSP1", "KLF2", "KLF4", "ZFP36"]
NEAR_MB = 5_000_000
MIN_ARM_GENES, MIN_STROMA_CELLS, N_PC = 30, 50, 10
BLOCK_NAMES = ("B1", "B2", "B3", "B4", "Bstar")
log = lambda *a: print(time.strftime("%F %T"), *a, flush=True)  # noqa: E731


def excluded_genes() -> set:
    a = pd.read_csv(A100, usecols=["gene"])
    return set(CLOCK_GENES) | set(CLOCK_LIKE) | set(a.gene)


def hallmark_sets() -> dict[str, list[str]]:
    out = {}
    for line in open(HALL):
        f = line.rstrip("\n").split("\t")
        out[f[0]] = f[2:]
    return out


def arms(genes: list[str]) -> pd.DataFrame:
    """Chromosome arm and start of each (protein-coding, autosomal) gene symbol."""
    t = pd.read_csv(REF / "gene_positions_gencode46.tsv", sep="\t", header=None, names=["id", "gene", "chrom", "start", "end", "type"])
    t = t[(t.type == "protein_coding") & t.chrom.isin([f"chr{i}" for i in range(1, 23)])].drop_duplicates("gene").set_index("gene")
    cb = pd.read_csv(CYTO, sep="\t", header=None, names=["chrom", "start", "end", "band", "stain"])
    cen = cb[(cb.stain == "acen") & cb.band.str.startswith("q")].set_index("chrom").start
    t = t.loc[t.index.intersection(genes)].copy()
    t["arm"] = t.chrom + np.where(t.start.to_numpy() < t.chrom.map(cen).to_numpy(), "p", "q")
    return t[["chrom", "start", "arm"]]


# ---- unit ---------------------------------------------------------------------------------------------------------------

class Unit:
    """One A486 unit (cancer or fibroblast) restricted to the patients of the A486 cancer-cell set, as global arrays in the order
    cancers (sorted) x donors (sorted). Attributes: donors, cancer, stratum, cancers {c: Halves}, genes (universe), LA / LB
    (patients x genes log((count + 0.5) / depth)), per-half n_cells, depth, median_umi, cancer_def."""

    def __init__(self, unit: str):
        self.unit = unit
        keep = set(pd.read_csv(SET387).donor)
        data = S.load(unit)
        self.cancers = {}
        for c, G in data.items():
            G = G[G.donor.isin(keep)]
            if G.donor.nunique() >= S.MIN_PATIENTS:
                self.cancers[c] = S.Halves(G)
        genes = None
        for h in self.cancers.values():
            g = set(h.genes)
            genes = g if genes is None else genes & g
        self.genes = sorted(genes - set(BASE.genes))  # clock-gene columns never enter the unit arrays
        ds = pd.read_csv(SET387).drop_duplicates("donor").set_index("donor")
        self.donors, self.cancer, self.stratum = [], [], []
        parts = {k: [] for k in ("A", "B")}
        meta = {k: [] for k in ("A", "B")}
        for c, h in self.cancers.items():
            self.donors += list(h.a.index)
            self.cancer += [c] * h.n
            self.stratum += list(h.a.stratum.astype(str))
            for k, t, d in (("A", h.a, h.dA), ("B", h.b, h.dB)):
                parts[k].append(np.log((t[self.genes].to_numpy(float) + 0.5) / d[:, None]))
                meta[k].append(t[["n_cells", "depth", "median_umi"]].to_numpy(float))
        self.n = len(self.donors)
        self.cancer, self.stratum = np.array(self.cancer), np.array(self.stratum)
        self.L = {k: np.vstack(v) for k, v in parts.items()}
        self.meta = {k: np.vstack(v) for k, v in meta.items()}
        self.cancer_def = np.array([ds.loc[d, "cancer_def"] for d in self.donors])
        self.codes = pd.factorize(self.stratum)[0]
        cnt = np.exp(self.L["A"]) + np.exp(self.L["B"])
        self.log_mean = pd.Series(np.log(cnt.mean(0)), index=self.genes)
        self.lm_full = pd.concat([h.log_mean for h in self.cancers.values()]).groupby(level=0).mean()  # incl. clock genes (matching only)

    def centred(self, x: np.ndarray) -> np.ndarray:
        """Stratum-centred columns."""
        x = np.asarray(x, float)
        x = x.reshape(len(x), -1)
        out = x.copy()
        for k in np.unique(self.codes):
            i = self.codes == k
            out[i] = x[i] - np.nanmean(x[i], 0)
        return out


def stroma_baseline(U: Unit, comps: tuple[str, ...]) -> tuple[np.ndarray, np.ndarray]:
    """Per patient log fractions (patients x universe genes) of the summed `comps` units (both halves), stratum-mean fallback.
    Returns (matrix, has_own)."""
    rows = {}
    for f in sorted(S.CACHE.glob("half_*.parquet")):
        if f.name.endswith("_patients.csv"):
            continue
        g = pd.read_parquet(f)
        g = g[g.unit.isin(comps) & g.donor.isin(set(U.donors))]
        if not len(g):
            continue
        for d, t in g.groupby("donor"):
            if t.n_cells.sum() < MIN_STROMA_CELLS:
                continue
            c = t[U.genes].to_numpy(float).sum(0)
            rows[d] = np.log((c + 0.5) / t.depth.sum())
    M = np.full((U.n, len(U.genes)), np.nan)
    has = np.zeros(U.n, bool)
    for i, d in enumerate(U.donors):
        if d in rows:
            M[i], has[i] = rows[d], True
    gm = np.nanmean(M, 0)
    for k in np.unique(U.codes):
        i = U.codes == k
        fill = np.nanmean(M[i & has], 0) if (i & has).any() else gm
        M[i & ~has] = fill
    return M, has


def zscore_cols(L: np.ndarray, genes_mask: np.ndarray) -> np.ndarray:
    Z = L[:, genes_mask]
    return (Z - Z.mean(0)) / (Z.std(0) + 1e-9)


# ---- blocks -------------------------------------------------------------------------------------------------------------

def gene_sets(U: Unit, excl: set) -> dict[str, np.ndarray]:
    """B2 gene sets as boolean masks on U.genes (clock, clock-like, A100-rhythmic genes removed)."""
    H = hallmark_sets()
    gi = {g: i for i, g in enumerate(U.genes)}
    out = {}
    for k, name in HALLMARKS.items():
        out[k] = np.array([gi[g] for g in H[name] if g in gi and g not in excl], int)
    out["ie"] = np.array([gi[g] for g in IMMEDIATE_EARLY if g in gi and g not in excl], int)
    return out


def arm_sets(U: Unit, excl: set) -> tuple[dict[str, np.ndarray], np.ndarray]:
    """{clock arm: gene index array (non-excluded, > 5 Mb from every clock gene on the arm)}, and all autosomal non-excluded genes."""
    pos = arms(U.genes + list(BASE.genes))
    gi = {g: i for i, g in enumerate(U.genes)}
    clk = pos.loc[[g for g in BASE.genes if g in pos.index]]
    ok = pos[~pos.index.isin(excl) & pos.index.isin(gi)]
    sets = {}
    for arm in sorted(set(clk.arm)):
        cs = clk[clk.arm == arm].start.to_numpy()
        a = ok[ok.arm == arm]
        far = np.all(np.abs(a.start.to_numpy()[:, None] - cs[None]) > NEAR_MB, 1)
        sets[arm] = np.array([gi[g] for g in a.index[far]], int)
    allg = np.array([gi[g] for g in ok.index], int)
    return sets, allg, ok


def build(U: Unit, strom_comps: tuple[str, ...], anchor_comps: tuple[str, ...], excl: set, seed=537) -> dict:
    """Block matrices per half: {'B1': (XA, XB, names), ...} (patients x p; B3 / cancer_def identical in both halves)."""
    t0 = time.time()
    keepg = np.array([g not in excl for g in U.genes])
    base, has_strom = stroma_baseline(U, strom_comps)
    log(f"{U.unit}: stroma baseline {has_strom.sum()} / {U.n} own, rest stratum mean")
    armset, allg, ok = arm_sets(U, excl)
    # per-arm score for all autosomal arms (burden = variance of the arm profile across arms with >= MIN_ARM_GENES genes)
    gi = {g: i for i, g in enumerate(U.genes)}
    arm_all = {a: np.array([gi[g] for g in t.index], int) for a, t in ok.groupby("arm") if len(t) >= MIN_ARM_GENES}
    sets = gene_sets(U, excl)
    blocks = {}
    X1, X2, Z = {}, {}, {}
    for k in ("A", "B"):
        D = U.L[k] - base
        D = D - D[:, allg].mean(1, keepdims=True)
        cols = {f"cn_{a}": D[:, ix].mean(1) for a, ix in armset.items()}
        prof = np.column_stack([D[:, ix].mean(1) for ix in arm_all.values()])
        cols["cn_burden"] = prof.var(1)
        X1[k] = pd.DataFrame(cols)
        Zs = zscore_cols(U.L[k], keepg)
        gmap = np.cumsum(keepg) - 1  # universe index -> column of Zs
        X2[k] = pd.DataFrame({n: Zs[:, gmap[ix]].mean(1) for n, ix in sets.items()})
        Z[k] = Zs
    # A498 broad axis and B*: PCs of stratum-centred, standardised non-clock expression (loadings from both halves)
    St = np.vstack([U.centred(Z["A"]), U.centred(Z["B"])])
    St = St / (St.std(0) + 1e-9)
    _, _, Vt = np.linalg.svd(St, full_matrices=False)
    V = Vt[:N_PC].T
    pcs = {k: U.centred(Z[k]) / (St.std(0) + 1e-9) @ V for k in ("A", "B")}
    for k in ("A", "B"):
        X2[k]["a498_axis"] = pcs[k][:, 0]
    pcn = [f"pc{i + 1}" for i in range(N_PC)]
    blocks["B1"] = (X1["A"].to_numpy(), X1["B"].to_numpy(), list(X1["A"].columns))
    blocks["B2"] = (X2["A"].to_numpy(), X2["B"].to_numpy(), list(X2["A"].columns))
    blocks["Bstar"] = (pcs["A"], pcs["B"], pcn)
    # B3: stroma anchors' clock-plane state (two coordinates), mean over available anchor compartments
    A = pd.read_parquet(ANCHORS)
    A = A[A.donor.isin(set(U.donors)) & A.compartment.isin([f"tumour:{c}" for c in anchor_comps])]
    Lp = projector(A[list(BASE.genes)], BASE, counts=True)
    di = {d: i for i, d in enumerate(U.donors)}
    tot, cnt = np.zeros((U.n, 2)), np.zeros(U.n)
    for comp, t in A.groupby("compartment"):
        y = np.log((t[list(BASE.genes)].to_numpy(float) + 0.5) / t.depth.to_numpy(float)[:, None]) @ Lp.T
        m = np.full((U.n, 2), np.nan)
        m[[di[d] for d in t.donor]] = y
        m = U.centred(np.where(np.isnan(m), np.nan, m))
        ok_ = ~np.isnan(m[:, 0])
        tot[ok_] += m[ok_]
        cnt[ok_] += 1
    b3 = np.where(cnt[:, None] > 0, tot / np.maximum(cnt, 1)[:, None], 0.0)
    blocks["B3"] = (b3, b3.copy(), ["anchor_plane_1", "anchor_plane_2"])
    blocks["B3_has"] = cnt > 0
    # B4
    cdef = (U.cancer_def == "cnv_malignant").astype(float)
    b4 = {k: np.column_stack([np.log(U.meta[k][:, 1]), np.log(U.meta[k][:, 0]), np.log(U.meta[k][:, 2]), cdef]) for k in ("A", "B")}
    blocks["B4"] = (b4["A"], b4["B"], ["log_depth", "log_cells", "log_median_umi", "cancer_def"])
    blocks["_aux"] = dict(has_strom=has_strom, armset={a: len(ix) for a, ix in armset.items()}, sets={k: len(v) for k, v in sets.items()},
                          base=base, keepg=keepg, allg=allg, armsets=armset, gsets=sets)
    log(f"{U.unit}: blocks built {time.time() - t0:.0f}s; arms {len(armset)}: {sorted(armset)}")
    return blocks


def cached_blocks(unit: str):
    """(Unit, blocks). A537_CACHE=<dir> keeps a pickle of both (development only; the loading takes ~2.5 min per unit)."""
    import os
    import pickle
    f = Path(os.environ["A537_CACHE"]) / f"{unit}.pkl" if "A537_CACHE" in os.environ else None
    if f is not None and f.exists():
        return pickle.load(open(f, "rb"))
    U = Unit(unit)
    comps = ("fibroblast", "endothelial") if unit == "cancer" else ("endothelial",)
    anchors = ("fibroblast", "endothelial", "mural") if unit == "cancer" else ("endothelial", "mural")
    out = U, build(U, comps, anchors, excluded_genes())
    if f is not None:
        pickle.dump(out, open(f, "wb"))
    return out


def save(U: Unit, B: dict):
    d = OUT / "blocks"
    d.mkdir(parents=True, exist_ok=True)
    rows, summ = [], []
    for k in ("A", "B"):
        t = pd.DataFrame({"donor": U.donors, "half": k, "cancer": U.cancer, "stratum": U.stratum})
        for name in BLOCK_NAMES:
            XA, XB, cols = B[name]
            X = XA if k == "A" else XB
            for j, c in enumerate(cols):
                t[f"{name}:{c}"] = X[:, j]
        rows.append(t)
    pd.concat(rows).sort_values(["donor", "half"]).to_csv(d / f"{U.unit}_blocks.csv", index=False)
    aux = B["_aux"]
    for name in BLOCK_NAMES:
        XA, XB, cols = B[name]
        have = int(B["B3_has"].sum()) if name == "B3" else int(aux["has_strom"].sum()) if name == "B1" else U.n
        summ.append(dict(unit=U.unit, block=name, columns=len(cols), patients=U.n, patients_with_own_input=have,
                         names=";".join(cols)))
    pd.DataFrame(summ).to_csv(d / f"{U.unit}_summary.csv", index=False)
    pd.DataFrame([dict(unit=U.unit, kind="arm", name=a, genes=n) for a, n in aux["armset"].items()] +
                 [dict(unit=U.unit, kind="set", name=a, genes=n) for a, n in aux["sets"].items()]).to_csv(d / f"{U.unit}_set_sizes.csv", index=False)


# ---- random blocks (generic-absorption null) ------------------------------------------------------------------------------

def random_blocks(U: Unit, B: dict, n_draw: int, seed: int = 5370) -> dict:
    """{block: (XA, XB)} with shapes (n_draw, patients, p): for every real column a random gene set of the same size whose genes
    are drawn one by one from the same expression bin (25 quantile bins of mean log expression), same score type (B1 columns:
    cancer minus stroma baseline, arm-centred; others: standardised expression); B3: one random pseudo-clock gene set (matched
    expression, the clock waveform's amplitudes and phases) read in the stroma baseline (two plane coordinates); B4 and B*: random
    sets of 100 / 300 genes. Non-clock, clock-like and A100-rhythmic genes are never drawn."""
    rng = np.random.default_rng(seed)
    aux = B["_aux"]
    keepg, allg = aux["keepg"], aux["allg"]
    pool = np.flatnonzero(keepg)
    lm = U.log_mean.to_numpy()
    bins = np.full(len(lm), -1)
    qs = np.quantile(lm[pool], np.linspace(0, 1, 26)[1:-1])
    bins[pool] = np.searchsorted(qs, lm[pool])
    by_bin = {b: pool[bins[pool] == b] for b in range(25)}

    def draw(ix):
        out = []
        b, c = np.unique(bins[ix], return_counts=True)
        for bi, ci in zip(b, c):
            cand = by_bin[bi]
            out.append(rng.choice(cand, size=min(ci, len(cand)), replace=False))
        return np.concatenate(out)

    templ = {"B1": list(aux["armsets"].values()) + [rng.choice(pool, 200, replace=False)],
             "B2": list(aux["gsets"].values()) + [rng.choice(pool, 500, replace=False)],
             "B4": [rng.choice(pool, 100, replace=False) for _ in range(4)],
             "Bstar": [rng.choice(pool, 300, replace=False) for _ in range(N_PC)]}
    G = len(U.genes)
    mats = {}
    base = aux["base"]
    for k in ("A", "B"):
        D = U.L[k] - base
        D = D - D[:, allg].mean(1, keepdims=True)
        Z = np.zeros_like(U.L[k])
        Z[:, keepg] = zscore_cols(U.L[k], keepg)
        mats[k] = dict(B1=D, B2=Z, B4=Z, Bstar=Z)
    res = {nm: {"A": [], "B": []} for nm in ("B1", "B2", "B3", "B4", "Bstar")}
    for j in range(n_draw):
        for nm, tl in templ.items():
            sets = [draw(ix) for ix in tl]
            W = sp.lil_matrix((G, len(sets)))
            for c, ix in enumerate(sets):
                W[ix, c] = 1.0 / len(ix)
            W = W.tocsr()
            for k in ("A", "B"):
                res[nm][k].append(np.asarray(mats[k][nm] @ W))
        w = pseudo_waveforms(U.lm_full.reindex(list(U.genes) + list(BASE.genes)).dropna(), 1, rng, BASE, "matched")[0]
        gi = [U.genes.index(g) for g in w.genes]
        y = U.centred(base[:, gi])
        L = projector(pd.DataFrame(np.zeros((1, len(w.genes))), columns=list(w.genes)), w, counts=False)
        b3 = np.where(aux["has_strom"][:, None], y @ L.T, 0.0)
        res["B3"]["A"].append(b3)
        res["B3"]["B"].append(b3.copy())
    return {nm: (np.stack(v["A"]), np.stack(v["B"])) for nm, v in res.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--unit", default="all")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    for unit in ("cancer", "fibroblast") if a.unit == "all" else (a.unit,):
        U, B = cached_blocks(unit)
        save(U, B)
        log(unit, U.n, "patients", {c: h.n for c, h in U.cancers.items()}, "universe genes", len(U.genes))


if __name__ == "__main__":
    main()
