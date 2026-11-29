"""A440: is the missing purity dependence of bulk clock gain an immune-dilution effect? Per-pair gain contribution u on the
ESTIMATE stromal and immune scores of the tumour sample.

Registered in paper/docs/registered_experiments.md ("A440"; builds on A424 and A138 H138.8). Pairs, u_i (`a424.contributions`),
projector, centring and Poisson correction as A424. Scores of the TUMOUR sample: ESTIMATE stromal / immune ssGSEA scores
(`h138_8.estimate_purity`, Yoshihara 2013 gene sets; the 14 clock genes removed from both sets), z within cancer.
Model: u ~ stromal + immune + proliferation (A127 G2M score, z within cancer), cancer intercepts, weights 1; pairs with a
finite stromal, immune and proliferation value (ABSOLUTE is not needed for the primary model).
  H440.1  stromal slope > 0 (one-sided), Freedman-Lane within cancer (10,000; seed [440, 1]), above the q95 of the slopes of
          the 200 matched pseudo-clock sets of A304 (u recomputed per set, same model).
  H440.2  immune slope < 0, seed [440, 2], below the matched q05.        Holm over the two.
Descriptive (score): ABSOLUTE purity added (VIF), per-cancer slopes, CPTAC-3 (A304r pairs) with the same scores, marker split
of the stromal score (fibroblast / endothelial means) and of the immune score (lymphocyte / myeloid means).

  power  simulation at the real design (A304 calibration of S, g, psi per cancer; the observed score vectors; no clock slope).
         Per cancer the stromal z is mapped linearly to the ABSOLUTE non-tumour fraction (1 - purity): mean and SD of the
         pairs with ABSOLUTE, floor 0.02 -> stromal share s_i (all pairs with a score). Scenarios (cancer mean gain fixed
         at the calibrated g):  null;  (I) gain ~ s_i, immune 0;  (W) gain ~ s_i + 0.5 x p_i, p_i = ABSOLUTE purity (1 - s_i if
         missing), immune 0.  Rejection of H440.1 / H440.2 at 0.05 and 0.025.
         -> output/a440/power/{power,design}.csv       (design: no clock statistic, covariate correlations only)
  score  refuses to run without power.csv. NOT RUN at registration of this script.
    python a440.py --stage power|score [--jobs 4] [--reps 1000] [--perms 1000]   (score: --perms 10000 --sets 200)
    python a440.py --check            (2 cancers, simulated states only; prints no observed slope)
Long runs: RUN_CAP_GB=20 paper/common/run.sh a440.py --stage power
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a424 as A  # noqa: E402
import lib_a304 as L  # noqa: E402
sys.path.insert(0, str(L.EXP / "A138_cancer_estimability" / "scripts"))
import power_a304 as PW  # noqa: E402

OUT = L.OUT / "a440"
PUR_DIR = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/tcga_purity_absolute")
EST_GENES = PUR_DIR / "estimate_pkg" / "x" / "ncomms3612-s2.xlsx"
SEEDS = {"H440.1": [440, 1], "H440.2": [440, 2], "abs": [440, 3], "cptac": [440, 4], "split": [440, 5]}
MIN_CANCER = 10
K_W = 0.5            # weight of the cancer share in scenario (W)
FLOOR = 0.02         # floor of the stromal share
MARKERS = {"fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "PDGFRB"],
           "endothelial": ["PECAM1", "VWF", "CDH5", "KDR", "CLDN5", "ESAM"],
           "lymphocyte": ["CD3D", "CD3E", "CD2", "CD79A", "MS4A1", "NKG7"],
           "myeloid": ["CD68", "CD163", "LYZ", "CSF1R", "C1QA"]}
T0 = time.time()
log = A.log


# ---- ESTIMATE scores ---------------------------------------------------------------------------------------------------

def estimate_sets() -> dict:
    """ESTIMATE stromal / immune gene sets without the 14 clock genes."""
    from clocksync.genes import CLOCK_GENES
    s = pd.read_excel(EST_GENES, sheet_name="gene", header=1)
    drop = set(CLOCK_GENES)
    return {k: [g for g in s[s.Set == f"{k.capitalize()}141_UP"].Gene if g not in drop] for k in ("stromal", "immune")}


def tcga_scores(samples, cancers) -> pd.DataFrame:
    """Stromal / immune ESTIMATE scores of the tumour sample of every pair (index = patient), cached in output/a440/scores.csv."""
    cache = OUT / ("scores.csv" if len(cancers) == len(L.CANCERS) else "scores_check.csv")
    if cache.exists():
        return pd.read_csv(cache, index_col=0)
    import h138_8 as H
    sets = estimate_sets()
    rows = []
    for c in cancers:
        case, _ = L.sh.pair_frames(samples, c)
        ct, _ = L.sh.tcga_full_counts(c, case.index)
        ep = H.estimate_purity(ct.loc[case.index], sets)
        rows.append(ep[["stromal", "immune"]].assign(cancer=c))
        log("ESTIMATE scores", c, len(ep))
    t = pd.concat(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    t.to_csv(cache)
    return t


# ---- design -----------------------------------------------------------------------------------------------------------

class Design:
    """Pairs in cell order. Columns: prolif, stromal, immune, absolute; z within cancer among pairs in the model."""

    def __init__(self, cells, samples, cancers):
        ab = A.load_absolute()
        sc = tcga_scores(samples, cancers)
        rows = []
        for c in cells:
            case, _ = L.sh.pair_frames(samples, c["cancer"])
            case = case.loc[c["ann"].index]
            s = sc[sc.cancer == c["cancer"]].reindex(case.index)
            rows.append(pd.DataFrame(dict(cancer=c["cancer"], prolif=c["ann"].prolif.to_numpy(float),
                                          stromal=s.stromal.to_numpy(float), immune=s.immune.to_numpy(float),
                                          absolute=case.barcode.str[:15].map(ab).to_numpy(float)), index=c["ann"].index))
        t = pd.concat(rows).reset_index(drop=True)
        self.t = t
        self.names = [c["cancer"] for c in cells]
        self.g = np.concatenate([np.full(len(r), i) for i, r in enumerate(rows)])
        self.slices = np.cumsum([0] + [len(r) for r in rows])
        self.ok = np.isfinite(t[["prolif", "stromal", "immune"]].to_numpy()).all(1)
        keep = np.array([self.ok[self.g == i].sum() >= MIN_CANCER for i in range(len(cells))])
        self.ok &= keep[self.g]
        z = lambda col: A.zwithin(np.where(self.ok, t[col], np.nan), self.g)           # noqa: E731
        self.z = {k: z(k) for k in ("prolif", "stromal", "immune")}
        self.gk = self.g[self.ok]
        self.zk = {k: v[self.ok] for k, v in self.z.items()}
        self.absolute_ok = self.ok & np.isfinite(t.absolute.to_numpy())
        self.share = self._shares()

    def _shares(self) -> tuple[np.ndarray, np.ndarray]:
        """Stromal share s (stromal z mapped to the ABSOLUTE non-tumour fraction within cancer) and cancer share p, per pair."""
        s, p, im = (np.full(len(self.t), np.nan) for _ in range(3))
        for i in range(len(self.names)):
            m = self.g == i
            a = self.absolute_ok & m
            if a.sum() < 5:
                continue
            nt = 1 - self.t.absolute.to_numpy(float)[a]
            s[m] = np.clip(nt.mean() + nt.std(ddof=1) * self.z["stromal"][m], FLOOR, 1.0)
            pa = self.t.absolute.to_numpy(float)[m]
            p[m] = np.where(np.isfinite(pa), pa, 1 - s[m])
            im[m] = np.clip(nt.mean() + nt.std(ddof=1) * self.z["immune"][m], FLOOR, 1.0)
        self.immune_share = im
        return s, p

    def cov_matrix(self, cols=("stromal", "immune", "prolif")) -> np.ndarray:
        """Centred within-cancer covariates of the pairs in the model, n x k."""
        return np.c_[[A.demean(self.zk[k], self.gk) for k in cols]].T


def fl2(y, x, Z, g, n_perm, rng, side):
    """Freedman-Lane slope of x given Z on y; p one-sided (side 'greater' or 'less'). y, x, Z centred within g."""
    obs, p_less = A.fl_general(y if side == "less" else -y, x, Z, g, n_perm, rng)
    return (obs if side == "less" else -obs), p_less


def fit(u_all: np.ndarray, D: Design, n_perm: int, rngs: dict | None) -> dict:
    """Stromal and immune slopes of u (within-cancer model with proliferation) and one-sided permutation p."""
    y = A.demean(u_all[D.ok], D.gk)
    X = D.cov_matrix()
    xs, xi, xp = X[:, 0], X[:, 1], X[:, 2]
    res = dict(slope_stromal=A.fl_general(y, xs, X[:, 1:], D.gk, 0, None)[0],
               slope_immune=A.fl_general(y, xi, X[:, [0, 2]], D.gk, 0, None)[0])
    if rngs is not None:
        res["p_stromal"] = fl2(y, xs, X[:, 1:], D.gk, n_perm, rngs["H440.1"], "greater")[1]
        res["p_immune"] = fl2(y, xi, X[:, [0, 2]], D.gk, n_perm, rngs["H440.2"], "less")[1]
    return res


# ---- power stage ------------------------------------------------------------------------------------------------------

def gain_vector(D: Design, i: int, g0: float, scenario: str) -> np.ndarray:
    a, b = D.slices[i], D.slices[i + 1]
    s, p = D.share[0][a:b], D.share[1][a:b]
    if scenario == "null" or not np.isfinite(s).any():
        return np.full(b - a, g0)
    s = np.where(np.isfinite(s), s, np.nanmean(s))
    p = np.where(np.isfinite(p), p, 1 - s)
    if scenario == "W2":        # extra, descriptive: the cancer share is what stroma and immune cells leave (immune z mapped like stromal z)
        m = D.immune_share[a:b]
        p = np.clip(1 - s - np.where(np.isfinite(m), m, np.nanmean(m)), FLOOR, None)
    w = s if scenario == "I" else s + K_W * p
    return g0 * w / w.mean()


def one_rep(cells, D: Design, cal, scenario: str, n_perm: int, seed) -> dict:
    rng = np.random.default_rng(seed)
    us = []
    for i, cell in enumerate(cells):
        kc = cal.loc[cell["cancer"]]
        n = cell["n"]
        h = PW.cn(rng, kc.S, n)
        zn = h + PW.cn(rng, kc.psi_N2, n) + PW.cn(rng, cell["vn"], n)
        zt = gain_vector(D, i, kc.g, scenario) * h + PW.cn(rng, kc.psi_T2, n) + PW.cn(rng, cell["vt"], n)
        us.append(A.contributions(zt, zn, cell["vn"]))
    return fit(np.concatenate(us), D, n_perm, {"H440.1": rng, "H440.2": rng})


SCEN = [("null", "null"), ("I: gain ~ stromal share", "I"), ("W: stromal share + 0.5 x cancer share", "W"),
        ("W2 (extra): stromal share + 0.5 x (1 - stromal - immune share)", "W2")]


def design_table(D: Design) -> pd.DataFrame:
    """Pairs per cancer, score coverage and within-cancer correlations among covariates (never with u)."""
    names = ["stromal", "immune", "prolif", "absolute"]
    rows = []

    def corrs(m):
        out = {}
        for a_ in range(4):
            for b_ in range(a_ + 1, 4):
                v = D.t.loc[m, [names[a_], names[b_]]].dropna()
                out[f"r_{names[a_]}_{names[b_]}"] = float(np.corrcoef(v.iloc[:, 0], v.iloc[:, 1])[0, 1]) if len(v) > 3 else np.nan
        return out

    for i, c in enumerate(D.names):
        m = (D.g == i)
        rows.append(dict(cancer=c, n_pairs=int(m.sum()), n_scores=int((m & np.isfinite(D.t.stromal.to_numpy())).sum()),
                         n_in_model=int((m & D.ok).sum()), n_absolute=int((m & D.absolute_ok).sum()), **corrs(m & D.ok)))
    nm3 = ("stromal", "immune", "prolif")
    Z = np.c_[[A.demean(D.zk[k], D.gk) for k in nm3]].T
    ab = D.absolute_ok[D.ok]
    za = np.c_[Z[ab], A.demean(A.zwithin(D.t.absolute.to_numpy(float)[D.ok][ab], D.gk[ab]), D.gk[ab])]
    nm4 = nm3 + ("absolute",)
    R4 = np.corrcoef(za, rowvar=False)
    pooled = {f"r_{nm4[a_]}_{nm4[b_]}": float(R4[a_, b_]) for a_ in range(4) for b_ in range(a_ + 1, 4)}
    pooled |= {f"vif_{n}_with_absolute": float(v) for n, v in zip(nm4, np.diag(np.linalg.inv(R4)))}
    pooled |= {f"vif_{n}": float(v) for n, v in zip(nm3, np.diag(np.linalg.inv(np.corrcoef(Z, rowvar=False))))}
    rows.append(dict(cancer="pooled within cancer", n_pairs=len(D.g), n_scores=int(np.isfinite(D.t.stromal.to_numpy()).sum()),
                     n_in_model=int(D.ok.sum()), n_absolute=int(D.absolute_ok.sum()), **pooled))
    return pd.DataFrame(rows)


def setup(samples, states, ann, cancers):
    cells = [c for c in L.design(states, ann, "H304.1") if c["cancer"] in cancers]
    return cells, Design(cells, samples, cancers)


def stage_power(a, cancers):
    out = OUT / ("power_check" if a.check else "power")
    out.mkdir(parents=True, exist_ok=True)
    samples = L.sh.load_tcga()
    states = L.q.tcga_states()
    ann = L.annotations(samples)
    cells, D = setup(samples, states, ann, cancers)
    cal = PW.calibrate({c: states[c] for c in cancers}, L.reliability())
    design_table(D).to_csv(out / "design.csv", index=False)
    log(f"{int(D.ok.sum())} pairs in model, ABSOLUTE for {int(D.absolute_ok.sum())}")
    rows = []
    for si, (name, scen) in enumerate(SCEN):
        res = pd.DataFrame(Parallel(n_jobs=a.jobs)(
            delayed(one_rep)(cells, D, cal, scen, a.perms, [440, 9, si, r]) for r in range(a.reps)))
        row = dict(scenario=name, reps=len(res), mean_slope_stromal=res.slope_stromal.mean(), sd_slope_stromal=res.slope_stromal.std(),
                   mean_slope_immune=res.slope_immune.mean(), sd_slope_immune=res.slope_immune.std())
        for key, lab in (("p_stromal", "H440.1"), ("p_immune", "H440.2")):
            row[f"rej_{lab}_05"] = float((res[key] < 0.05).mean())
            row[f"rej_{lab}_025"] = float((res[key] < 0.025).mean())
        rows.append(row)
        log(name, {k: round(v, 3) for k, v in row.items() if k.startswith("rej")})
    P = pd.DataFrame(rows).set_index("scenario")
    P["H440.1_scored"] = bool(P.iloc[1]["rej_H440.1_025"] >= 0.8)
    P["H440.2_scored"] = bool(P.iloc[2]["rej_H440.2_025"] >= 0.8)
    P.reset_index().to_csv(out / "power.csv", index=False)
    log("power\n", P.round(3).to_string())


# ---- score stage (written, not run at power registration) ----------------------------------------------------------------

def slopes_se(y, X):
    return A.ols_se(y, X)


def marker_means(ct: pd.DataFrame) -> pd.DataFrame:
    """log2 CPM mean of each marker group (genes present), per sample."""
    d = ct.sum(axis=1)
    out = {}
    for k, genes in MARKERS.items():
        g = [x for x in genes if x in ct.columns]
        out[k] = np.log2(ct[g].div(d, axis=0) * 1e6 + 1).mean(axis=1)
    return pd.DataFrame(out)


def companion_slopes(D: Design, per_cancer: dict, n_sets: int) -> pd.DataFrame:
    rows = []
    for j in range(n_sets):
        u = np.concatenate([per_cancer[c][j] for c in D.names])
        rows.append(fit(u, D, 0, None))
    return pd.DataFrame(rows)


def stage_score(a, cancers):
    out = OUT / ("score_check" if a.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    pw = pd.read_csv(OUT / "power" / "power.csv")
    scored = {"H440.1": bool(pw["H440.1_scored"].iloc[0]), "H440.2": bool(pw["H440.2_scored"].iloc[0])}
    samples = L.sh.load_tcga()
    states = L.q.tcga_states()
    ann = L.annotations(samples)
    cells, D = setup(samples, states, ann, cancers)
    design_table(D).to_csv(out / "design.csv", index=False)
    u_all = A.contrib_all(cells)
    rngs = {k: np.random.default_rng(SEEDS[k]) for k in ("H440.1", "H440.2")}
    obs = fit(u_all, D, a.perms, rngs)
    per_cancer = dict(zip(D.names, Parallel(n_jobs=a.jobs)(
        delayed(A.companion_u)(c, ann[c], a.sets, samples) for c in D.names)))
    comp = companion_slopes(D, per_cancer, a.sets)
    comp.insert(0, "set", range(len(comp)))
    comp.to_csv(out / "companions.csv", index=False)
    rows = []
    for h, key, pkey, side in (("H440.1", "slope_stromal", "p_stromal", "greater"), ("H440.2", "slope_immune", "p_immune", "less")):
        s = comp[key].dropna()
        rows.append(dict(hypothesis=h, slope=obs[key], p=obs[pkey], matched_median=float(s.median()), matched_q05=float(s.quantile(.05)),
                         matched_q95=float(s.quantile(.95)), matched_n=len(s), pairs=int(D.ok.sum()), power_scored=scored[h],
                         clock_specific=bool(obs[key] > s.quantile(.95)) if side == "greater" else bool(obs[key] < s.quantile(.05))))
    T = pd.DataFrame(rows)
    T["p_holm"] = T.hypothesis.map(A.holm(dict(zip(T.hypothesis, T.p))))
    T["detected"] = (T.p_holm < 0.05) & T.clock_specific & T.power_scored
    T.to_csv(out / "tests.csv", index=False)

    # descriptive: per-cancer slopes
    pc = []
    for i, c in enumerate(D.names):
        m = (D.g == i) & D.ok
        if m.sum() < MIN_CANCER:
            continue
        X = np.c_[[D.z[k][m] - D.z[k][m].mean() for k in ("stromal", "immune", "prolif")]].T
        b, se = slopes_se(u_all[m] - u_all[m].mean(), X)
        pc.append(dict(cancer=c, n=int(m.sum()), slope_stromal=b[0], se_stromal=se[0], slope_immune=b[1], se_immune=se[1],
                       slope_prolif=b[2], se_prolif=se[2]))
    pd.DataFrame(pc).to_csv(out / "per_cancer.csv", index=False)

    # descriptive: ABSOLUTE added (pairs with ABSOLUTE), VIF in design.csv
    m = D.absolute_ok
    gm = D.g[m]
    ab = A.zwithin(D.t.absolute.to_numpy(float)[m], gm)
    cols = {k: D.z[k][m] for k in ("stromal", "immune", "prolif")} | {"absolute": ab}
    Xa = np.c_[[A.demean(v, gm) for v in cols.values()]].T
    ya = A.demean(u_all[m], gm)
    rng = np.random.default_rng(SEEDS["abs"])
    rows = []
    for j, nm in enumerate(cols):
        sl, p = A.fl_general(ya, Xa[:, j], np.delete(Xa, j, 1), gm, a.perms, rng)
        rows.append(dict(covariate=nm, slope=sl, p_less=p, p_greater=1 - p + 1 / (a.perms + 1), n=int(m.sum())))
    pd.DataFrame(rows).to_csv(out / "absolute_added.csv", index=False)

    # descriptive: marker split (log2 CPM means, z within cancer)
    mk = []
    for c in D.names:
        case, _ = L.sh.pair_frames(samples, c)
        ct, _ = L.sh.tcga_full_counts(c, case.index)
        mk.append(marker_means(ct.loc[case.index]).assign(cancer=c))
    mk = pd.concat(mk).reset_index(drop=True)
    mz = {k: A.zwithin(np.where(D.ok, mk[k].to_numpy(float), np.nan), D.g)[D.ok] for k in MARKERS}
    y = A.demean(u_all[D.ok], D.gk)
    dm = lambda v: A.demean(v, D.gk)           # noqa: E731
    rng = np.random.default_rng(SEEDS["split"])
    rows = []
    for model, cols_ in (("stromal split", ["fibroblast", "endothelial", "immune", "prolif"]),
                         ("immune split", ["stromal", "lymphocyte", "myeloid", "prolif"])):
        zz = {**mz, **D.zk}
        Xm = np.c_[[dm(zz[k]) for k in cols_]].T
        for j, nm in enumerate(cols_):
            sl, p = A.fl_general(y, Xm[:, j], np.delete(Xm, j, 1), D.gk, a.perms, rng)
            rows.append(dict(model=model, covariate=nm, slope=sl, p_less=p, p_greater=1 - p + 1 / (a.perms + 1), n=int(D.ok.sum())))
    pd.DataFrame(rows).to_csv(out / "marker_split.csv", index=False)

    cptac_scores(a, out)
    log("tests\n", T.round(4).to_string())


def cptac_scores(a, out):
    """The primary model on the CPTAC-3 pairs of A304r with ESTIMATE scores of the tumour (descriptive)."""
    import a304r as R
    import h138_8 as H
    st, ann = R.data()
    cells = R.cells_of(st, ann)
    sets = estimate_sets()
    us, g, S, I, P = [], [], [], [], []
    for i, c in enumerate(cells):
        cases, ct, _ = R.K.load_type(c["cancer"])
        ix = [cases.index(v) for v in c["ann"].index]
        ep = H.estimate_purity(ct.iloc[ix], sets)
        us.append(A.contributions(c["zt"], c["zn"], c["vn"]))
        g.append(np.full(c["n"], i))
        S.append(ep.stromal.to_numpy()); I.append(ep.immune.to_numpy()); P.append(c["ann"].prolif.to_numpy(float))
    u, g = np.concatenate(us), np.concatenate(g)
    z = lambda v: A.demean(A.zwithin(np.concatenate(v), g), g)      # noqa: E731
    X = np.c_[z(S), z(I), z(P)]
    y = A.demean(u, g)
    rng = np.random.default_rng(SEEDS["cptac"])
    rows = []
    for j, nm in enumerate(("stromal", "immune", "prolif")):
        sl, p = A.fl_general(y, X[:, j], np.delete(X, j, 1), g, a.perms, rng)
        rows.append(dict(covariate=nm, slope=sl, p_less=p, p_greater=1 - p + 1 / (a.perms + 1), types=len(cells), pairs=len(u)))
    pd.DataFrame(rows).to_csv(out / "cptac.csv", index=False)


# ---- check ------------------------------------------------------------------------------------------------------------

def check(a):
    """Code check on 2 cancers: power path on a few replicates; prints counts only."""
    a.reps, a.perms, a.jobs = 4, 50, 1
    stage_power(a, ["BRCA", "THCA"])
    a.sets = 2
    stage_score(a, ["BRCA", "THCA"])      # score path on 2 cancers, 2 matched sets, 50 permutations; output/a440/score_check (not read)
    log("check done")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"))
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=1000)
    ap.add_argument("--perms", type=int, default=None)
    ap.add_argument("--sets", type=int, default=200)
    a = ap.parse_args()
    from clocksync.config import limit_threads
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.check:
        check(a)
    elif a.stage == "power":
        a.perms = a.perms or 1000
        stage_power(a, L.CANCERS)
    elif a.stage == "score":
        a.perms = a.perms or 10_000
        stage_score(a, L.CANCERS)
    else:
        ap.error("--stage or --check required")
    log("done")


if __name__ == "__main__":
    main()
