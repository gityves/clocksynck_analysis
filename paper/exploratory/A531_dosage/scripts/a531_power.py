"""A531 power note (registered in paper/docs/registered_experiments.md, "A531"): planted dosage coefficients on the REAL design.

BLIND rule.  No relation between real copy number and real expression is ever computed: the readout R (mean z of the log fractions of
DBP, TEF, NR1D1, NR1D2, CIART, residualised on lineage x library type) is permuted within lineage in every replicate BEFORE any planted
effect, and the real R is not used again (only its SD sets the planted size).  `real_R_never_touches_dosage()` documents the guard.

Design: A529 solid lines with copy number (line_exposures.csv); exposures = activator / repressor / genome-wide dosage; model
R ~ act + rep + genome within lineage (lineage intercepts, by within-lineage centring).  Planted: R_sim = perm_within_lineage(R)
+ b_act z(act) + b_rep z(rep), |b| = 0.25 SD(R) per SD of dosage (z = global SD of the dosage; sensitivity: within-lineage SD).
Per replicate: one-sided permutation p (2,000 permutations of exposure rows within lineage; the same 2,000 permutations are reused in
every replicate) and the specificity companion (200 dosage sets of 3 / 5 random protein-coding non-clock genes, each on the chromosome
arm of its clock gene; sets drawn once, seed 531; coefficients refitted on the same simulated R; q95 of the activator and q05 of the
repressor coefficient).   Output: output/power/{power,decision}.csv.

    python paper/exploratory/A531_dosage/scripts/a531_power.py [--check]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
import inventory as INV  # noqa: E402  (arm_table; module code runs only under main)

SEED, N_REP, N_PERM, N_SET, EFFECT = 531, 200, 2000, 200, 0.25
READOUT = ["DBP", "TEF", "NR1D1", "NR1D2", "CIART"]
OUT = HERE.parents[1] / "output" / "power"
UNITS = EXP / "A529_cell_lines" / "output" / "units"
EXPO = HERE.parents[1] / "output" / "inventory" / "line_exposures.csv"
ACT, REP = INV.ACT, INV.REP
CLOCK_ALL = set(ACT + REP + ["NR1D1", "NR1D2", "DBP", "RORA", "TEF", "CIART", "RORB", "RORC", "BHLHE40", "BHLHE41", "CSNK1D", "CSNK1E"])


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def lineage_groups(lin):
    codes = pd.factorize(lin)[0]
    return codes, [np.flatnonzero(codes == k) for k in range(codes.max() + 1)]


def center(x, groups):
    x = np.array(x, float)
    for g in groups:
        x[g] -= x[g].mean(0)
    return x


def perm_within(codes, base, rng, size=None):
    """Index vector permuting rows within lineage (size = None: one; else (size, n))."""
    n = len(codes)
    if size is None:
        pos = np.argsort(codes + rng.random(n))
        idx = np.empty(n, int); idx[base] = pos
        return idx
    pos = np.argsort(codes[None] + rng.random((size, n)), axis=1)
    idx = np.empty_like(pos); idx[:, base] = pos
    return idx


def pinv_rows(X):
    """(2, n) rows of (X'X)^-1 X' for the first two columns; X (..., n, 3)."""
    XtX = np.einsum("...ni,...nj->...ij", X, X)
    P = np.linalg.solve(XtX, np.swapaxes(X, -1, -2))
    return P[..., :2, :]


def load_data():
    ex = pd.read_csv(EXPO).set_index("ModelID")
    rows = []
    for f in sorted(UNITS.glob("*.parquet")):
        G = pd.read_parquet(f, columns=["donor", "stratum", "depth"] + READOUT)
        rows.append(G[G.donor.isin(ex.index)])
    G = pd.concat(rows).set_index("donor").loc[ex.index.intersection(pd.concat(rows).donor)]
    ex = ex.loc[G.index]
    return G, ex


def readout(G, ex):
    """R = mean z of log fractions of the five genes residualised on lineage x library type.  Returned only to be permuted."""
    fac = pd.factorize(ex.OncotreeLineage.astype(str) + "|" + G.stratum.astype(str))[0]
    y = np.log((G[READOUT].to_numpy(float) + 0.5) / G.depth.to_numpy(float)[:, None])
    for k in range(fac.max() + 1):
        y[fac == k] -= y[fac == k].mean(0)
    y /= y.std(0)
    return y.mean(1)


def companion_dosage(ex, rng):
    """(n, N_SET) activator-like (3 genes) and repressor-like (5 genes) dosages from random protein-coding non-clock genes with copy number,
    each gene on the chromosome arm of its clock gene (drawn once)."""
    arms = INV.arm_table()
    cn = pd.read_csv(INV.DM / "OmicsCNGene.csv", index_col=0).loc[ex.index]
    cn.columns = [INV.sym(c) for c in cn.columns]
    cn = cn.loc[:, ~cn.columns.duplicated()]
    L = np.log2(cn.clip(lower=INV.CN_FLOOR))
    ok = [g for g in L.columns if g in arms.index and g not in CLOCK_ALL and arms.loc[g, "gene_type"] == "protein_coding"]
    arm_pool = {a: np.array([g for g in ok if arms.loc[g, "chrarm"] == a]) for a in arms.chrarm.dropna().unique()}
    out = {}
    for name, genes in (("act", ACT), ("rep", REP)):
        cols = []
        for _ in range(N_SET):
            pick = []
            for g in genes:
                pool = arm_pool[arms.loc[g, "chrarm"]]
                pick.append(rng.choice(pool[~np.isin(pool, pick)]))
            cols.append(L[pick].mean(axis=1, skipna=True).to_numpy())
        out[name] = np.column_stack(cols)
    # check: real clock dosage reproduced from the same copy-number table (labels only)
    chk = L[ACT].mean(axis=1).to_numpy()
    assert np.allclose(chk, ex.act_dosage.to_numpy(), atol=1e-8), "activator dosage mismatch with line_exposures.csv"
    return out, arms


def real_R_never_touches_dosage():
    """Guard: R is returned by `readout` and handed only to `simulate`, which permutes it first (see `simulate`)."""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    n_rep, n_perm = (6, 200) if args.check else (N_REP, N_PERM)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    G, ex = load_data()
    n = len(G)
    log(f"lines with copy number and a frame: {n}; lineages {ex.OncotreeLineage.nunique()}")
    codes, groups = lineage_groups(ex.OncotreeLineage.astype(str).to_numpy())
    base = np.argsort(codes, kind="stable")
    R0 = readout(G, ex)
    sdR = float(R0.std())
    lin_arr = ex.OncotreeLineage.astype(str).to_numpy()
    rng = np.random.default_rng([SEED, 0])
    comp, arms = companion_dosage(ex, rng)
    log(f"companion dosages drawn ({N_SET} sets) {(time.time() - t0):.0f}s; SD(R) {sdR:.3f}")

    E = ex[["act_dosage", "rep_dosage", "genome_dosage"]].to_numpy(float)
    Xc = center(E, groups)                                    # real design, centred within lineage
    P_real = pinv_rows(Xc)                                    # (2, n)
    idx = perm_within(codes, base, np.random.default_rng([SEED, 1]), n_perm)           # (P, n)
    P_perm = pinv_rows(Xc[idx])                               # (P, 2, n): permuted exposure rows (centred columns stay centred)
    Dc = np.stack([center(np.column_stack([comp["act"][:, c], comp["rep"][:, c], E[:, 2]]), groups) for c in range(N_SET)])  # (S, n, 3)
    P_comp = pinv_rows(Dc)                                    # (S, 2, n)

    z_glob = (E[:, :2] - E[:, :2].mean(0)) / E[:, :2].std(0)
    zc_within = center(E[:, :2], groups)
    z_within = zc_within / zc_within.std(0)                  # sensitivity: SD of the within-lineage dosage
    scen = [("null", 0, 0), ("act_only", 1, 0), ("rep_only", 0, -1), ("both", 1, -1)]
    rows = []
    for zname, Z in (("global_SD", z_glob), ("within_lineage_SD", z_within)):
        for sname, ba, br in scen:
            if sname == "null" and zname != "global_SD":
                continue
            rg = np.random.default_rng([SEED, 2, [s[0] for s in scen].index(sname), 0 if zname == "global_SD" else 1])
            for rep in range(n_rep):
                Rp = R0[perm_within(codes, base, rg)]                          # real relation destroyed BEFORE any effect
                R = Rp + EFFECT * sdR * (ba * Z[:, 0] + br * Z[:, 1])
                yc = center(R[:, None], groups)[:, 0]
                b = P_real @ yc
                bp = P_perm @ yc                                              # (P, 2)
                bc = P_comp @ yc                                              # (S, 2)
                pa = (1 + np.sum(bp[:, 0] >= b[0])) / (1 + len(bp))
                pr = (1 + np.sum(bp[:, 1] <= b[1])) / (1 + len(bp))
                qa, qr = np.quantile(bc[:, 0], .95), np.quantile(bc[:, 1], .05)
                rows.append(dict(z_scale=zname, scenario=sname, rep=rep, b_act=b[0], b_rep=b[1], p_act=pa, p_rep=pr, comp_q95_act=qa, comp_q05_rep=qr,
                                 pass_h531_1=bool(b[0] > 0 and pa < .05 and b[0] > qa), pass_h531_2=bool(b[1] < 0 and pr < .05 and b[1] < qr)))
            log(f"{zname} {sname} done {(time.time() - t0):.0f}s")
    R = pd.DataFrame(rows)
    key = ["z_scale", "scenario"]
    Pw = R.groupby(key).agg(n_rep=("rep", "size"), mean_b_act=("b_act", "mean"), mean_b_rep=("b_rep", "mean"),
                            act_p_lt_05=("p_act", lambda x: (x < .05).mean()), rep_p_lt_05=("p_rep", lambda x: (x < .05).mean()),
                            mean_comp_q95_act=("comp_q95_act", "mean"), mean_comp_q05_rep=("comp_q05_rep", "mean"),
                            pass_h531_1=("pass_h531_1", "mean"), pass_h531_2=("pass_h531_2", "mean")).reset_index()
    sfx = "_check" if args.check else ""
    Pw.to_csv(OUT / f"power{sfx}.csv", index=False)
    g = Pw.set_index(key)
    d = []
    for zname in ("global_SD", "within_lineage_SD"):
        d.append(dict(z_scale=zname, n_lines=n, n_rep=n_rep, n_perm=n_perm,
                      type1_h531_1_pass_b0=g.loc[("global_SD", "null"), "pass_h531_1"], type1_h531_2_pass_b0=g.loc[("global_SD", "null"), "pass_h531_2"],
                      type1_act_p_lt_05_b0=g.loc[("global_SD", "null"), "act_p_lt_05"], type1_rep_p_lt_05_b0=g.loc[("global_SD", "null"), "rep_p_lt_05"],
                      h531_1_pass_both=g.loc[(zname, "both"), "pass_h531_1"], h531_1_pass_act_only=g.loc[(zname, "act_only"), "pass_h531_1"],
                      h531_2_pass_both=g.loc[(zname, "both"), "pass_h531_2"], h531_2_pass_rep_only=g.loc[(zname, "rep_only"), "pass_h531_2"]))
    D = pd.DataFrame(d)
    for h, a, b_ in (("h531_1", "both", "act_only"), ("h531_2", "both", "rep_only")):
        D[f"{h}_decidable"] = (D[f"{h}_pass_{a}"] >= .8) & (D[f"{h}_pass_{b_}"] >= .8)
        D[f"{h}_decidable_planted_together"] = D[f"{h}_pass_{a}"] >= .8
    D.to_csv(OUT / f"decision{sfx}.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("power\n" + Pw.round(3).to_string(index=False) + "\ndecision\n" + D.T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
