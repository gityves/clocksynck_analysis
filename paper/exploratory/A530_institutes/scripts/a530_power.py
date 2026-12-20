"""A530 power note (registered in paper/docs/registered_experiments.md, "A530" and "A530 data note"): planted static / handling states
on the REAL design of the 126 lines paired between the Broad (A529 frames, RSEM) and Sanger (units_rsem).

BLIND rule.  No clock-gene statistic of the real Sanger profiles is computed: each Sanger clock gene's log fractions are permuted across
lines within the lineage factor BEFORE the state is planted (`simulate`).  The real Broad clock genes (seen in A529) give the
planted states and the fixed C_B.  Companion statistics use non-clock genes of both institutes (`pseudo_waveforms`), computed once.

Factor: lineage of the paired line, lineages with < 5 paired lines merged into "other solid"; Broad counts residualised on factor + library type,
Sanger on factor; permutations and bootstraps within the factor.  One pooled unit.
Planting (scale 1): the 14-gene planted log-fraction change delta (n x 14, natural log) is turned into binomial thinning of the permuted
Sanger counts with keep probability exp(delta - max over lines of delta, per gene) (the `thin_clock` rule, applied gene by gene):
  S (static)   delta = the line's own Broad residualised 14-gene log-fraction state;
  H (handling) delta = the Broad state of another line of the same factor (a random cyclic shift of a random order within factor,
               new at every replicate; no line keeps its own).
Per replicate: C_B (fixed), C_S, C_x = `a486.c_cross(Broad, Sanger)`, Q = C_x / sqrt(C_B C_S) (if both > 0), permutation p of C_x (whole
Sanger rows permuted within factor), p of C_S (per-gene permutation within factor), bootstrap Q upper bound (95th percentile of the bootstrap Q:
upper end of the 90 % interval; residualised states resampled, not re-residualised).
Decision rules as registered (see decision.csv columns).   Output: output/power/{power,decision,companions}.csv

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A530_institutes/scripts/a530_power.py --jobs 4     [--check: few replicates]
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
EXP = HERE.parents[2]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(EXP / "A401_cancer_timekeeping" / "scripts"))
sys.path.insert(0, str(EXP / "A486_cell_synchrony" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a486  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from common import development as dev  # noqa: E402

BASE = a486.BASE
SEED, N_REP, N_PERM, N_BOOT, N_SET, MIN_LINES = 530, 200, 2000, 500, 200, 5
OUT = HERE.parents[1] / "output" / "power"
A529 = EXP / "A529_cell_lines" / "output" / "units"
SANGER = HERE.parents[1] / "output" / "units_rsem"
PAIRS = HERE.parents[1] / "output" / "units" / "paired_models.csv"
G14 = list(BASE.genes)
_S: dict = {}


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def fname(lin):
    return f"{lin.replace('/', '_').replace(' ', '_')}.parquet"


def load():
    """Broad and Sanger count frames of the paired lines, same row order; lineage factor; residual makers."""
    pm = pd.read_csv(PAIRS)
    B, S = [], []
    for lin, m in pm.groupby("OncotreeLineage"):
        b = pd.read_parquet(A529 / fname(lin)).set_index("donor").loc[m.BROAD_ID]
        s = pd.read_parquet(SANGER / fname(lin)).set_index("donor").loc[m.BROAD_ID]
        B.append(b); S.append(s)
    B, S = pd.concat(B), pd.concat(S)
    assert (B.index == S.index).all() and len(B) == 126
    lin = pm.set_index("BROAD_ID").OncotreeLineage.loc[B.index]
    cnt = lin.value_counts()
    fac = lin.where(lin.map(cnt) >= MIN_LINES, "other solid")
    genes = [g for g in B.columns if g not in ("compartment", "stratum", "depth") and g in S.columns]
    return B, S, fac, genes


def residual_maker(*cols):
    n = len(cols[0])
    Z = np.column_stack([pd.get_dummies(pd.Series(np.asarray(c).astype(str)), drop_first=True).to_numpy(float) for c in cols])
    M = np.column_stack([np.ones(n), Z])
    return np.eye(n) - M @ np.linalg.pinv(M)


def y_of(R, counts, depth):
    return R @ np.log((counts + 0.5) / depth[:, None])


def perm_rows(codes, base, rng, G=None):
    """Within-factor permutation: one row index vector (G None) or per-gene index matrix (n, G)."""
    n = len(codes)
    if G is None:
        pos = np.argsort(codes + rng.random(n)); idx = np.empty(n, int); idx[base] = pos
        return idx
    pos = np.argsort(codes[:, None] + rng.random((n, G)), axis=0); idx = np.empty_like(pos); idx[base] = pos
    return idx


def boot_idx(groups, rng):
    return np.concatenate([rng.choice(g, len(g)) for g in groups])


def Q_of(cb, cs, cx):
    return cx / np.sqrt(cb * cs) if cb > 0 and cs > 0 else np.nan


def sim_task(t):
    sc, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _S
    rng = np.random.default_rng([SEED, 1, 0 if sc == "S" else 1, rep])
    n, codes, base, groups = S["n"], S["codes"], S["base"], S["groups"]
    # Sanger clock genes: log fractions permuted across lines within factor (real structure destroyed) ...
    frac = S["cntS14"] / S["depS"][:, None]
    idx = perm_rows(codes, base, rng, len(G14))
    cnt = np.round(frac[idx, np.arange(len(G14))] * S["depS"][:, None]).astype(np.int64)
    # ... then thinned toward the planted Broad state
    if sc == "S":
        delta = S["yB14"]
    else:
        order = np.concatenate([rng.permutation(g) for g in groups])
        src = np.empty(n, int)
        pos = 0
        for g in groups:
            o = order[pos:pos + len(g)]; pos += len(g)
            src[o] = np.roll(o, 1)
        delta = S["yB14"][src]
    cnt = rng.binomial(cnt, np.exp(delta - delta.max(0))).astype(float)
    yS = y_of(S["RS"], cnt, S["depS"])
    yB = S["yB14"]
    cs, cx = float(signed_coherence(yS, BASE)), a486.c_cross(yB, yS, BASE)
    cb = S["CB"]
    nx = np.array([a486.c_cross(yB, yS[perm_rows(codes, base, rng)], BASE) for _ in range(S["n_perm"])])
    ns = np.array([signed_coherence(yS[perm_rows(codes, base, rng, len(G14)), np.arange(len(G14))], BASE) for _ in range(S["n_perm"])])
    qb = []
    for _ in range(S["n_boot"]):
        b = boot_idx(groups, rng)
        qb.append(Q_of(signed_coherence(yB[b], BASE), signed_coherence(yS[b], BASE), a486.c_cross(yB[b], yS[b], BASE)))
    qb = np.array(qb)
    ok = np.isfinite(qb)
    p = lambda o, nl: float((1 + np.sum(nl >= o)) / (1 + len(nl)))
    cq = S["cq95"]
    return dict(scenario=sc, rep=rep, C_B=cb, C_S=cs, C_x=cx, Q=Q_of(cb, cs, cx), p_x=p(cx, nx), p_S=p(cs, ns),
                x_above_q95=bool(cx > cq["matched_x"] and cx > cq["responsive_x"]), S_above_q95=bool(cs > cq["matched_S"] and cs > cq["responsive_S"]),
                Q_upper90=float(np.quantile(qb[ok], .95)) if ok.mean() >= .5 else np.nan, boot_Q_defined=float(ok.mean()))


def companions(B, S, genes, RB, RS, rng):
    """C_B, C_S, C_x, Q of 200 matched and 200 responsive pseudo-waveform sets (non-clock genes, real Broad and real Sanger profiles)."""
    cb, cs = B.loc[:, genes], S.loc[:, genes]
    keep = (cb.mean() >= 5) & (cs.mean() >= 5)
    lm = dev.log_mean(cb.loc[:, keep], B.depth.to_numpy(float))
    rows = []
    for kind in ("matched", "responsive"):
        for j, w in enumerate(pseudo_waveforms(lm, N_SET, rng, BASE, kind)):
            yb = y_of(RB, B[list(w.genes)].to_numpy(float), B.depth.to_numpy(float))
            ys = y_of(RS, S[list(w.genes)].to_numpy(float), S.depth.to_numpy(float))
            b, s, x = float(signed_coherence(yb, w)), float(signed_coherence(ys, w)), a486.c_cross(yb, ys, w)
            rows.append(dict(family=kind, set=j, C_B=b, C_S=s, C_x=x, Q=Q_of(b, s, x), genes="+".join(w.genes)))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    n_rep, n_perm, n_boot = (4, 200, 50) if args.check else (N_REP, N_PERM, N_BOOT)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    B, S, fac, genes = load()
    n = len(B)
    codes = pd.factorize(fac.to_numpy())[0]
    groups = [np.flatnonzero(codes == k) for k in range(codes.max() + 1)]
    log(f"{n} paired lines, factor {fac.value_counts().to_dict()}, {len(genes)} common genes")
    RB, RS = residual_maker(fac, B.stratum), residual_maker(fac)
    yB14 = y_of(RB, B[G14].to_numpy(float), B.depth.to_numpy(float))
    CB = float(signed_coherence(yB14, BASE))     # real Broad (A529 data, seen)
    cmp_ = companions(B, S, genes, RB, RS, np.random.default_rng([SEED, 9]))
    q95 = {}
    for kind in ("matched", "responsive"):
        c = cmp_[cmp_.family == kind]
        q95.update({f"{kind}_S": float(c.C_S.quantile(.95)), f"{kind}_x": float(c.C_x.quantile(.95)), f"{kind}_Q": float(c.Q.quantile(.95))})
    cmp_.to_csv(OUT / ("companions_check.csv" if args.check else "companions.csv"), index=False)
    log(f"C_B (real Broad) {CB:.3f}; companion q95 {q95} ({(time.time() - t0):.0f}s)")
    _S.update(n=n, codes=codes, base=np.argsort(codes, kind="stable"), groups=groups, RS=RS, yB14=yB14, CB=CB, cq95=q95,
              cntS14=S[G14].to_numpy(float), depS=S.depth.to_numpy(float), n_perm=n_perm, n_boot=n_boot)
    tasks = [(sc, r) for r in range(n_rep) for sc in ("S", "H")]
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(sim_task, tasks, chunksize=1)):
            res.append(r)
            if (i + 1) % 10 == 0 or i + 1 == len(tasks):
                log(f"simulations {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(res).sort_values(["scenario", "rep"])
    qthr = float(R[R.scenario == "S"].Q.quantile(.05))
    R["p530_0"] = (R.p_S < .05) & R.S_above_q95
    R["h530_1"] = (R.p_x < .05) & R.x_above_q95
    R["h530_2_rule"] = R.Q_upper90 < qthr
    sfx = "_check" if args.check else ""
    R.to_csv(OUT / f"replicates{sfx}.csv", index=False)
    Pw = R.groupby("scenario").agg(n_rep=("rep", "size"), mean_C_B=("C_B", "mean"), mean_C_S=("C_S", "mean"), mean_C_x=("C_x", "mean"),
                                   median_Q=("Q", "median"), q05_Q=("Q", lambda x: x.quantile(.05)), q95_Q=("Q", lambda x: x.quantile(.95)),
                                   mean_Q_upper90=("Q_upper90", "mean"), p530_0=("p530_0", "mean"), p_S_lt_05=("p_S", lambda x: (x < .05).mean()),
                                   p_x_lt_05=("p_x", lambda x: (x < .05).mean()), x_above_both_q95=("x_above_q95", "mean"),
                                   h530_1=("h530_1", "mean"), h530_2_rule=("h530_2_rule", "mean"), Q_undefined=("Q", lambda x: x.isna().mean())).reset_index()
    Pw.to_csv(OUT / f"power{sfx}.csv", index=False)
    g = Pw.set_index("scenario")
    D = pd.DataFrame([dict(n_lines=n, n_rep=n_rep, n_perm=n_perm, n_boot=n_boot, C_B_real_broad=CB, Q_threshold_q05_under_S=qthr,
                           **{f"companion_q95_{k}": v for k, v in q95.items()},
                           p530_0_under_S=g.loc["S", "p530_0"], h530_1_pass_S=g.loc["S", "h530_1"], h530_1_pass_H=g.loc["H", "h530_1"],
                           h530_2_rule_fires_H=g.loc["H", "h530_2_rule"], h530_2_rule_fires_S=g.loc["S", "h530_2_rule"],
                           h530_1_decidable=bool(g.loc["S", "h530_1"] >= .8 and g.loc["H", "h530_1"] <= .1),
                           h530_2_decidable=bool(g.loc["H", "h530_2_rule"] >= .8 and g.loc["S", "h530_2_rule"] <= .2))])
    D.to_csv(OUT / f"decision{sfx}.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("power\n" + Pw.round(3).T.to_string() + "\ndecision\n" + D.T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
