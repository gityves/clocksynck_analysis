"""A584 (registered in paper/docs/registered_experiments.md): chronic conditions in GTEx, outputs against their own clocks in all tissues.

    python a584.py [--axes 0|10] [--jobs 6]      # ../output/{conditions,cells}[_axes10].csv
Controlled access: history, ages and matched sets stay in memory; aggregates only.
"""
import argparse
import sys
import time
import warnings
from functools import partial
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER, EXP = HERE.parents[3], HERE.parents[2]
sys.path[:0] = [str(PAPER), str(EXP / "A231_age_coupling/scripts"), str(EXP / "A233_chronic_conditions/scripts")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import matched_label as ML  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS, Waveform  # noqa: E402
from common import clock_outputs as C, gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_PERM, N_BOOT, MIN_REL = 584, 200, 2000, 1000, 0.3
HISTORY = dict(htn="MHHTN", ihd="MHHRTDIS", copd="MHCOPD", depression="MHDPRSSN", kidney_failure="MHRNLFLR", asthma="MHASTHMA", stroke="MHCVD",
               arthritis="MHARTHTS", cancer_history="MHCANCERNM", liver_disease="MHLVRDIS")
CONDITIONS = ("t2d", "obese", "htn", "ihd", "copd", "depression", "smoking", "kidney_failure", "asthma", "stroke", "arthritis", "cancer_history", "liver_disease")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def design(c):
    if c == "obese":
        return ML.Design(c, lambda q: (q.bmi >= 30, (q.bmi >= 18.5) & (q.bmi < 25)), partial(ML.match_ratio, ratio=1), min_cases=10)
    return ML.Design(c, lambda q: (q[c] == 1, q[c] == 0), ML.match_ratio, min_cases=10)


def gains(W, x, q, Y):
    """Gain of every programme (columns of Y) under each row of sample weights, both states re-centred: (a: rows x programmes, S_x)."""
    W = W / W.sum(1, keepdims=True)
    mx, my = W @ x, W @ Y
    S = W @ q - np.abs(mx) ** 2
    return ((W * np.conj(x)[None]) @ Y - my * np.conj(mx)[:, None]) / S[:, None], S


_D: dict = {}


def cell(task):
    """One cohort x tissue: states of the programme and its companions, then every condition with enough sets."""
    coh, t, prog = task
    limit_threads(1)
    X, sets = _D["X"][coh][t], {c: _D["plans"][(c, coh)].get(t) for c in CONDITIONS}
    w = _D["programmes"][prog]
    w = w.get(t) if isinstance(w, dict) else w
    if w is None or not any(sets.values()):
        return []
    i = sorted(_D["X"][coh]).index(t)
    w = C.restrict(w, X.level.index)
    Z = X.without_axes(_D["axes"], exclude=w.genes)
    zero = np.zeros(len(X.y))
    x, q = C._set_terms(Z, C.CLOCK, zero)
    Y = np.array([C._set_terms(Z, v, zero)[0] for v in (w, *C.matched_programmes(X, w, N_SETS, [SEED, i, len(coh)]))]).T
    pos, donors = {d: k for k, d in enumerate(X.y.index)}, list(X.y.index)
    out = []
    for c, ss in sets.items():
        rows = [[pos[str(d)] for d in s if str(d) in pos] for s in ss or [] if str(s[0]) in pos]
        rows = [r for r in rows if len(r) >= 2]
        if len(rows) < 10:
            continue
        M = np.full((len(rows), max(map(len, rows))), -1)
        for k, r in enumerate(rows):
            M[k, : len(r)] = r
        case, used = np.zeros(len(donors), bool), np.zeros(len(donors), bool)
        case[M[:, 0]], used[M[M >= 0]] = True, True
        ctrl = used & ~case
        W = np.array([case, ctrl, used], float)
        a, S = gains(W, x, q, Y)
        x2 = [np.mean(np.abs(x[k] - x[k].mean()) ** 2) for k in (case, ctrl)]
        rel = [S[k] / x2[k] for k in (0, 1)]
        xx, yy = x[used] - x[used].mean(), Y[used] - Y[used].mean(0)
        r = np.abs(np.conj(xx) @ yy) / np.sqrt((np.abs(xx) ** 2).sum() * (np.abs(yy) ** 2).sum(0))
        pc = float((1 + (r[1:] >= r[0]).sum()) / len(r))
        U = _D["draws"][coh][:, [_D["donors"][coh][d] for d in donors]]                      # permutations: one uniform number per person
        pick = np.where(M[None] >= 0, U[:, M], -1).argmax(2)
        P = np.zeros((len(U), len(donors)))
        P[np.arange(len(U))[:, None], M[np.arange(len(M))[None], pick]] = 1
        y0 = Y[:, :1]
        pa, pc_ = gains(P, x, q, y0)[0][:, 0], gains(used - P, x, q, y0)[0][:, 0]
        B = _D["boot"][coh][:, [_D["donors"][coh][d] for d in donors]]
        ba, bs1 = gains(B * case + 1e-12 * used, x, q, y0)
        bb, bs0 = gains(B * ctrl + 1e-12 * used, x, q, y0)
        d = (a[0] - a[1]) / a[2, 0]
        out.append(dict(condition=c, cohort=coh, tissue=t, programme=prog, cases=int(case.sum()), controls=int(ctrl.sum()), align=float(r[0]), p_companion=pc,
                        rel_case=float(rel[0]), rel_control=float(rel[1]), clock_var_ratio=float(S[0] / S[1]), read=bool(pc <= 0.05 and min(rel) >= MIN_REL),
                        d=d, null=(pa - pc_) / a[2, 0], boot=(ba[:, 0] - bb[:, 0]) / a[2, 0], logS=np.log(np.maximum(bs1, 1e-9) / np.maximum(bs0, 1e-9))))
    return out


def pooled(cells):
    """Weighted mean over cells of the complex relative change (1 / robust bootstrap variance): programme, companions, null, bootstrap."""
    v = np.array([((np.quantile(r["boot"].real, .84) - np.quantile(r["boot"].real, .16)) / 2) ** 2 for r in cells])
    w = 1 / v
    w /= w.sum()
    f = lambda k: np.tensordot(w, np.array([r[k] for r in cells]), 1)   # noqa: E731
    return f("d"), f("null"), f("boot"), w


def main(axes, jobs):
    OUT.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore")
    tag = f"_axes{axes}" if axes else ""
    cohorts = ML.load_cohorts()
    ph = gtex.phenotypes(sorted(set(HISTORY.values()))).apply(pd.to_numeric, errors="coerce")
    plans = {}
    for coh, (pb, q, _) in cohorts.items():
        q = q.drop(columns=[c for c in HISTORY if c in q])
        for c, col in HISTORY.items():
            q[c] = ph[col].where(ph[col].isin([0, 1])).reindex(q.index)
        for c in CONDITIONS:
            plans[(c, coh)] = ML.make_plan(design(c), q, pb, coh)[0]
    t = pd.read_csv(EXP / "A582_disease_outputs/output/tissue_programmes.csv")
    own = {k: Waveform(tuple(g.gene), g.amp.to_numpy(float), g.hour.to_numpy(float) * C.W24, name=k) for k, g in t.groupby("tissue") if len(g) >= 50}
    _D.update(axes=axes, plans=plans, programmes=dict(shared=C.shared_programme(), tissue=own), X={}, draws={}, boot={}, donors={})
    for coh, h in ML.COH.items():
        tissues = sorted({t for (c, co), p in plans.items() if co == coh for t in p})
        pb, don = gtex.load(tissues=tissues, hardy=h, genes="all", depth="library_size", require_tod=(coh == "fast"))
        cols = pd.Index([g for g in pb.columns if g not in ("donor", "compartment", "depth")])
        genes = list(cols[~cols.duplicated(keep=False)])
        _D["X"][coh] = {t: C.Expression.from_counts(r.set_index("donor")[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(
            don.loc[r.donor, ["age", "male", "ischaemic_h"]]) for t, r in pb.groupby("compartment")}
        donors = sorted(pb.donor.unique())
        _D["donors"][coh] = {d: i for i, d in enumerate(donors)}
        rng = np.random.default_rng([SEED, h[0]])
        _D["draws"][coh], _D["boot"][coh] = rng.random((N_PERM, len(donors))), rng.poisson(1.0, (N_BOOT, len(donors))).astype(float)
        log(coh, len(donors), "donors", len(tissues), "tissues")
        del pb
    tasks = [(coh, t, p) for coh in _D["X"] for t in sorted(_D["X"][coh]) for p in ("shared", "tissue")]
    with Pool(jobs) as pool:
        R = [r for x in pool.imap_unordered(cell, tasks) for r in x]
    keep = [k for k in R[0] if k not in ("d", "null", "boot", "logS")]
    T = pd.DataFrame([{k: r[k] for k in keep} | dict(change=r["d"][0].real, shift_h=r["d"][0].imag * HOURS, se=float(np.std(r["null"].real))) for r in R])
    T.sort_values(["programme", "condition", "cohort", "tissue"]).to_csv(OUT / f"cells{tag}.csv", index=False)
    rows = []
    for prog in ("shared", "tissue"):
        for c in CONDITIONS:
            cells = sorted((r for r in R if r["programme"] == prog and r["condition"] == c and r["read"]), key=lambda r: (r["cohort"], r["tissue"]))
            n_all = sum(r["programme"] == prog and r["condition"] == c for r in R)
            if len(cells) < 5:
                rows.append(dict(programme=prog, condition=c, cells=len(cells), cells_all=n_all))
                continue
            d, null, boot, w = pooled(cells)
            sd = float(np.quantile(null.real, .84) - np.quantile(null.real, .16)) / 2      # robust: a permuted arm can have almost no clock variance
            lo, hi = np.quantile(boot.real, [.025, .975])
            slo, shi = np.quantile(boot.imag, [.025, .975]) * HOURS
            S = np.exp(w @ np.array([r["logS"] for r in cells]))
            rows.append(dict(programme=prog, condition=c, cells=len(cells), cells_all=n_all, cases=int(np.median([r["cases"] for r in cells])), change=d[0].real, lo=lo, hi=hi, p=C._p(abs(d[0].real), np.abs(null.real)),
                             loss_limit_95=-float(np.quantile(boot.real, .05)), mde=2.8 * sd, companion_median=float(np.median(d[1:].real)), companion_q05=float(np.quantile(d[1:].real, .05)),
                             p_companion=float((1 + (d[1:].real <= d[0].real).sum()) / len(d)), shift_h=d[0].imag * HOURS, shift_lo=slo, shift_hi=shi, p_shift=C._p(abs(d[0].imag), np.abs(null.imag)),
                             clock_var_ratio=float(np.median(S)), clock_var_lo=float(np.quantile(S, .025)), clock_var_hi=float(np.quantile(S, .975))))
    P = pd.DataFrame(rows)
    for prog in ("shared", "tissue"):                                     # Holm over the 13 conditions
        k = (P.programme == prog) & P.p.notna()
        o = P[k].sort_values("p")
        P.loc[o.index, "p_holm"] = np.minimum(1, np.maximum.accumulate(o.p.to_numpy() * (len(CONDITIONS) - np.arange(len(o)))))
    P["H584_1"] = (P.change < 0) & (P.p_holm < 0.05) & (P.p_companion <= 0.05)
    P["H584_2"] = P.loss_limit_95 < 0.20
    P.to_csv(OUT / f"conditions{tag}.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40)
    print(P.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--axes", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads(4)
    main(a.axes, a.jobs)
