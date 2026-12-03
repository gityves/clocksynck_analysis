"""A458: the one-step NB grid likelihood (spec §6) on the figure 1 GTEx hidden-time benchmark, against clocksync.

    score_a458.py --stage check            simulations from the model at the window design (recovery, sign convention)
    score_a458.py --stage score [--jobs 4] the benchmark draws (n 10-80, window and full, 10 draws), paired with clocksync's cached runs

Draws, cross-fitted waveform and truth are those of `results/figure_1/scripts/method/compute_gtex_benchmark.py` (imported).
Outputs (aggregates only, no per-donor phases): output/{check,tissues,host,runs_meta,paired,summary}.csv, per-run caches output/runs/.
"""

from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PATHS = (str(HERE), str(ROOT / "paper"), str(ROOT / "paper/results/figure_1/scripts/method"))
sys.path[:0] = [p for p in PATHS if p not in sys.path]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import cli  # noqa: E402

OUT = HERE.parent / "output"
BENCH = ROOT / "paper/results/figure_1/output/method/gtex_benchmark"
NS = (10, 20, 40, 80)
N_DRAWS = 10
N_BOOT = 2000


def estimates(fit) -> pd.DataFrame:
    return pd.DataFrame({"amplitude": fit.amplitude, "offset_h": fit.offset_h, "kappa": fit.kappa, "own_R": fit.own_R},
                        index=pd.Index(fit.compartments, name="compartment"))


# ---- code check ---------------------------------------------------------------------------------------------------------

def check(reps: int = 5):
    import torch

    import clocksync as cs
    from common.benchmark import evaluate as ev
    import onestep as M

    torch.set_num_threads(4)
    wf = cs.gtex()
    amp, psi = np.asarray(wf.amp), np.asarray(wf.psi)
    K, n = 8, 80
    rows = []
    for rep in range(reps):
        rng = np.random.default_rng(458 + rep)
        theta = np.r_[0, rng.uniform(-3, 3, K - 1)] * M.W
        a = np.r_[1, np.exp(rng.normal(0, 0.3, K - 1))]
        kappa = rng.uniform(5, 50, K)
        X, N, mask, phi = M.simulate(n, K, amp, psi, rng, theta, a, kappa, kappa0=4.0, phibar=13 * M.W)
        t0 = time.time()
        f = M.fit(X, N, mask, amp, psi, 0, [f"t{k}" for k in range(K)])
        # sign convention: timed csvd on the true host phases (hours) must give the same offsets
        times = pd.Series(phi / M.W % 24, index=[f"d{i}" for i in range(n)])
        C = {}
        for k in range(K):
            counts = pd.DataFrame(X[:, k], index=times.index, columns=list(wf.genes))
            lg = np.log2(counts.div(N[:, k], axis=0) * 1e6 + 1)
            C[f"t{k}"] = ev.gene_rhythms(lg, times, list(wf.genes))
        tv = ev.csvd_tissues(pd.DataFrame(C), "t0")
        host_err = np.angle(np.exp(1j * (f.host_phase - phi)))
        host_err = np.abs(np.angle(np.exp(1j * (host_err - np.angle(np.exp(1j * host_err).mean())))))
        for k in range(1, K):
            rows.append(dict(rep=rep, k=k, theta_true_h=theta[k] / M.W, theta_hat_h=f.offset_h[k],
                             theta_err_h=float(np.angle(np.exp(1j * (f.theta[k] - theta[k]))) / M.W),
                             log_a_err=float(np.log(f.amplitude[k] / a[k])), kappa_true=kappa[k], kappa_hat=f.kappa[k],
                             csvd_timed_h=tv.offset_h.iloc[k], kappa0_hat=f.kappa0, phibar_hat_h=f.phibar / M.W,
                             host_err_h_median=float(np.median(host_err)) / M.W, converged=f.converged, n_iter=f.n_iter,
                             runtime_s=round(time.time() - t0, 1)))
        print(rep, f"{time.time() - t0:.0f} s", flush=True)
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "check.csv", index=False)
    print(df.round(3).to_string(index=False))
    print("median |theta err| h", df.theta_err_h.abs().median().round(3), "median |log a err|", df.log_a_err.abs().median().round(3),
          "sign: corr(theta_hat, csvd_timed)", np.corrcoef(df.theta_hat_h, df.csvd_timed_h)[0, 1].round(3))


# ---- scoring ------------------------------------------------------------------------------------------------------------

def one_run(n, design, i, donors, table, tod):
    sys.path[:0] = [p for p in PATHS if p not in sys.path]  # loky workers
    import torch

    import compute_gtex_benchmark as B
    import onestep as M

    torch.set_num_threads(4)
    f = OUT / "runs" / f"onestep_n{n}_{design}_{i}.pkl"
    if f.exists():
        return pd.read_pickle(f)
    t0 = time.time()
    tab = table[table.donor.isin(donors)]
    cnt = tab.compartment.value_counts()
    tab = tab[tab.compartment.isin(cnt[cnt >= 5].index)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = B.cross_fit_waveform(table, donors)
    comps = [B.REF] + sorted(set(tab.compartment) - {B.REF})
    X, N, mask, dn, comps = M.from_table(tab, list(wf.genes), comps)
    fit = M.fit(X, N, mask, np.asarray(wf.amp), np.asarray(wf.psi), 0, comps)
    est = estimates(fit)
    true = tod.loc[dn].to_numpy() * M.W
    e = np.angle(np.exp(1j * (fit.host_phase - true)))
    rot = np.angle(np.exp(1j * e).mean())
    host = dict(host_mae_h=float(np.median(np.abs(np.angle(np.exp(1j * (e - rot)))))) / M.W, host_rotation_h=rot / M.W,
                host_circ_R=float(np.abs(np.exp(1j * e).mean())), kappa0=fit.kappa0, phibar_h=fit.phibar / M.W,
                loglik=fit.loglik, n_iter=fit.n_iter, converged=fit.converged, runtime_s=round(time.time() - t0, 1))
    r = {"est": est, "host": host}
    pd.to_pickle(r, f)
    print("onestep", f"n{n}", design, i, f"{time.time() - t0:.0f} s", flush=True)
    return r


def boot_ci(d, rng):
    m = np.array([rng.choice(d, len(d)).mean() for _ in range(N_BOOT)])
    return d.mean(), *np.quantile(m, [0.025, 0.975])


def score(jobs: int):
    from joblib import Parallel, delayed

    import compute_gtex_benchmark as B
    from common.benchmark import evaluate as ev

    (OUT / "runs").mkdir(parents=True, exist_ok=True)
    data = B.load(B.TISSUES)
    tod = B.donor_times(data)
    table = B.clock_table(data)
    truth = pd.read_csv(BENCH / "truth.csv", index_col=0)
    tasks = []
    for n in NS:
        D = B.draws(data, n, max((B.DRAWS_80 if n == 80 else B.DRAWS_SWEEP).values()))
        tasks += [(n, d, i, D[d, i]) for d in B.DESIGNS for i in range(N_DRAWS)]
    res = Parallel(n_jobs=jobs, backend="loky")(delayed(one_run)(n, d, i, dn, table, tod) for n, d, i, dn in tasks)

    T, H = [], []
    for (n, d, i, _), r in zip(tasks, res):
        key = dict(n=n, design=d, draw=i)
        T.append(ev.tissue_errors(r["est"], truth).join(r["est"][["kappa", "own_R"]]).assign(method="onestep", **key))
        cs_run = pd.read_pickle(BENCH / "runs" / f"clocksync_n{n}_{d}_{i}.pkl")
        T.append(pd.concat(cs_run["tissues"]).drop(columns=["method", "n", "design", "draw"], errors="ignore")
                 .assign(method="clocksync", **key))
        H.append(dict(**r["host"], **key))
    T = pd.concat(T).rename_axis("tissue").reset_index()
    T = T[T.tissue != B.REF]
    T["failed"] = T.log2_amp_err.isna() | (T.log2_amp_err.abs() > B.AMP_FAIL) | (T.offset_err_h.abs() > B.OFFSET_FAIL)
    T.to_csv(OUT / "tissues.csv", index=False)
    pd.DataFrame(H).to_csv(OUT / "host.csv", index=False)

    per_draw = (T.assign(aoff=T.offset_err_h.abs(), aamp=T.log2_amp_err.abs())
                .groupby(["method", "design", "n", "draw"]).agg(off=("aoff", "median"), amp=("aamp", "median"), fail=("failed", "mean"))
                .reset_index())
    rng = np.random.default_rng(458)
    rows = []
    for (d, n), g in per_draw.groupby(["design", "n"]):
        w = g.pivot(index="draw", columns="method")
        row = dict(design=d, n=n)
        for q, margin in (("off", 0.25), ("amp", 0.05)):
            diff = (w[q, "onestep"] - w[q, "clocksync"]).dropna().to_numpy()
            mean, lo, hi = boot_ci(diff, rng)
            verdict = "BETTER" if hi < 0 else "NON-INFERIOR" if hi < margin else "WORSE" if lo > 0 else "inconclusive"
            row.update({f"{q}_onestep": w[q, "onestep"].mean(), f"{q}_clocksync": w[q, "clocksync"].mean(),
                        f"{q}_diff": mean, f"{q}_lo": lo, f"{q}_hi": hi, f"{q}_verdict": verdict})
        row.update(fail_onestep=w["fail", "onestep"].mean(), fail_clocksync=w["fail", "clocksync"].mean())
        # agreement of the two estimators per tissue (descriptive)
        a = T[(T.design == d) & (T.n == n)].pivot_table(index=["draw", "tissue"], columns="method", values=["offset_h", "log2_amp"]).dropna()
        row.update(r_offset_agree=np.corrcoef(a["offset_h", "onestep"], a["offset_h", "clocksync"])[0, 1],
                   r_amp_agree=np.corrcoef(a["log2_amp", "onestep"], a["log2_amp", "clocksync"])[0, 1])
        rows.append(row)
    P = pd.DataFrame(rows)
    P.to_csv(OUT / "paired.csv", index=False)
    pd.set_option("display.width", 250)
    print(P.round(3).to_string(index=False))
    print(pd.DataFrame(H).groupby(["design", "n"])[["host_mae_h", "host_circ_R", "kappa0", "runtime_s", "converged"]].median().round(3))


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--stage", choices=("check", "score"), required=True)
    args = ap.parse_args()
    cli.setup(args)
    check() if args.stage == "check" else score(args.jobs)


if __name__ == "__main__":
    main()
