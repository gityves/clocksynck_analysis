"""A461: does E4 flag, without times and at hospital hours, the GTEx tissues whose clock states are elliptic under the
fixed waveform (A459), and only those?

    a461.py [--jobs 4]

GTEx fast deaths, the 40 tissues of `gtex_benchmark_40`, global waveform; the benchmark's window draws (n 80, 10 draws,
its seeds). Per draw and tissue: E4 (`gene_loadings`, host of every other tissue, 200 permutations) and its off-plane
block (`block="off_plane"`), on one host fit; tissues with >= 5 donors enter the hosts, those with >= 20 are tested. Truth (A459 timed): elliptic = q_F < 0.05 (8), conformal = e_c <= 0.10 (20).
V461.1 (E4) / V461.2 (block): AUC of the per-tissue flag rate, elliptic vs the other 32, >= 0.75 and above the q95 of
2000 label permutations; mean flag rate of the conformal tissues <= 0.10. Descriptive: coverage of A459's window bias
(n 80) by the bound 2.1 x off-plane fraction x 0.78 rad. Outputs (aggregates only): output/{tissues,tests}.csv.
"""

from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
sys.path.insert(0, str(ROOT / "paper/results/figure_1/scripts/method"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

from common import cli  # noqa: E402

OUT = HERE.parent / "output"
A459 = ROOT / "paper/exploratory/A459_waveform_ellipse/output/timed"
N, DRAWS, N_PERM, MIN_N, BOUND, RHO = 80, 10, 200, 20, 2.1, 0.78
W = 2 * np.pi / 24


def one_draw(i, donors):
    import compute_gtex_benchmark as B
    import clocksync as cs
    from clocksync.config import limit_threads

    limit_threads(1)
    t0 = time.time()
    data = B.load(B.working_hours_tissues())
    tab = B.clock_table(data, donors)
    cnt = tab.compartment.value_counts()
    tab = tab[tab.compartment.isin(cnt[cnt >= 5].index)].drop(columns="tod")  # hosts: benchmark rule
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = cs.Dataset(tab, anchors=sorted(tab.compartment.unique()), waveform=cs.gtex()).joint()
        cache, against = {}, st._against_host
        st._against_host = lambda k, hosts=None: cache.setdefault(k, against(k, hosts))  # one host fit per tissue
        rows = []
        for k in sorted(cnt[cnt >= MIN_N].index):  # tested: >= MIN_N donors in the draw
            _, e4 = st.gene_loadings(k, n_perm=N_PERM, seed=1000 * i + len(rows))
            _, off = st.gene_loadings(k, block="off_plane")
            rows.append(dict(draw=i, tissue=k, n=int(off.n_resections), p_e4=e4.p, p_off=off.p,
                             off_fraction=off.off_fraction))
    print(f"draw {i}: {len(rows)} tissues, {time.time() - t0:.0f} s", flush=True)
    return rows


def auc(score, pos):
    s, p = np.asarray(score, float), np.asarray(pos, bool)
    return float(np.mean([(a > b) + 0.5 * (a == b) for a in s[p] for b in s[~p]]))


def main():
    ap = cli.parser(__doc__)
    args = ap.parse_args()
    cli.setup(args)
    import compute_gtex_benchmark as B

    OUT.mkdir(parents=True, exist_ok=True)
    data = B.load(B.working_hours_tissues())
    D = B.draws(data, N, max(B.DRAWS_80.values()))  # the benchmark's own draws (seed 2026)
    rows = Parallel(n_jobs=args.jobs)(delayed(one_draw)(i, D["window", i]) for i in range(DRAWS))
    R = pd.DataFrame([r for rr in rows for r in rr])
    T = pd.read_csv(A459 / "tissues.csv", index_col=0)
    agg = R.groupby("tissue").agg(draws=("draw", "size"), n_median=("n", "median"),
                                  flag_e4=("p_e4", lambda p: np.mean(p < 0.05)), flag_off=("p_off", lambda p: np.mean(p < 0.05)),
                                  p_e4_median=("p_e4", "median"), p_off_median=("p_off", "median"),
                                  off_fraction_median=("off_fraction", "median"))
    agg["elliptic"] = T.q_F.reindex(agg.index) < 0.05
    agg["conformal"] = T.e_c.reindex(agg.index) <= 0.10
    agg["e_c"] = T.e_c.reindex(agg.index)
    bias = pd.read_csv(A459 / "bias.csv", index_col=0).query("n == 80 and design == 'window'").obs_offset_h
    agg["bias_window_h"] = bias.reindex(agg.index)
    agg["bound_h"] = BOUND * agg.off_fraction_median * RHO / W
    agg.to_csv(OUT / "tissues.csv")
    rng = np.random.default_rng(461)
    tests = []
    for name, col in (("V461.1 E4", "flag_e4"), ("V461.2 off-plane", "flag_off")):
        a = auc(agg[col], agg.elliptic)
        null = np.array([auc(agg[col], rng.permutation(agg.elliptic.to_numpy())) for _ in range(2000)])
        cal = float(agg.loc[agg.conformal, col].mean())
        tests.append(dict(test=name, auc=a, auc_null_q95=float(np.quantile(null, 0.95)), calibration=cal,
                          n_elliptic=int(agg.elliptic.sum()), n_conformal=int(agg.conformal.sum()),
                          verdict="PASS" if a >= 0.75 and a > np.quantile(null, 0.95) and cal <= 0.10 else "FAIL"))
    k = agg.bias_window_h.notna()
    tests.append(dict(test="bound coverage (descriptive)", coverage=float(np.mean(agg.bias_window_h[k].abs() <= agg.bound_h[k])),
                      n_tissues=int(k.sum())))
    tests = pd.DataFrame(tests)
    tests.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 200)
    print(agg.round(3).sort_values("e_c").to_string())
    print(tests.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
