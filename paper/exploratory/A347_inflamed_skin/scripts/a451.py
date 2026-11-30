"""A451 (registered in `paper/docs/registered_experiments.md`): does the psoriatic delay hold on the core loop in the
A54 held-out series, never used for discovery?  The A347 statistic (`a347.py`) on the six gated held-out series
(`common/datasets/skin_paired_heldout`; GSE66511 failed the A54 gate), unit = patient, lesional minus non-lesional.

  --stage power   swap nulls only: SD of the pooled core-loop (and 14-gene) swap-null offset (10,000 swaps), MDE =
                  2.49 SD; scored only if the core MDE <= 0.75 h. Weights: the stored A54 1 / se^2 (14-gene; nothing is
                  computed on the real labels). Data check: the 14-gene pooled offset with the A54 weights against the
                  stored A54 value (-0.932 h; not blind).
  --stage score   (one run, after the power note) H451.1: core-loop pooled offset, one-sided swap p, q against the
                  matched family with V451 calibration; D451: narrow / broad responsive q, per-series offsets, the
                  14-minus-core paired difference on 2,000 shared patient bootstraps within series.
  --smoke         score code path on labels randomly swapped within patient, reduced sizes (no real value).

Seeds: swaps [451, 99] (first 2,000 rows calibrate the companions), companions [451, family] (0 matched, 1 responsive,
2 broad), weights [451, 9, series, readout], paired bootstrap [451, 3].

    python a451.py --stage power
    python a451.py --stage score --smoke | --go
Outputs (`../output/a451/`): power.csv; score: families.csv, per_series.csv, paired.csv, hypotheses.csv.
"""
import argparse
import importlib.util
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import a347 as M  # noqa: E402  (statistic, swaps, calibration, weights)
from clocksync import paired as P  # noqa: E402
from clocksync import stats as S  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATASETS  # noqa: E402

OUT = HERE.parents[1] / "output" / "a451"
A54 = Path("/home/maxine/Documents/paychere/scCircadianCancer/outputs/paper/figure_7_psoriasis")
A54_OFFSET = -0.9323888981601836  # a54_heldout_pooled.csv, offset_h (not blind)
DIS = "psoriasis"
N_SWAP, N_CAL, N_SETS, N_BOOT = 10000, 2000, 200, 2000
MDE_MAX = 0.75


def builder():
    f = DATASETS / "skin_paired_heldout" / "build.py"
    spec = importlib.util.spec_from_file_location("build_skin_heldout", f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def gated():
    """The six series passing the A54 gate and their stored A54 weights 1 / se^2 (14 genes)."""
    t = pd.read_csv(A54 / "a54_heldout_per_series.csv")
    t = t[t.gated.astype(bool)]
    return sorted(t.series), (1 / t.set_index("series").se ** 2).to_dict()


def pairs_all(b):
    """Series -> (case, ref, counts), every gene column, clock genes in panel symbols (as `a347.pairs_all`)."""
    keys, _ = gated()
    out = {}
    for k in keys:
        d = M.T.read_all_genes(b.SRC / f"{k}.parquet", M.T.META)
        d = d[d.disease == DIS]
        gc = M.T.clock_columns(list(d.columns))
        d = d.rename(columns=dict(zip(gc, M.T.GENES)))
        d = d.rename(columns={"patient": "unit", "status": "condition"}).assign(unit=lambda z: z["unit"].astype(str))
        case, ref = M.align(d)
        out[k] = (case.dropna(axis=1, how="all"), ref.dropna(axis=1, how="all"), bool((d.value_type == "counts").all()))
    return out


def swaps(sizes, n):
    rng = np.random.default_rng([451, 99])
    return {k: rng.random((n, m)) < 0.5 for k, m in sizes.items()}


def weights_of(data, wf, readout, n_boot):
    w = {}
    for i, (k, (case, ref, c)) in enumerate(data.items()):
        brng = np.random.default_rng([451, 9, i, int(readout == "core")])
        w[k] = 1 / P.boot_se(*P.cohort_states(case, ref, c, wf), n_boot=n_boot, rng=brng) ** 2
    return w


# ---- power -----------------------------------------------------------------------------------------------------------
def power():
    t0 = time.time()
    data = pairs_all(builder())
    _, w = gated()
    sizes = {k: len(v[0]) for k, v in data.items()}
    F = swaps(sizes, N_SWAP)
    Fid = {k: np.zeros((1, m), bool) for k, m in sizes.items()}
    rows = []
    for name, wf in M.READOUTS.items():
        pr = {k: M.complex_pairs(*data[k], wf) for k in data}
        null = M.offsets(pr, w, F)
        rows.append(dict(readout=name, n_series=len(sizes), n_pairs=sum(sizes.values()), n_swaps=N_SWAP,
                         null_mean_h=float(M.wrap(null).mean()), sd_h=M.sd0(null), mde_h=2.49 * M.sd0(null)))
        if name == "14":  # data check against the stored A54 value (seen); no core-loop offset is computed
            o = float(M.offsets(pr, w, Fid)[0])
            rows[-1].update(a54_offset_stored=A54_OFFSET, a54_offset_reproduced=o, a54_abs_diff=abs(o - A54_OFFSET))
    T_ = pd.DataFrame(rows)
    T_["decidable"] = (T_.readout == "core") & (T_.mde_h <= MDE_MAX)
    OUT.mkdir(parents=True, exist_ok=True)
    T_.to_csv(OUT / "power.csv", index=False)
    print("pairs per series", sizes)
    print(T_.round(4).to_string(index=False), f"\nruntime {time.time() - t0:.0f} s")


# ---- score -----------------------------------------------------------------------------------------------------------
def score(smoke=False):
    t0 = time.time()
    n_swap, n_cal, n_sets, n_boot, n_bw = (500, 200, 20, 100, 50) if smoke else (N_SWAP, N_CAL, N_SETS, N_BOOT, 1000)
    out = OUT / ("smoke" if smoke else "score")
    out.mkdir(parents=True, exist_ok=True)
    if not smoke:
        pw = pd.read_csv(OUT / "power.csv")
        if not bool(pw[pw.readout == "core"].decidable.iloc[0]):
            sys.exit("core-loop MDE above 0.75 h: not decidable (registered); not scored")
    b = builder()
    means = b.gene_means()
    data = pairs_all(b)
    if smoke:
        data = M.smoke_swap(data, seed=451)
    sizes = {k: len(v[0]) for k, v in data.items()}
    Ffull = swaps(sizes, n_swap)
    Fcal = {k: np.vstack([np.zeros((1, sizes[k]), bool), Ffull[k][:n_cal]]) for k in data}
    Fid = {k: np.zeros((1, sizes[k]), bool) for k in data}
    fam_rows, ser_rows, res = [], [], {}
    for ro, wf in M.READOUTS.items():
        w = weights_of(data, wf, ro, n_bw)
        pr = {k: M.complex_pairs(*data[k], wf) for k in data}
        o_obs = M.offsets(pr, w, Fid)[0]
        null = M.offsets(pr, w, Ffull)
        p_delay = S.perm_p(null, o_obs, "less", tie=0.0)
        clock = M.offsets(pr, w, Fcal)
        sc = M.wsd(clock[1:])
        res[ro] = (pr, w, o_obs)
        for k in data:
            ser_rows.append(dict(readout=ro, series=k, n_pairs=sizes[k], weight=w[k],
                                 offset_h=float(np.angle(M.ccorr_one(pr[k])) * P.HOURS)))
        for f, fam in enumerate(M.FAMILIES):
            crng = np.random.default_rng([451, f])
            per = {k: P.pseudo_waveforms(means[f"{k}|{DIS}"], n_sets, crng, M.WF14, fam) for k in data}
            Mx = np.empty((n_sets, n_cal + 1))
            for j in range(n_sets):
                wfj = {k: (M.C.restrict(per[k][j], base=M.WF14) if ro == "core" else per[k][j]) for k in data}
                Mx[j] = M.offsets({k: M.complex_pairs(*data[k], wfj[k]) for k in data}, w, Fcal)
            sj = np.array([M.wsd(m[1:]) for m in Mx])
            m_, tau2 = Mx.mean(0), np.maximum(0.0, Mx.var(0, ddof=1) - np.mean(sj ** 2))
            qd = norm.cdf((clock - m_) / np.sqrt(tau2 + sc ** 2))
            fam_rows.append(dict(readout=ro, family=fam, clock_offset_h=o_obs, p_delay=p_delay, n_swaps=n_swap,
                                 clock_placebo_sd_h=sc, sets_mean_h=float(Mx[:, 0].mean()), tau2_obs=float(tau2[0]),
                                 q=float(qd[0]), v451_pass_rate=float(np.mean(qd[1:] < 0.05)),
                                 v451_calibrated=bool(np.mean(qd[1:] < 0.05) <= 0.0646)))
        print(ro, "done", f"{time.time() - t0:.0f} s", flush=True)
    # D451: 14-minus-core offset on shared patient bootstraps within series
    rng = np.random.default_rng([451, 3])
    (p14, w14, o14), (pc, wc, oc) = res["14"], res["core"]
    d = np.empty(n_boot)
    for r in range(n_boot):
        z14 = zc = 0
        for k in data:
            i = rng.integers(0, sizes[k], sizes[k])
            z14 += w14[k] * M.ccorr_draws(*(x[i] for x in p14[k]), np.zeros((1, sizes[k]), bool))[0]
            zc += wc[k] * M.ccorr_draws(*(x[i] for x in pc[k]), np.zeros((1, sizes[k]), bool))[0]
        d[r] = M.wrap((np.angle(z14) - np.angle(zc)) * P.HOURS)
    D = float(M.wrap(o14 - oc))
    Db = D + M.wrap(d - D)
    lo, hi = np.quantile(Db, [0.05, 0.95])
    paired = pd.DataFrame([dict(offset_14_h=o14, offset_core_h=oc, diff_14_minus_core_h=D, lo90=lo, hi90=hi,
                                n_boot=n_boot, excludes_0=bool(hi < 0 or lo > 0))])
    fam = pd.DataFrame(fam_rows)
    g = fam[fam.readout == "core"].set_index("family")
    hyp = pd.DataFrame([dict(H451_1=bool(g.p_delay.iloc[0] < 0.05 and g.loc["matched", "q"] < 0.05
                                         and g.loc["matched", "v451_calibrated"]),
                             matched_calibrated=bool(g.loc["matched", "v451_calibrated"]),
                             core_offset_h=oc, p_delay=float(g.p_delay.iloc[0]), q_matched=float(g.loc["matched", "q"]))])
    fam.to_csv(out / "families.csv", index=False)
    pd.DataFrame(ser_rows).to_csv(out / "per_series.csv", index=False)
    paired.to_csv(out / "paired.csv", index=False)
    hyp.to_csv(out / "hypotheses.csv", index=False)
    if smoke:
        print("smoke ok:", fam.shape, len(ser_rows), paired.shape, f"({time.time() - t0:.0f} s)")
        return
    print(fam.round(4).to_string(index=False), "\n", paired.round(3).to_string(index=False), "\n",
          hyp.to_string(index=False), f"\nruntime {time.time() - t0:.0f} s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--go", action="store_true", help="real-label scoring, after the power note")
    a = ap.parse_args()
    if a.stage == "score" and not (a.smoke or a.go):
        sys.exit("score on the real labels needs --go; use --smoke to test the code path")
    limit_threads(4)
    power() if a.stage == "power" else score(a.smoke)


if __name__ == "__main__":
    main()
