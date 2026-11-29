"""A438 power stage (registered in `paper/docs/registered_experiments.md`, A438), before any adjusted fetal statistic.

Composition columns (inputs of the design, as the per-gene fetal variances of A340): class scores and the three
leading components of each readout (`a438_common.composition`), written for inspection; no fetal C, coherence, iota or
projection of the fetal clock genes is computed here.

(i) C: the adult feasibility of each C readout (`power_a328a` for del Valle, `feasibility_a243` for `liver:all`, both
reused whole) with three independent standard-normal columns appended to the design (the degrees of freedom the
adjustment costs): GTEx stand-ins thinned to the fetal cohort capture, clock at 1, 0.75 and 0.5 of the adult size,
`shuffled` = clock genes permuted across donors; pass = p < 0.05, 500 permutations within stage / cohort, 200
subsamples. Decidable if the pass rate at 0.75 is >= 0.8.
(ii) iota: the A340 reference draws (`power_a340.one`, GTEx fast deaths 08-18 h, daily / line / no-clock, scales 1,
0.75, 0.5, 1,000 draws, exact log-count noise) with the three primary composition columns of the fetal unit appended
to Z, and the noise matched to the per-gene residual variance of the fetal unit computed with that augmented Z.
Decidable if q95(daily) < q05(line) at 0.75.

    python power_a438.py [--n-sub 200] [--n-draws 1000] [--jobs 6] [--check]
Outputs (`../output/power/`): composition_<readout>.csv, composition_summary.csv, c_subsamples.csv, c_passrates.csv,
iota_subsamples.csv, iota_quantiles.csv, iota_decisions.csv (`_check` with --check). Controlled access: GTEx time of
death in memory only; outputs are aggregates.
"""
import argparse
import sys
import time
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / "A340_fetal_geometry" / "scripts"))
sys.path.insert(0, str(HERE.parents[2] / "A242_fetal_adrenal_replication" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import binomtest  # noqa: E402

import a438_common as K  # noqa: E402  (sets the import paths of the analysis repo)
import feasibility_a243 as FA  # noqa: E402
import power_a328a as PA  # noqa: E402
import power_a340 as PT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.simulate import scale_clock  # noqa: E402
from common import gtex  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402

OUT = HERE.parents[1] / "output" / "power"
SEED = 4380
P = PT.P  # power_a328b: designs, targets, thinning, covariates


# ---- composition ----------------------------------------------------------------------------------------------------

def compositions(sfx) -> dict:
    """Primary composition columns of every readout (written with their summary)."""
    comps, rows = {}, []
    for name, r in K.c_readouts().items():
        o = r["obs"]
        comps["c_" + name] = (K.composition(r["counts"].loc[o.index], o.depth.to_numpy(float), r["cov"](o), r["organ"]), o)
    for name, u in K.iota_units().items():
        o = u["obs"]
        comps["iota_" + name] = (K.composition(u["s"], o.depth_s.to_numpy(float), K.iota_covariates(o), u["organ"]), o)
    for name, (c, o) in comps.items():
        K.write_composition(OUT / f"composition_{name}{sfx}.csv", c, o.index)
        rows.append(K.summary_row(name, c, len(o)))
    summ = pd.DataFrame(rows)
    summ.to_csv(OUT / f"composition_summary{sfx}.csv", index=False)
    print(summ.drop(columns="markers_kept").round(3).to_string(index=False), flush=True)
    return {k: v[0] for k, v in comps.items()}


# ---- (i) C power ----------------------------------------------------------------------------------------------------

def _stand_in_noise(orig):
    def stand_in(x, depth, rng):
        t = orig(x, depth, rng)
        t[K.COMP[:3]] = rng.standard_normal((len(t), 3))
        return t
    return stand_in


def _liver_one(i):
    FA.S["obs"][K.COMP[:3]] = np.random.default_rng([SEED, 9, i]).standard_normal((len(FA.S["obs"]), 3))
    return FA.one(i)


def c_power(n_sub, jobs, t0) -> pd.DataFrame:
    PA.setup()
    PA.cov = K.cov_with(PA.cov, 3)
    PA.stand_in = _stand_in_noise(PA.stand_in)
    FA.setup()
    rows, cov, strata = FA.S["tests"]["liver:all"][0], FA.S["tests"]["liver:all"][1], FA.S["tests"]["liver:all"][2]
    FA.S["tests"] = {"liver:all": (rows, K.cov_with(cov, 3), strata)}
    res = []
    for fn, tag in ((PA.one, "dv"), (_liver_one, "liver")):
        with Pool(jobs, initializer=limit_threads, initargs=(1,)) as p:
            for k, r in enumerate(p.imap_unordered(fn, range(n_sub))):
                res.extend(r)
                if (k + 1) % 20 == 0 or k + 1 == n_sub:
                    print(f"C {tag} {k + 1}/{n_sub} {time.time() - t0:.0f}s", flush=True)
    res = pd.DataFrame(res).sort_values(["test", "setting", "sub"])
    rows = []
    for (test, setting), r in res.groupby(["test", "setting"], sort=False):
        k, m = int((r.p < .05).sum()), len(r)
        ci = binomtest(k, m).proportion_ci(0.95, method="exact")
        rows.append(dict(test=test, setting=setting, n_subsamples=m, pass_rate=k / m, ci_lo=ci.low, ci_hi=ci.high,
                         median_C=r.C.median(), C_q05=r.C.quantile(.05)))
    return res, pd.DataFrame(rows)


# ---- (ii) iota power ------------------------------------------------------------------------------------------------

def iota_power(comps, n_draws, jobs, t0) -> pd.DataFrame:
    PT.SEED = SEED
    units = K.iota_units()
    rng = np.random.default_rng([SEED, 0])
    pools = {}
    for key in ("adrenal", "liver"):
        pb, d = gtex.load([P.TISSUE[key]], hardy=gtex.FAST, genes="clock", depth="library_size")
        pb = pb[pb.donor.isin(set(d.index[in_window(d.tod.to_numpy())]))].reset_index(drop=True)
        clock = pb[["donor", "compartment", "depth", *P.GENES]].copy()
        pools[key] = dict(depth=clock.depth.to_numpy(float),
                          x={s: scale_clock(clock, P.WF, s, depth=clock.depth, rng=rng)[P.GENES].to_numpy(np.int64)
                             for s in PT.SCALES})
    orig = P.covariates
    P.covariates = lambda obs: np.column_stack([orig(obs), obs[K.COMP[:3]].to_numpy(float)])  # Z + composition
    names = list(units)
    obs = {u: K.with_columns(units[u]["obs"], comps["iota_" + u]["variants"]["primary"]).assign(
        compartment=u, tissue=units[u]["organ"]) for u in names}
    det = pd.DataFrame([dict(compartment=u, cohort=obs[u].cohort.iloc[0], kind="spliced",
                             **units[u]["s"][P.GENES].median().to_dict()) for u in names])
    PT.S.update(pools=pools, obs=obs, tissue={u: units[u]["organ"] for u in names},
                ts={u: P.targets(obs[u], det[det.compartment == u], "spliced") for u in names},
                fvar={u: PT.gene_var(units[u]["s"][P.GENES].to_numpy(np.int64), obs[u].depth_s.to_numpy(float),
                                     P.covariates(obs[u])) for u in names})
    print("adjusted fetal per-gene residual variance (median over genes):",
          {k: round(float(np.median(v)), 3) for k, v in PT.S["fvar"].items()}, flush=True)
    tasks, res = [(u, i) for i in range(n_draws) for u in names], []
    with Pool(jobs, initializer=limit_threads, initargs=(1,)) as p:
        for k, r in enumerate(p.imap_unordered(PT.one, tasks)):
            res.extend(r)
            if (k + 1) % 300 == 0 or k + 1 == len(tasks):
                print(f"iota {k + 1}/{len(tasks)} {time.time() - t0:.0f}s", flush=True)
    return pd.DataFrame(res)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-sub", type=int, default=200)
    ap.add_argument("--n-draws", type=int, default=1000)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    t0, sfx = time.time(), "_check" if a.check else ""
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 220)
    comps = compositions(sfx)
    cres, rates = c_power(4 if a.check else a.n_sub, min(a.jobs, 6), t0)
    cres.to_csv(OUT / f"c_subsamples{sfx}.csv", index=False)
    rates["decidable_at_0.75"] = np.where(rates.setting == "a0.75", rates.pass_rate >= 0.8, np.nan)
    rates.to_csv(OUT / f"c_passrates{sfx}.csv", index=False)
    print(rates.round(3).to_string(index=False), f"runtime {time.time() - t0:.0f}s", flush=True)
    res = iota_power(comps, 5 if a.check else a.n_draws, min(a.jobs, 6), t0)
    res.to_csv(OUT / f"iota_subsamples{sfx}.csv", index=False)
    q = (res.groupby(["unit", "waveform", "scale", "kind"]).iota.quantile([.05, .5, .95]).unstack()
         .rename(columns={.05: "q05", .5: "median", .95: "q95"}).reset_index())
    q.to_csv(OUT / f"iota_quantiles{sfx}.csv", index=False)
    dec = []
    for (u, w, s), r in q.groupby(["unit", "waveform", "scale"]):
        v = r.set_index("kind")
        dec.append(dict(unit=u, waveform=w, scale=s, daily_q95=v.loc["daily", "q95"], line_q05=v.loc["line", "q05"],
                        separated=bool(v.loc["daily", "q95"] < v.loc["line", "q05"])))
    dec = pd.DataFrame(dec)
    dec.to_csv(OUT / f"iota_decisions{sfx}.csv", index=False)
    print(q.round(3).to_string(index=False), dec.round(3).to_string(index=False),
          f"runtime {time.time() - t0:.0f}s", sep="\n", flush=True)


if __name__ == "__main__":
    main()
