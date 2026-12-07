"""A464 H464.6: balanced exposure trends. Does permuting the exposure within strata of a covariate that can change
rhythm strength (compass `_covariate_blocks`) remove the false trend calls of a covariate correlated with the exposure,
without losing power?

Design (from audit `check_exposure_mde.py`): four exposure levels (dose 0-3) x 30 donors, three stromal anchors and an
epithelial compartment plus two organs, around the clock, depth 2e6, mesor_sd 0, gene noise `--tau` (0.35), clock
statistic only. A categorical donor covariate `cov` (low / mid / high). Each cohort is built from 12 groups (dose level x
cov level), simulated separately as an arm with the same compartment means.
    confounded_null  `cov` correlated with dose (Spearman about 0.5, cell counts below); every compartment's amplitude
                     x 0.7 in cov == high; no exposure effect. Read unstratified and stratified (blocks = cov).
    power            same confounded `cov` but no covariate effect; the exposure lowers the amplitude of the three
                     non-anchor compartments linearly from x 1.0 (dose 0) to x 0.7 (dose 3); the anchors stay (they
                     define the host). Read stratified and unstratified.
    power_unconfounded  the same power cohorts (same seeds, same exposure effect) with `cov` unrelated to dose (10 / 10 /
                     10 per dose level), no covariate effect, read stratified.
Trends: `Dataset.covariate("dose", n_null, seed, blocks)` (dose centred at its median). Per compartment and estimand
(locked_amp, drift_h, gamma, coupling_slope) the permutation p `<e>_p` (with compass `_exposure`'s floor: a p at the
permutation floor is replaced by the normal approximation of z); BH over compartments x estimands per cohort; a call is
BH p < 0.05. Compartments: the anchors are hosts of one another; all six are read as compass does.

Design b (H464.6b, registered after H464.6 read as uninformative: its covariate lowered every compartment, the
anchors included, which relative amplitudes do not see, and its planted effect had no power): the covariate and the
exposure act on the three non-anchor compartments only; cov == high x 0.5; exposure x 1.0 / 0.8 / 0.6 / 0.4.

    python h464_6_exposure.py --reps 20 --null 200 --jobs 4
    python h464_6_exposure.py --design b --reps 30 --null 200 --jobs 6   ->  output/h464_6b/
    python h464_6_exposure.py --smoke       (one cohort per scenario, 30 permutations)
Outputs: output/h464_6/{draws.csv, rates.csv, summary.txt}
"""

import argparse
import importlib
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import norm, spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper" / "exploratory" / "compass_2026-12-03" / "audit"))
from common import ANCHORS, WF  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402
from clocksync._core import trend as T  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402

C = importlib.import_module("clocksync.compass")
OUT = HERE.parent / "output" / "h464_6"
EST = T.ESTIMANDS
COVS = ("low", "mid", "high")
# donors per (dose level, cov level): rows dose 0..3 (30 each); cov correlated with dose (Spearman about 0.5)
CONF = np.array([[19, 9, 2], [13, 11, 6], [6, 11, 13], [2, 9, 19]])
FLAT = np.full((4, 3), 10)
NONANCHOR = ("epithelial", "organA", "organB")
EXPO_AMP = (1.0, 0.9, 0.8, 0.7)  # x amplitude of the non-anchors by dose level (power)


def spearman(counts):
    dose = np.repeat(np.arange(4), counts.sum(1))
    cov = np.concatenate([np.repeat(np.arange(3), r) for r in counts])
    return float(spearmanr(dose, cov)[0])


def f_anchor(f_cov):
    """Covariate factor on the anchors: all compartments in design a, none in design b."""
    return 1.0 if DESIGN == "b" else f_cov


def cohort(seed, counts, cov_amp, expo_amp, tau):
    """Groups (dose j, cov l) simulated as arms; returns (table, donors with dose and cov)."""
    parts = []
    for j in range(4):
        for l in range(3):
            n = int(counts[j, l])
            if n == 0:
                continue
            f_cov = cov_amp if COVS[l] == "high" else 1.0
            comp = lambda amp, anchor=False: amp * (f_anchor(f_cov) if anchor else f_cov * expo_amp[j])
            comps = {"fibroblast": Compartment(comp(1.0, True), 0.05, mesor_sd=0),
                     "endothelial cell": Compartment(comp(0.9, True) * np.exp(0.3j), 0.05, mesor_sd=0),
                     "pericyte": Compartment(comp(0.8, True), 0.08, mesor_sd=0),
                     "epithelial": Compartment(comp(1.0), 0.08, mesor_sd=0),
                     "organA": Compartment(comp(0.7) * np.exp(-0.4j), 0.1, mesor_sd=0),
                     "organB": Compartment(comp(0.5) * np.exp(0.5j), 0.15, mesor_sd=0)}
            t, _ = simulate(WF, comps, n=n, window_h=(0, 24), seed=1000 * seed + 12 * j + l + 40, depth=2e6, tau=tau)
            parts.append(t.assign(resection=f"e{j}c{l}_" + t.resection))
    t = pd.concat(parts, ignore_index=True)
    ids = sorted(set(t.resection))
    donors = pd.DataFrame({"dose": [float(d[1]) for d in ids], "cov": [COVS[int(d[3])] for d in ids]}, index=ids)
    return t.rename(columns={"resection": "donor"}), donors


def read(ds, donors, null, seed, stratified):
    blocks = donors["cov"] if stratified else None
    tab = ds.covariate("dose", n_null=null, seed=seed, blocks=blocks)
    if "error" in tab:
        tab = tab[tab["error"].isna()].drop(columns="error")
    rows = []
    for k in tab.index:
        for e in EST:
            p, z = float(tab.loc[k, f"{e}_p"]), float(tab.loc[k, f"{e}_z"])
            if np.isfinite(p) and p <= 1.0 / (null + 1) + 1e-12 and np.isfinite(z):
                p = min(p, float(2 * norm.sf(abs(z))))
            rows.append(dict(compartment=k, estimand=e, p=p if np.isfinite(p) else 1.0, estimate=float(tab.loc[k, e])))
    r = pd.DataFrame(rows)
    r["p_bh"] = C.G.bh(r.p.to_numpy(float))
    r["called"] = r.p_bh < C.ALPHA
    return r


SCENARIOS = {  # name: (counts, cov amplitude, exposure amplitudes, [readings: stratified?])
    "confounded_null": (CONF, 0.7, (1.0,) * 4, (False, True)),
    "power": (CONF, 1.0, EXPO_AMP, (False, True)),
    "power_unconfounded": (FLAT, 1.0, EXPO_AMP, (True,)),
}
EXPO_AMP_B = (1.0, 0.8, 0.6, 0.4)
SCENARIOS_B = {
    "confounded_null": (CONF, 0.5, (1.0,) * 4, (False, True)),
    "power": (CONF, 1.0, EXPO_AMP_B, (False, True)),
    "power_unconfounded": (FLAT, 1.0, EXPO_AMP_B, (True,)),
}
DESIGN = "a"


def one(scen, seed, null, tau, design="a"):
    global DESIGN
    limit_threads(1)
    DESIGN = design  # workers re-import the module
    t0 = time.time()
    counts, cov_amp, expo, reads = (SCENARIOS_B if design == "b" else SCENARIOS)[scen]
    out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, donors = cohort(seed, counts, cov_amp, expo, tau)
        ds = Dataset(t, anchors=list(ANCHORS), donors=donors, waveform=WF)
        for strat in reads:
            r = read(ds, donors, null, seed, strat)
            out.append(r.assign(scenario=scen, seed=seed, reading="stratified" if strat else "unstratified"))
    d = pd.concat(out, ignore_index=True)
    d["seconds"] = time.time() - t0
    return d


def rates_table(d):
    key = ["scenario", "reading", "compartment", "estimand"]
    r = d.groupby(key).agg(n=("seed", "nunique"), call_rate=("called", "mean"),
                           median_estimate=("estimate", "median"), median_p=("p", "median")).reset_index()
    any_ = d.groupby(["scenario", "reading", "seed"]).called.any().groupby(["scenario", "reading"]).mean()
    r2 = pd.DataFrame({"scenario": any_.index.get_level_values(0), "reading": any_.index.get_level_values(1),
                       "compartment": "(any)", "estimand": "(any)", "call_rate": any_.to_numpy()})
    return pd.concat([r, r2], ignore_index=True)


def summary(r, spear):
    out = [f"H464.6 balanced exposure trends (Spearman cov-dose in the confounded design: {spear:.2f}; flat design "
           f"{spearman(FLAT):.2f})", ""]
    g = r[r.compartment != "(any)"]
    cn = g[g.scenario == "confounded_null"]
    out.append("False trend calls (confounded_null), rate per compartment-estimand reading; limit 0.05:")
    res = {}
    for rd in ("stratified", "unstratified"):
        x = cn[cn.reading == rd]
        if x.empty:
            continue
        res[rd] = x.call_rate.max()
        worst = x.loc[x.call_rate.idxmax()]
        out.append(f"  {rd}: max {x.call_rate.max():.3f} ({worst.compartment}, {worst.estimand}), mean "
                   f"{x.call_rate.mean():.3f}; any call in a cohort: "
                   f"{r[(r.scenario == 'confounded_null') & (r.reading == rd) & (r.compartment == '(any)')].call_rate.iloc[0]:.3f}")
    ok1 = res.get("stratified", np.nan) <= 0.05 + 1e-9
    out.append(f"  rule (strata, every reading <= 0.05): {'PASS' if ok1 else 'FAIL'}")
    out.append("")
    out.append("Power on locked_amp, planted exposure effect (non-anchor compartments; limit: within 0.10 of unconfounded):")
    pw = g[(g.estimand == "locked_amp") & g.scenario.str.startswith("power")]
    pv = pw.pivot_table(index="compartment", columns=["scenario", "reading"], values="call_rate")
    out.append(pv.loc[[k for k in NONANCHOR if k in pv.index]].round(3).to_string())
    try:
        s = pw[pw.compartment.isin(NONANCHOR)]
        a = s[(s.scenario == "power") & (s.reading == "stratified")].call_rate.mean()
        b = s[(s.scenario == "power_unconfounded")].call_rate.mean()
        u = s[(s.scenario == "power") & (s.reading == "unstratified")].call_rate.mean()
        ok2 = abs(a - b) <= 0.10 + 1e-9 and a >= b - 0.10
        out.append(f"  mean over the three: stratified {a:.3f}, unconfounded {b:.3f}, unstratified {u:.3f}; "
                   f"|diff| {abs(a - b):.3f}: {'PASS' if ok2 else 'FAIL'}")
        out.append(f"\nH464.6: {'PASS' if ok1 and ok2 else 'FAIL'}")
    except Exception as e:  # noqa: BLE001
        out.append(f"  (power not evaluable: {e})")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--null", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--tau", type=float, default=0.35)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--design", choices=("a", "b"), default="a")
    a = ap.parse_args()
    global DESIGN
    DESIGN = a.design
    out = OUT if a.design == "a" else OUT.with_name("h464_6b")
    if a.smoke:
        a.reps, a.null, out = 1, 30, out.with_name(out.name + "_smoke")
    out.mkdir(parents=True, exist_ok=True)
    spear = spearman(CONF)
    print(f"Spearman(cov, dose) confounded design {spear:.2f}", flush=True)
    jobs = [(s, r) for s in SCENARIOS for r in range(a.reps)]
    parts, t0 = [], time.time()
    gen = Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(one)(s, r, a.null, a.tau, a.design)
                                                                    for s, r in jobs)
    for i, d in enumerate(gen, 1):
        parts.append(d)
        print(f"[{time.time() - t0:6.0f}s] {i}/{len(jobs)} {d.scenario.iloc[0]} seed {d.seed.iloc[0]} "
              f"{d.seconds.iloc[0]:.0f}s", flush=True)
        if i % 20 == 0:
            pd.concat(parts).to_csv(out / "draws.csv", index=False)
    d = pd.concat(parts, ignore_index=True).sort_values(["scenario", "seed", "reading", "compartment", "estimand"])
    d.to_csv(out / "draws.csv", index=False)
    r = rates_table(d)
    r.to_csv(out / "rates.csv", index=False)
    txt = summary(r, spear)
    (out / "summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
