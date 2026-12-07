"""A464 H464.7: `gene_set_rule.py` (compass_2026-12-03) rerun with gene-level noise TAU = 0.35 for clock and non-clock
genes alike (GTEx median, A463b), after the A464 stage-B defaults; otherwise unchanged. Original docstring:

SOFTWARE CALIBRATION of `compass` stage 4 (2026-12-04, user: "try to see which one of the tests has not too many
false positives but not too many false negatives; tend to go for not too many false negatives"). Simulated cohorts
only (known truth); no paper data, no hypothesis about biology.

Question: how should a stage-4 call be checked against the companion gene sets (expression-matched, responsive)?
Each cohort (120 donors, hospital hours, `clocksync.simulate`; three stromal anchors, a T cell and the target
"epithelial", whose case arm is changed) also holds 1,500 non-clock genes without a rhythm. Scenarios on the target's
case arm:
    null        nothing differs
    quiet06     clock amplitude x 0.6 (true change)
    quiet08     clock amplitude x 0.8 (true change, smaller)
    broad       a donor-level programme loading on every gene (loadings N(0, 1), donor SD 0.35): not a clock change
    shift2      clock phase 2 h later (true change)
    pulse       a glucocorticoid-like pulse on the responsive genes and PER1, PER2, NR1D1 (donor SD 0.5)
Per cohort: the clock contrast (`Dataset.contrast`, arm host prior, 200 permutations) and the same contrast on 20
matched and 20 responsive sets (30 permutations each, for the null SD that standardises an estimate).
Rules (scored in `--stage score`): R0 no gene-set check; R1 |estimate| > 95th percentile of each family (estimates
not estimable on a set count as 0); R2 |z| > 95th percentile of each family's |z| (z = estimate / permutation SD);
R3 z outside the 2.5-97.5 % range of each family's signed z.

    RUN_CAP_GB=30 paper/common/run.sh gene_set_rule.py --stage sim --reps 30 --jobs 12
    python gene_set_rule.py --stage score
Outputs: ../output/gene_set_rule/{draws.csv.gz, rates.csv}

A464 additions: outputs under ../output/h464_7/gene_set_rule/; the score stage also writes wording.csv (H464.5, report
only): per scenario and compartment, the rate of d* calls (rule R2, as compass) and the share of each component word
("lower amplitude" when the log z2 ratio has raw p < 0.05 and psi not, "more own noise" for the converse, "both",
"neither (spread)"; "detached" when psi is itself called up), and the rate of "steady" (no axis Holm-significant and
every 90 % interval, estimate +- 1.645 null SD, within compass MARGINS; compass uses the bootstrap SE when it has one).
"""

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(ROOT / "paper"), str(ROOT / "clocksync" / "tests")]
import clocksync as cs  # noqa: E402
from clocksync import stats as S  # noqa: E402
from clocksync._core.controls import RESPONSIVE_GENES  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402
import importlib  # noqa: E402
C = importlib.import_module("clocksync.compass")
from clocksync.pairwise import companions  # noqa: E402
from test_compass import _cohort, _genome  # noqa: E402,F401
sys.path.insert(0, str(HERE.parents[1] / "compass_2026-12-03" / "audit"))
from common import genome  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
import functools  # noqa: E402
import os  # noqa: E402
AMP = float(os.environ.get("A466_AMP", "1"))  # A466: every compartment's clock amplitude (1 in A464)
if AMP != 1:
    simulate = functools.partial(simulate, amplitude=AMP)


def _cohort_tau(n=50, seed=0, window=(8, 18), coupled=True, quiet=1.0):
    """`test_compass._cohort` with clock-gene noise TAU."""
    comps = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9 * np.exp(0.3j), 0.05),
             "pericyte": Compartment(0.8, 0.08), "T cell": Compartment(0.6, 0.15, coupled=coupled),
             "epithelial": Compartment(np.exp(0.2j), 0.1, mesor_sd=0),
             "epithelial_q": Compartment(quiet * np.exp(0.2j), 0.1, mesor_sd=0)}
    t, times = simulate(WF, comps, n=n, window_h=window, seed=seed, depth=2e6, tau=TAU)
    case = sorted(set(t.resection))[n // 2:]
    t = t[~(((t.compartment == "epithelial") & t.resection.isin(case)) |
            ((t.compartment == "epithelial_q") & ~t.resection.isin(case)))].copy()
    t["compartment"] = t.compartment.replace({"epithelial_q": "epithelial"})
    ids = sorted(set(t.resection))
    donors = pd.DataFrame({"status": ["case" if d in case else "control" for d in ids]}, index=ids)
    return t.rename(columns={"resection": "donor"}), donors, pd.Series(times, index=ids)

OUT = HERE.parent / "output" / "h464_7" / "gene_set_rule"
TAU = 0.35
WF = cs.gtex()
ANCHORS = ["fibroblast", "endothelial cell", "pericyte"]
TARGETS = ["epithelial", "T cell"]
SCENARIOS = ("null", "quiet06", "quiet08", "shift2", "broad", "pulse")
COLS = dict(coupling=("d_star", "p_star"), volume=("log_z2_ratio", "p_log_z2"), noise=("log_psi_ratio", "p_log_psi"),
            offset=("offset_diff_h", "p_offset"))
N_SETS, SET_PERM, CLOCK_PERM = 20, 30, 200


def cohort(scenario: str, seed: int):
    quiet = {"quiet06": 0.6, "quiet08": 0.8, "shift2": np.exp(-2j * np.pi * 2 / 24)}.get(scenario, 1.0)
    t, donors, _ = _cohort_tau(n=120, seed=seed, quiet=quiet)
    t = genome(t, seed=seed + 10_000, tau=TAU)
    rng = np.random.default_rng([seed, 7])
    genes = [c for c in t.columns if c not in ("donor", "compartment", "depth", "n_cells", "stratum")
             and pd.api.types.is_numeric_dtype(t[c])]
    rows = np.flatnonzero((t.compartment == "epithelial").to_numpy() & (donors.status.reindex(t.donor) == "case").to_numpy())
    load = np.zeros(len(genes))
    sd = 0.0
    if scenario == "broad":
        load, sd = rng.normal(0, 1, len(genes)), 0.35
    elif scenario == "pulse":
        load = np.isin(genes, list(RESPONSIVE_GENES) + ["PER1", "PER2", "NR1D1"]).astype(float)
        sd = 0.5
    X = t[genes].to_numpy(float)
    u = rng.normal(0, sd, len(rows)) if sd else np.zeros(len(rows))
    X[rows] = rng.poisson(X[rows] * np.exp(u[:, None] * load[None, :]))  # every scenario: same resampling of these rows
    t[genes] = X
    return t, donors


def read(t, donors, wf, n_perm, seed):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            c = Dataset(t, anchors=ANCHORS, donors=donors, waveform=wf).contrast(
                "status", levels=("control", "case"), targets=TARGETS, n_perm=n_perm, n_boot=0, seed=seed,
                host_prior="arm")
        except (ValueError, np.linalg.LinAlgError, KeyError):
            return []
    out = []
    for k in TARGETS:
        for a, (col, pcol) in COLS.items():
            est = float(c.table.loc[k, col]) if col in c.table else np.nan
            nd = c.null[col][k].to_numpy(float) if c.null and col in c.null else np.array([])
            if a == "offset":
                nd = S.wrap(nd)
            sd = float(np.nanstd(nd, ddof=1)) if np.isfinite(nd).sum() > 2 else np.nan
            out.append(dict(compartment=k, axis=a, est=est, sd=sd, p=float(c.table.loc[k, pcol]) if pcol in c.table
                            else np.nan))
    return out


def replicate(scenario: str, seed: int) -> pd.DataFrame:
    t0 = time.time()
    t, donors = cohort(scenario, seed)
    rows = [dict(source="clock", **r) for r in read(t, donors, WF, CLOCK_PERM, seed)]
    for j, kind in enumerate(("matched", "responsive")):
        for i, w in enumerate(companions(t, N_SETS, kind, np.random.default_rng([seed, 31, j]), WF)):
            rows += [dict(source=f"{kind}_{i}", **r) for r in read(t, donors, w, SET_PERM, seed)]
    print(f"{scenario} seed {seed}: {time.time() - t0:.0f} s", flush=True)
    return pd.DataFrame(rows).assign(scenario=scenario, seed=seed)


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.maximum.accumulate(np.minimum(1, p[o] * (len(p) - np.arange(len(p)))))
    out = np.empty_like(adj)
    out[o] = adj
    return out


def score(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (scn, seed, k), g in d.groupby(["scenario", "seed", "compartment"]):
        clk = g[g.source == "clock"].set_index("axis")
        if clk.empty:
            continue
        ph = dict(zip(clk.index, holm(clk.p.to_numpy())))
        for a in COLS:
            est, sd = clk.loc[a, "est"], clk.loc[a, "sd"]
            sig = ph[a] < 0.05 and np.isfinite(est)
            mag = abs(S.wrap(est)) if a == "offset" else abs(est)
            z = est / sd if sd > 0 else np.nan
            rule = dict(R0=sig, R1=sig, R2=sig, R3=sig)
            for kind in ("matched", "responsive"):
                s = g[g.source.str.startswith(kind) & (g.axis == a)]
                e = s.est.to_numpy(float)
                e = np.where(np.isfinite(e), np.abs(S.wrap(e)) if a == "offset" else np.abs(e), 0.0)
                zs = (s.est / s.sd).to_numpy(float)
                zs = np.where(np.isfinite(zs), zs, 0.0)
                rule["R1"] &= mag > np.quantile(e, 0.95)
                rule["R2"] &= abs(z) > np.quantile(np.abs(zs), 0.95)
                lo, hi = np.quantile(zs, [0.025, 0.975])
                rule["R3"] &= (z < lo) or (z > hi)
            rows.append(dict(scenario=scn, seed=seed, compartment=k, axis=a, **{r: bool(v) for r, v in rule.items()}))
    s = pd.DataFrame(rows)
    return s.groupby(["scenario", "compartment", "axis"])[["R0", "R1", "R2", "R3"]].mean().round(3)


def wording(d: pd.DataFrame) -> pd.DataFrame:
    """H464.5 words of the d* calls and the steady rate on the clock readings (rule R2 for calls)."""
    m = C.MARGINS
    marg = dict(coupling=(-m["coupling"], m["coupling"]), volume=tuple(2 * np.log(m["volume"])),
                offset=(-m["offset_h"], m["offset_h"]), noise=(-np.log(m["noise"]), np.log(m["noise"])))
    rows = []
    for (scn, seed, k), g in d.groupby(["scenario", "seed", "compartment"]):
        clk = g[g.source == "clock"].set_index("axis")
        if clk.empty or not set(COLS) <= set(clk.index):
            continue
        ph = dict(zip(clk.index, holm(clk.p.to_numpy())))
        call = {}
        for a in COLS:
            est, sd = clk.loc[a, "est"], clk.loc[a, "sd"]
            z = est / sd if sd > 0 else np.nan
            ok = ph[a] < 0.05 and np.isfinite(z)
            for kind in ("matched", "responsive"):
                s_ = g[g.source.str.startswith(kind) & (g.axis == a)]
                zs = np.where(np.isfinite((s_.est / s_.sd).to_numpy(float)), (s_.est / s_.sd).to_numpy(float), 0.0)
                ok &= abs(z) > np.quantile(np.abs(zs), 0.95)
            call[a] = ok
        word = None
        if call["coupling"]:
            amp, noise = clk.loc["volume", "p"] < 0.05, clk.loc["noise", "p"] < 0.05
            if clk.loc["coupling", "est"] < 0 and call["noise"] and clk.loc["noise", "est"] > 0:
                word = "detached"
            else:
                word = {(True, False): "lower/higher amplitude", (False, True): "more/less own noise",
                        (True, True): "both"}.get((bool(amp), bool(noise)), "neither (spread)")
        est = {a: (S.wrap(clk.loc[a, "est"]) if a == "offset" else clk.loc[a, "est"]) for a in COLS}
        eq = all(marg[a][0] < est[a] - 1.645 * clk.loc[a, "sd"] and est[a] + 1.645 * clk.loc[a, "sd"] < marg[a][1]
                 for a in COLS)
        steady = not any(ph[a] < 0.05 for a in COLS) and eq
        rows.append(dict(scenario=scn, seed=seed, compartment=k, d_star_called=word is not None, word=word,
                         steady=steady))
    w = pd.DataFrame(rows)
    out = w.groupby(["scenario", "compartment"]).agg(n=("seed", "size"), d_star_called=("d_star_called", "mean"),
                                                     steady=("steady", "mean"))
    words = w.dropna(subset=["word"]).groupby(["scenario", "compartment"]).word.value_counts().unstack(fill_value=0)
    return out.join(words).fillna(0).round(3)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["sim", "score"], required=True)
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--scenarios", nargs="*", default=list(SCENARIOS), help="sim: scenarios added to draws.csv.gz")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.stage == "sim":
        from joblib import Parallel, delayed
        from clocksync.config import limit_threads
        limit_threads(1)
        jobs = [(s, r) for r in range(a.reps) for s in a.scenarios]
        parts = Parallel(n_jobs=a.jobs, verbose=5)(delayed(replicate)(s, r) for s, r in jobs)
        new = pd.concat(parts, ignore_index=True)
        if (OUT / "draws.csv.gz").exists() and set(a.scenarios) != set(SCENARIOS):
            old = pd.read_csv(OUT / "draws.csv.gz", keep_default_na=False, na_values=[""])
            new = pd.concat([old[~old.scenario.isin(a.scenarios)], new], ignore_index=True)
        new.to_csv(OUT / "draws.csv.gz", index=False)
    d = pd.read_csv(OUT / "draws.csv.gz", keep_default_na=False, na_values=[""])
    r = score(d)
    r.to_csv(OUT / "rates.csv")
    print(r.to_string())
    w = wording(d)
    w.to_csv(OUT / "wording.csv")
    print(w.to_string())


if __name__ == "__main__":
    main()
