"""A623 (registered in paper/docs/registered_experiments.md): the paper's reading of the psoriatic delay in a trial that played no part in finding it
(PSORT, E-MTAB-14509, biopsies before treatment): do both skins carry a clock, is the plaque late without NR1D1 as well, and could a clock of altered
shape, without a delay, read as late?

    python a623.py gate [--n 200 --jobs 6]     planted clocks of unaltered shape: ../output/{gate,gate_runs}.csv, setup.json
    python a623.py grid [--n 1000 --jobs 6]    planted clocks of altered shape, no delay: ../output/grid.csv
    python a623.py score [--dry]               the biopsies, after gate and grid: ../output/{pattern,delay,differences,left_out,shape}.csv, verdict.json
Positive = plaque later. Estimator of A347, the two sets of the trial weighted by their patients, as in A617. Aggregates only."""
import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "A571_shape_filter/scripts"))
import a571 as Z  # noqa: E402
from common.paths import DATA  # noqa: E402

M, OUT, SEED = Z.M, HERE.parents[1] / "output", 623
BUNDLE = DATA / "outputs_bundles/c617_emtab14509"
WAVES = {"14": Z.WF, "13": Z.WF.drop(["NR1D1"]), "core": Z.CORE}                       # 13: without NR1D1
SEEN = {"14": 1.3874977912829016, "core": 1.0872416351305887}                          # A617, delay.csv; the 13 genes are blind until `score`
NORMAL = (("tissue", 0., 0.), ("amplitude", .25, 0.))                                  # shapes within the range of normal organs
BASES, SKINS = ("reference", "skin"), ("plaque", "uninvolved skin")


# ---- the biopsies --------------------------------------------------------------------------------------------------------------------------------


def biopsies():
    """Set of the trial -> (plaque, uninvolved skin, counts), one row per patient, before treatment."""
    m = pd.read_csv(BUNDLE / "meta.csv", dtype={"sample": str, "person": str})
    x = pd.read_parquet(BUNDLE / "expr.parquet")
    x.index = x.index.astype(str)
    x = x.loc[:, ~x.columns.duplicated()]
    x = x.assign(depth=x.sum(axis=1))
    out = {}
    for name, v in m[m.timepoint == "baseline"].groupby("batch"):
        t = v.pivot(index="person", columns="tissue", values="sample")[["skin lesional", "skin uninvolved"]].dropna()
        out[name] = (*(x.loc[t[c]].reset_index(drop=True) for c in t), True)
    return out


# ---- readings ------------------------------------------------------------------------------------------------------------------------------------


def states(data, wave):
    return {k: M.E.diff_pairs(*v, wave, wave) for k, v in data.items()}


def share(p):
    n = sum(len(v[0]) for v in p.values())
    return {k: len(v[0]) / n for k, v in p.items()}


def later(p, picks=None):
    """Delay [h] of the plaque; picks: set -> draws x patients (resampled)."""
    w = share(p)
    z = sum(w[k] * (M.A.ccorr_one(v) if picks is None else np.array([M.A.ccorr_one(tuple(a[i] for a in v)) for i in picks[k]])) for k, v in p.items())
    return -np.angle(z) * Z.HRS


def exchanged(p, n, rng):
    """One-sided p of a late plaque: the two skins of patients exchanged."""
    F = {k: np.r_[np.zeros((1, len(v[0])), bool), rng.random((n, len(v[0]))) < .5] for k, v in p.items()}
    o = -M.A.offsets(p, share(p), F)
    return (1 + np.sum(o[1:] >= o[0])) / (n + 1)


def pattern(y, side, rng, n):
    """The paper's two conditions for one skin (LR' and one clock against separate arms), the two sets as strata; `clock`: both hold."""
    f = Z.filters(y, side, rng, n)
    return f | dict(clock=bool(f["p_LR"] < .05 and f["arms"] == "clock"))


# ---- planted clocks ------------------------------------------------------------------------------------------------------------------------------


def planted(P, tissues, cell, base, strength, delay, seed, test, exchanges=0):
    """One cohort: a clock planted in both skins of every patient. test: None, or a rule on the delays that says whether to test the pattern."""
    rng = np.random.default_rng([SEED, *seed])
    b = Z.base_shape(base)
    y = Z.plant(P, (b if cell is None else Z.altered(cell, b, tissues, rng), b), strength, delay, rng)
    p = {k: states(M.as_frames(y), w) for k, w in WAVES.items()}
    row = {k: later(v) for k, v in p.items()} | dict(link=abs(sum(share(p["14"])[k] * M.A.ccorr_one(v) for k, v in p["14"].items())))
    if exchanges:
        row["p13"] = exchanged(p["13"], exchanges, rng)
    if test is not None and test(row):
        for side, skin in enumerate(SKINS):
            f = pattern(y, side, rng, 199)
            row |= {f"{k}, {skin}": f[k] for k in ("p_LR", "arms", "p_rival", "p_clock", "clock")}
        row["passes"] = row[f"clock, {SKINS[0]}"] and row[f"clock, {SKINS[1]}"]
        row["passes_A571"] = all(row[f"p_LR, {s}"] < .05 and row[f"p_rival, {s}"] < .05 and row[f"p_clock, {s}"] >= .05 for s in SKINS)
    return row


def runs(P, jobs, n, *a, seed, **kw):
    return pd.DataFrame(Parallel(jobs, max_nbytes="1M")(delayed(planted)(P, *a, seed=[*seed, i], **kw) for i in range(n)))


def always(row):
    return True


def as_late(row):
    return row["14"] >= SEEN["14"] or row["core"] >= SEEN["core"]


def gate(n, jobs, out):
    data = biopsies()
    P, T = Z.prepare(data), Z.tissue_shapes()
    p = states(data, Z.WF)
    link = float(abs(sum(share(p)[k] * M.A.ccorr_one(v) for k, v in p.items())))       # strength of the pair, not its hour
    print({k: len(v[0]) for k, v in data.items()}, "link of the two skins", round(link, 2), "genes to plant on", P["other"][0][0].shape[1], flush=True)
    setup, S, R = dict(link=link, share={}), [], []
    for j, base in enumerate(BASES):
        links = {s: runs(P, jobs, 24, T, None, base, s, 1.5, None, seed=[0, j]).link.mean() for s in Z.SHARES}
        s = setup["share"][base] = min(links, key=lambda v: abs(links[v] - link))
        print(base, "link per share", {k: round(float(v), 2) for k, v in links.items()}, "used", s, flush=True)
        for m, delay in enumerate((0., 1., 1.5, 2.)):
            x = runs(P, jobs, n, T, None, base, s, delay, always if delay in (0., 1.5) else None, seed=[1, j, m], exchanges=999)
            R.append(x.assign(base=base, delay=delay))
            S.append(dict(base=base, delay=delay, n=n, **{k: x[k].median() for k in WAVES}, **{f"sd_{k}": x[k].std() for k in WAVES}, link=x.link.mean(), late_13=(x.p13 < .05).mean(),
                          **({"passes": x.passes.mean(), "passes_A571": x.passes_A571.mean()} if "passes" in x else {})))
            print({k: round(v, 3) if isinstance(v, float) else v for k, v in S[-1].items()}, flush=True)
    S = pd.DataFrame(S)
    q = S.set_index("delay")
    setup |= dict(unbiased=bool((q.loc[0., list(WAVES)].abs() <= .25).all().all()), pattern_found=bool((q.loc[[0., 1.5], "passes"] >= .8).all()), delay_found=bool((q.loc[1.5, "late_13"] >= .8).all()))
    pd.concat(R).to_csv(out / "gate_runs.csv", index=False)
    S.to_csv(out / "gate.csv", index=False)
    (out / "setup.json").write_text(json.dumps(setup, indent=1))
    print(setup)


def grid(n, jobs, out):
    P, T, setup, R = Z.prepare(biopsies()), Z.tissue_shapes(), json.loads((out / "setup.json").read_text()), []
    for j, base in enumerate(BASES):
        for m, cell in enumerate(Z.CELLS):
            x = runs(P, jobs, n, T, cell, base, setup["share"][base], 0., as_late, seed=[2, j, m])
            for c in ("passes", "passes_A571"):
                x[c] = x[c].fillna(False).astype(bool) if c in x else False
            R.append(x.assign(base=base, kind=cell[0], amp_sd=cell[1], peak_h=cell[2]))
            print(base, cell, "as late on 14", round((x["14"] >= SEEN["14"]).mean(), 3), "and a clock", round(((x["14"] >= SEEN["14"]) & x.passes).mean(), 3), flush=True)
            pd.concat(R).to_csv(out / "grid.csv", index=False)


# ---- the biopsies, read --------------------------------------------------------------------------------------------------------------------------


def shapes(R, seen):
    """Share of the planted cohorts without a delay that read at least as late as the biopsies, and that also pass the paper's pattern test."""
    rows = []
    for key, x in R.groupby(["base", "kind", "amp_sd", "peak_h"], sort=False):
        row = dict(zip(("base", "kind", "amp_sd", "peak_h"), key), n=len(x), normal=key[1:] in NORMAL)
        for name, late in {k: x[k] >= seen[k] for k in WAVES}.items() | {"14 and 13": (x["14"] >= seen["14"]) & (x["13"] >= seen["13"])}.items():
            row |= {f"as_late_{name}": late.mean(), f"as_late_and_clock_{name}": (late & x.passes).mean() if name != "13" else np.nan}      # pattern tested only where 14 or core are late
        rows.append(row | {f"q95_{k}": x[k].quantile(.95) for k in WAVES})
    return pd.DataFrame(rows)


def score(out, dry):
    setup, to = json.loads((out / "setup.json").read_text()), out / "dry" if dry else out
    to.mkdir(exist_ok=True)
    data = biopsies()
    P = Z.prepare(data)
    clock, names = P["clock"], P["series"]
    if dry:                                                                            # a planted clock, 1.5 h late, in place of the clock genes
        clock = Z.plant(P, (Z.base_shape("skin"),) * 2, setup["share"]["skin"], 1.5, np.random.default_rng([SEED, 9]))
        data = dict(zip(names, M.as_frames(clock).values()))
    rng = np.random.default_rng([SEED, 3])
    Q = pd.DataFrame([dict(skin=s, patients=sum(len(v[0]) for v in clock), **pattern(clock, i, np.random.default_rng([SEED, 4, i]), 999)) for i, s in enumerate(SKINS)])
    picks = {k: rng.integers(0, len(v[0]), (2000, len(v[0]))) for k, v in data.items()}
    rows, draws, best = [], {}, {}
    for g, wave in WAVES.items():
        for name, part in {"both sets": data, **{k: {k: v} for k, v in data.items()}}.items():
            p = states(part, wave)
            d, b = later(p), later(p, picks)
            b = d + M.wrap(b - d)
            rows.append(dict(patients=sum(len(v[0]) for v in p.values()), biopsies=name, genes=g, later_h=d, lo90=np.quantile(b, .05), hi90=np.quantile(b, .95), lo95=np.quantile(b, .025), hi95=np.quantile(b, .975), p=exchanged(p, 10000, np.random.default_rng([SEED, 5]))))
            if name == "both sets":
                best[g], draws[g] = d, b
    D = pd.DataFrame(rows)
    E = pd.DataFrame([dict(difference=f"14 minus {g}", h=best["14"] - best[g], lo90=np.quantile(draws["14"] - draws[g], .05), hi90=np.quantile(draws["14"] - draws[g], .95)) for g in ("13", "core")])
    L = pd.DataFrame([dict(without=g, later_h=later(states(data, Z.WF.drop([g])))) for g in Z.GENES])
    S = shapes(pd.read_csv(out / "grid.csv"), best)
    t = D[(D.biopsies == "both sets")].set_index("genes")
    verdict = {"H623.1 both skins carry a clock": bool(Q.clock.all()), "H623.2 late without NR1D1": bool(t.p["13"] < .05 and t.lo90["13"] > 0),
               "H623.3 no normal shape reads as late": bool((S[S.normal]["as_late_and_clock_14"] <= .05).all())}
    verdict["the delay holds"] = all(verdict.values())
    for name, x in dict(pattern=Q, delay=D, differences=E, left_out=L, shape=S).items():
        x.to_csv(to / f"{name}.csv", index=False)
        print(f"\n{name}\n{x.round(3).to_string(index=False)}")
    (to / "verdict.json").write_text(json.dumps(verdict, indent=1))
    print(verdict)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("gate", "grid", "score"))
    ap.add_argument("--n", type=int, help="planted cohorts per case")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--dry", action="store_true", help="score: a planted clock in place of the clock genes, output/dry")
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    pd.set_option("display.width", 250, "display.max_columns", 40)
    Z.limit_threads(1)
    a.out.mkdir(parents=True, exist_ok=True)
    score(a.out, a.dry) if a.stage == "score" else dict(gate=gate, grid=grid)[a.stage](a.n or dict(gate=200, grid=1000)[a.stage], a.jobs, a.out)
