"""A550 (registered 2026-12-22): does the clock fade in intensive care behind a displacement that stays?

A547's donors, organs and covariates with the two-part model of `common.clock_strength` (a turning clock and a displacement along
one axis, each with its own trend with days on the ventilator).
  --stage power  nuisance with every trend at 0; recovery and decidability on simulated data at the real design
  --stage score  H550.1-3 and the descriptive readouts (run once, after the power note is committed)
Outputs (`../output/a550/`): power.csv, decidable.csv | tests.csv, estimates.csv, companions.csv, organs.csv. Aggregates only.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A547_icu_time_constant/scripts/a550.py --stage power
"""
import argparse
import warnings

import numpy as np
import pandas as pd
import torch

import a547 as M
from a547 import C, RATE, cs, say
from clocksync.moments import off_plane
from clocksync.pairwise import companions

OUT = M.OUT / "a550"
SEED, N_PERM, N_BOOT, N_SIM, BATCH = 550, 500, 300, 100, 25
ALL = ("a", "b", "g")


def batches(n):
    return [slice(i, min(i + BATCH, n)) for i in range(0, n, BATCH)]


def step_of(v, f):
    """Median over organs of the log clock variance, ventilated at day 0 minus fast deaths."""
    return np.median(v.log_clock - f.log_clock, axis=1)


def passes(rate, step, p_ok):
    return {"H550.1": bool(p_ok), "H550.2": bool(rate["lo"] <= RATE <= rate["hi"] and rate["lo"] > 2 * RATE and rate["hi"] < RATE / 2),
            "H550.3": bool(step["lo"] <= 0 <= step["hi"] and step["lo"] > M.ACUTE)}


def flat(fit):
    return {k: v[0].copy() for k, v in fit.params.items()}


def power():
    pb, xv, xf = M.tables()
    dv, df = M.states(pb, xv), M.states(pb, xf)
    nv, nf = C.estimate_two(dv, fixed=ALL), C.estimate_two(df, fixed=ALL)
    say(f"nuisance (trends at 0): displacement share ventilated {nv.displacement_share[0]:.2f}, fast {nf.displacement_share[0]:.2f}")
    base, pf = flat(nv), flat(nf)
    mean_days = float(dv.x[:, 0].mean())
    level = float(step_of(nv, nf)[0])  # clock variance of ventilated donors against fast deaths, averaged over the days
    truths = {}
    for name, (a, step) in dict(L=(RATE, 0.0), A=(0.0, level), S=(RATE, level - RATE * mean_days)).items():
        q = {k: v.copy() for k, v in base.items()}
        q["a"][0] = a
        q["G"] = base["G"] * np.exp((step - level) / 2)
        truths[name] = (q, step)
    draws = {}
    for name, (q, step) in truths.items():
        res = []
        for r in range(N_SIM):
            rng = np.random.default_rng([SEED, 1, r])
            sv, sf = C.simulate_two(dv, q, rng), C.simulate_two(df, pf, rng)
            start = lambda p: C.TwoParts(*[None] * 7, params={k: np.asarray(v, float)[None] for k, v in p.items()})  # noqa: E731
            fv, ff = C.estimate_two(sv, start=start(q)), C.estimate_two(sf, start=start(pf))
            res.append([fv.a[0, 0], fv.b[0, 0], step_of(fv, ff)[0], C.estimate(sv, max_iter=200).a[0, 0]])
        draws[name] = np.array(res)
        say(name, "truth", (round(q["a"][0], 3), round(step, 3)), "mean", draws[name].mean(0).round(3), "sd", draws[name].std(0, ddof=1).round(3))
    critical = np.quantile(draws["A"][:, 0], 0.05)
    rows = []
    for name, x in draws.items():
        sd = x.std(0, ddof=1)
        ok = [passes(dict(lo=a - 1.645 * sd[0], hi=a + 1.645 * sd[0]), dict(lo=s - 1.645 * sd[2], hi=s + 1.645 * sd[2]), a < critical)
              for a, _, s, _ in x]
        rows.append(dict(truth=name, clock_rate=x[:, 0].mean(), clock_rate_sd=sd[0], displacement_rate=x[:, 1].mean(), displacement_rate_sd=sd[1],
                         step=x[:, 2].mean(), step_sd=sd[2], one_part_rate=x[:, 3].mean(), **pd.DataFrame(ok).mean().to_dict()))
    P = pd.DataFrame(rows).set_index("truth")
    P.to_csv(OUT / "power.csv")
    print(P.round(3).T.to_string())
    decidable = {"H550.1": min(P.loc[["L", "S"], "H550.1"]) >= .8 and P.loc["A", "H550.1"] <= .07,
                 "H550.2": P.loc["L", "H550.2"] >= .7 and P.loc["A", "H550.2"] <= .05,
                 "H550.3": P.loc["L", "H550.3"] >= .7 and P.loc["A", "H550.3"] <= .05}
    pd.Series(decidable).to_csv(OUT / "decidable.csv")
    say("decidable:", decidable)


def signed_z(d, angles=(0.0, 0.5)):
    free = C.estimate_two(d, angles=angles)
    fixed = C.estimate_two(d, start=free, x=d.x[None], fixed=(("a", 0),))
    return float(np.sign(free.a[0, 0]) * np.sqrt(max(2 * (free.loglik[0] - fixed.loglik[0]), 0))), free


def score():
    wf = cs.gtex()
    pb, xv, xf = M.tables(genes="all")
    vent = pb[pb.donor.isin(xv.index)]
    rng = np.random.default_rng([SEED, 2])
    sets = {**{f"off_{i}": w for i, w in enumerate(off_plane(vent, wf, 40, rng))},
            **{f"responsive_{i}": w for i, w in enumerate(companions(vent, 60, "responsive", rng, wf))}}
    pb = pb[["donor", "compartment", "depth"] + sorted(set(wf.genes) | {g for w in sets.values() for g in w.genes})]
    dv, df = M.states(pb, xv), M.states(pb, xf)
    z, _ = signed_z(dv, angles=(0.0, 0.25, 0.5, 0.75))
    fv, ff = C.estimate_two(dv), C.estimate_two(df)
    say("clock fitted")
    blocks = pd.factorize(pd.Series(dv.x[:, 1]).astype(str) + (dv.x[:, 2] > np.median(dv.x[:, 2])).astype(str))[0]
    prng, null = np.random.default_rng([SEED, 3]), []
    for s in batches(N_PERM):
        X = np.repeat(dv.x[None], s.stop - s.start, 0).copy()
        for b in range(len(X)):
            for q in np.unique(blocks):
                i = np.flatnonzero(blocks == q)
                X[b, i, 0] = dv.x[prng.permutation(i), 0]
        null.append(C.estimate_two(dv, x=X, start=fv).a[:, 0])
    null = np.concatenate(null)
    p = float((1 + np.sum(null <= fv.a[0, 0])) / (1 + len(null)))
    say("permutations done")

    def boot(v, f, sv, sf, n, seed):
        rng = np.random.default_rng([SEED, seed])
        wv, wf_ = C.bootstrap_weights(len(v.donors), n, rng, v.x[:, 1]), C.bootstrap_weights(len(f.donors), n, rng)
        out = []
        for s in batches(n):
            a, b = C.estimate_two(v, weights=wv[s], start=sv), C.estimate_two(f, weights=wf_[s], start=sf)
            out.append(np.column_stack([a.a[:, 0], a.b[:, 0], a.g[:, 0], step_of(a, b), a.displacement_share, b.displacement_share]))
        return np.concatenate(out)
    B = boot(dv, df, fv, ff, N_BOOT, 4)
    say("bootstrap done")
    rows = []
    for name, w in sets.items():
        try:
            rows.append(dict(set=name, family=name.split("_")[0], z=signed_z(M.states(pb, xv, w))[0]))
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as e:
            rows.append(dict(set=name, family=name.split("_")[0], z=np.nan, error=str(e)[:80]))
    comp = pd.DataFrame(rows)
    comp.to_csv(OUT / "companions.csv", index=False)
    q05 = comp.groupby("family").z.quantile(0.05).to_dict()
    say("companions done", q05)
    I = lambda j: M.interval(B[:, j])  # noqa: E731
    est = {"clock_rate": dict(est=fv.a[0, 0], **I(0)), "displacement_rate": dict(est=fv.b[0, 0], **I(1)), "own_noise_rate": dict(est=fv.g[0, 0], **I(2)),
           "clock_step_day0": dict(est=step_of(fv, ff)[0], **I(3)), "displacement_share_ventilated": dict(est=fv.displacement_share[0], **I(4)),
           "displacement_share_fast": dict(est=ff.displacement_share[0], **I(5)),
           "displacement_direction_h": dict(est=np.mod(fv.params["theta"][0, 0], np.pi) * 24 / (2 * np.pi))}
    V = passes(est["clock_rate"], est["clock_step_day0"], fv.a[0, 0] < 0 and p < 0.05 and z < min(q05.values()))
    pd.DataFrame([dict(test=k, passes=v) for k, v in V.items()]).assign(p_perm=p, z=z, **{f"q05_{k}": v for k, v in q05.items()}).to_csv(
        OUT / "tests.csv", index=False)
    core, corefast = M.states(pb, xv, drop=M.TRIO), M.states(pb, xf, drop=M.TRIO)
    cv, cf = C.estimate_two(core), C.estimate_two(corefast)
    bc = boot(core, corefast, cv, cf, 100, 5)
    est["core_clock_rate"], est["core_clock_step_day0"] = dict(est=cv.a[0, 0], **M.interval(bc[:, 0])), dict(est=step_of(cv, cf)[0], **M.interval(bc[:, 3]))
    for name, sel in (("organ_donors", dv.x[:, 1] > 0), ("living_brain", dv.x[:, 1] < 0)):
        sub = C.States(dv.beta[sel], dv.cov[sel], dv.seen[sel], np.delete(dv.x[sel], 1, 1), dv.donors[sel], dv.organs, ["days", "age", "male", "ischaemic"])
        f = C.estimate_two(sub)
        w = C.bootstrap_weights(int(sel.sum()), 100, np.random.default_rng([SEED, 6]))
        b = np.concatenate([C.estimate_two(sub, weights=w[s], start=f).a[:, 0] for s in batches(100)])
        est[f"clock_rate_{name}"] = dict(est=f.a[0, 0], **M.interval(b), n=int(sel.sum()))
    E = pd.DataFrame(est).T.astype(float)
    E.to_csv(OUT / "estimates.csv")
    pd.DataFrame(dict(organ=dv.organs, log_clock_day0=fv.log_clock[0], log_clock_fast=ff.log_clock[0], log_displacement_day0=fv.log_displacement[0],
                      log_displacement_fast=ff.log_displacement[0])).to_csv(OUT / "organs.csv", index=False)
    print(E.round(3).to_string())
    say("verdicts", V, "p", p, "z", round(z, 2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    torch.set_num_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    power() if a.stage == "power" else score()
