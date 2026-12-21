"""A547 (registered 2026-12-21): does the body's rhythm fade in intensive care at the rate at which organ clocks re-align?

Model: `common.clock_strength` (shared and own clock variance as log-linear functions of days on the ventilator and covariates,
maximum likelihood on the clock states of a donor's organs). Ventilated GTEx donors (Hardy 0, ventilation time <= 21 d) against
fast deaths never ventilated; 11 solid A164 body tissues; 14 genes.
  --stage power  nuisance fitted with every trend at 0; recovery and decidability on simulated data at the real design
  --stage score  H547.1-4 and the registered descriptive readouts (run once, after the power note is committed)
Outputs (`../output/`): power.csv, design.csv | tests.csv, estimates.csv, companions.csv, organs.csv. Aggregates only.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A547_icu_time_constant/scripts/a547.py --stage power
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
import clocksync as cs  # noqa: E402
from clocksync.moments import off_plane  # noqa: E402
from clocksync.pairwise import companions  # noqa: E402
from common import clock_strength as C, gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
SOLID = ["Muscle - Skeletal", "Thyroid", "Artery - Tibial", "Heart - Atrial Appendage", "Adipose - Visceral (Omentum)",
         "Esophagus - Mucosa", "Nerve - Tibial", "Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)",
         "Adipose - Subcutaneous", "Lung"]
RATE = -2 / np.sqrt(7.7 * 8.5)  # per day, log variance
ACUTE = -0.625  # median log S loss of A412
MAX_DAYS, SEED = 21, 547
N_PERM, N_BOOT, N_SIM, BATCH = 1000, 500, 200, 50
TRIO = ["PER1", "PER2", "NR1D1"]
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)


# ---- design ----------------------------------------------------------------------------------------------------------
def tables(genes="clock", tissues=SOLID):
    """(pseudobulk of both groups, covariates of the ventilated donors, covariates of the fast deaths)."""
    pb, don = gtex.load(tissues=list(tissues), hardy=(0, 1, 2), genes=genes, depth="library_size", require_tod=False)
    ph = gtex.phenotypes(["COHORT", "DTHVNT", "DTHVNTD", "AGE", "SEX"]).reindex(don.index)
    isch = isch_hours(tissues).reindex(don.index)
    q = pd.DataFrame(dict(days=pd.to_numeric(ph.DTHVNTD, errors="coerce") / 24, organ_donor=ph.COHORT.eq("Organ Donor (OPO)") * 1.0,
                          age=pd.to_numeric(ph.AGE, errors="coerce") / 10, male=pd.to_numeric(ph.SEX, errors="coerce").eq(1) * 1.0,
                          ischaemic=isch))
    vent = q[(don.hardy == 0) & q.days.between(0, MAX_DAYS)]
    fast = q[don.hardy.isin([1, 2]) & (pd.to_numeric(ph.DTHVNT, errors="coerce") == 0)]
    age, isc = vent.age.mean(), vent.ischaemic.mean()
    for t in (vent, fast):  # reference donor: mean ventilated age, sex and cohort balanced
        t.loc[:, "age"], t.loc[:, "male"], t.loc[:, "organ_donor"] = t.age - age, t.male - 0.5, t.organ_donor - 0.5
    vent = vent.assign(ischaemic=(vent.ischaemic - isc) / 10)
    fast = fast.assign(ischaemic=(fast.ischaemic - fast.ischaemic.mean()) / 10)
    return pb, vent[["days", "organ_donor", "age", "male", "ischaemic"]].dropna(), fast[["age", "male", "ischaemic"]].dropna()


def isch_hours(tissues):
    """Donor median ischaemic time (h) over the tissues used."""
    import anndata as ad
    a = ad.read_h5ad(gtex.LABELLED, backed="r")
    o = a.obs[a.obs.tissue.astype(str).isin(list(tissues))]
    s = o.ischemic_time.astype(float).groupby(o.subject.astype(str)).median() / 60
    a.file.close()
    return s


def states(pb, x, waveform=None, drop=None):
    t = pb[pb.donor.isin(x.index)]
    wf = waveform or cs.gtex()
    organs = [k for k in dict.fromkeys(t.compartment)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = cs.Dataset(t[["donor", "compartment", "depth"] + list(wf.genes)], anchors=organs, waveform=wf, drop_genes=drop)
    return C.States.from_dataset(ds, x, organs=sorted(organs))


# ---- statistics ------------------------------------------------------------------------------------------------------
def step_of(fv, ff):
    """Median over organs of log S (ventilated, day 0) - log S (fast deaths), per batch."""
    return np.median(fv.log_S - ff.log_S, axis=1)


def batches(n):
    return [slice(i, min(i + BATCH, n)) for i in range(0, n, BATCH)]


def bootstrap(dv, df, fv, ff, n, seed):
    """Donor bootstraps (within cohort; fast deaths separately): rate, own-noise trend and step."""
    rng = np.random.default_rng([SEED, seed])
    wv = C.bootstrap_weights(len(dv.donors), n, rng, dv.x[:, 1])
    wf = C.bootstrap_weights(len(df.donors), n, rng)
    out = []
    for s in batches(n):
        a, b = C.estimate(dv, weights=wv[s], start=fv), C.estimate(df, weights=wf[s], start=ff)
        out.append(np.column_stack([a.a[:, 0], a.g[:, 0], step_of(a, b)]))
    return np.concatenate(out)


def signed_z(d, start=None):
    """Signed likelihood-ratio z of the trend of the shared variance with days."""
    f1 = C.estimate(d, start=start)
    f0 = C.estimate(d, start=f1, fixed=(("a", 0),))
    return float(np.sign(f1.a[0, 0]) * np.sqrt(max(2 * (f1.loglik[0] - f0.loglik[0]), 0))), f1


def verdicts(rate, own, step, p=None, z=None, q05=None):
    """The registered rules on point values and 90 % intervals: dicts est, lo, hi (own: the ratio g_T / a_T)."""
    out = {}
    if p is not None:
        out["H547.1"] = bool(rate["est"] < 0 and p < 0.05 and (q05 is None or z < min(q05.values())))
    out["H547.2"] = bool(rate["lo"] <= RATE <= rate["hi"] and rate["lo"] > 2 * RATE and rate["hi"] < RATE / 2)
    out["H547.3"] = bool(step["lo"] <= 0 <= step["hi"] and step["lo"] > ACUTE)
    out["H547.4"] = bool(own["hi"] < 0.5)
    return out


def interval(x):
    return dict(lo=float(np.nanquantile(x, 0.05)), hi=float(np.nanquantile(x, 0.95)))


# ---- power -----------------------------------------------------------------------------------------------------------
def power():
    pb, xv, xf = tables()
    dv, df = states(pb, xv), states(pb, xf)
    say(f"ventilated {len(dv.donors)} donors ({dv.seen.sum(1).mean():.1f} organs each), fast {len(df.donors)} "
        f"({df.seen.sum(1).mean():.1f}); days median {np.median(dv.x[:, 0]):.2f}, quartiles {np.quantile(dv.x[:, 0], [.25, .75]).round(2)}")
    pd.DataFrame(dict(organ=dv.organs, n_ventilated=dv.seen.sum(0), n_fast=[df.seen[:, df.organs.index(o)].sum() for o in dv.organs]
                      )).to_csv(OUT / "design.csv", index=False)
    nv, nf = C.estimate(dv, fixed=("a", "g")), C.estimate(df, fixed=("a", "g"))  # nuisance only: every trend held at 0
    say("nuisance fitted (trends held at 0)")
    pf = {k: v[0] for k, v in nf.params.items()}
    base = {k: v[0].copy() for k, v in nv.params.items()}
    mean_days = dv.x[:, 0].mean()
    lost = base["L"].copy()
    log_v = np.median(nf.log_S[0] - nv.log_S[0]) / 2  # half the log variance: scale of the shared state
    truths = {}
    for name, (a, g, step) in dict(L=(RATE, 0, 0), A=(0, 0, ACUTE), W=(RATE, RATE, 0), zero=(0, 0, None)).items():
        q = {k: v.copy() for k, v in base.items()}
        q["a"][:], q["g"][:] = 0, 0
        q["a"][0], q["g"][0] = a, g
        shift = 0.0 if step is None else log_v + step / 2
        q["L"] = lost + np.array([shift, 0, shift])
        q["L"][1] = lost[1] * np.exp(shift)
        q["log_psi"] = base["log_psi"] - g * mean_days  # the own noise at the mean ventilation time stays the fitted one
        truths[name] = q
    rows = []
    for name, q in truths.items():
        res = []
        for r in range(N_SIM):
            rng = np.random.default_rng([SEED, 1, r])
            sv, sf = C.simulate(dv, q, rng), C.simulate(df, pf, rng)
            fv, ff = C.estimate(sv, max_iter=200), C.estimate(sf, max_iter=200)
            res.append([fv.a[0, 0], fv.g[0, 0], step_of(fv, ff)[0]])
        x = np.array(res)
        rows.append(dict(truth=name, rate=x[:, 0].mean(), rate_sd=x[:, 0].std(ddof=1), own=x[:, 1].mean(), own_sd=x[:, 1].std(ddof=1),
                         step=x[:, 2].mean(), step_sd=x[:, 2].std(ddof=1), draws=x))
        say(name, {k: round(v, 3) for k, v in rows[-1].items() if k not in ("truth", "draws")})
    # decision rules with intervals of the replicate SD (the bootstrap stands in for it at scoring)
    sd = {r["truth"]: r for r in rows}
    crit = np.quantile(sd["zero"]["draws"][:, 0], 0.05)  # 5 % point of the rate without a trend
    out = []
    for name, r in sd.items():
        x, ok = r["draws"], []
        for a, g, s in x:
            rate = dict(est=a, lo=a - 1.645 * r["rate_sd"], hi=a + 1.645 * r["rate_sd"])
            step = dict(lo=s - 1.645 * r["step_sd"], hi=s + 1.645 * r["step_sd"])
            kappa = g / a if a != 0 else np.nan
            own = dict(hi=kappa + 1.645 * np.std(x[:, 1] / x[:, 0], ddof=1))
            ok.append({"H547.1": a < crit, **verdicts(rate, own, step)})
        out.append(dict(truth=name, **{k: v for k, v in r.items() if k not in ("truth", "draws")}, **pd.DataFrame(ok).mean().to_dict()))
    P = pd.DataFrame(out).set_index("truth")
    P.to_csv(OUT / "power.csv")
    print(P.round(3).to_string())
    dec = {"H547.1": P.loc["L", "H547.1"] >= .8 and P.loc["zero", "H547.1"] <= .07,
           "H547.2": P.loc["L", "H547.2"] >= .8 and P.loc["A", "H547.2"] <= .05,
           "H547.3": P.loc["L", "H547.3"] >= .8 and P.loc["A", "H547.3"] <= .05,
           "H547.4": P.loc["L", "H547.4"] >= .8 and P.loc["W", "H547.4"] <= .05}
    pd.Series(dec).to_csv(OUT / "decidable.csv")
    say("decidable:", dec)


# ---- score -----------------------------------------------------------------------------------------------------------
def score():
    wf = cs.gtex()
    pb, xv, xf = tables(genes="all")
    genes = [c for c in pb.columns if c not in ("donor", "compartment", "depth")]
    ventpb = pb[pb.donor.isin(xv.index)]
    rng = np.random.default_rng([SEED, 2])
    sets = {**{f"off_{i}": w for i, w in enumerate(off_plane(ventpb, wf, 40, rng))},
            **{f"responsive_{i}": w for i, w in enumerate(companions(ventpb, 200, "responsive", rng, wf))}}
    keep = sorted(set(wf.genes) | {g for w in sets.values() for g in w.genes})
    pb = pb[["donor", "compartment", "depth"] + keep]
    say(f"{len(genes)} genes read; {len(sets)} companion planes")
    dv, df = states(pb, xv), states(pb, xf)
    z, fv = signed_z(dv)
    ff = C.estimate(df)
    say("clock fitted")
    # permutation of the days within cohort x age half
    blocks = pd.factorize(pd.Series(dv.x[:, 1]).astype(str) + (dv.x[:, 2] > np.median(dv.x[:, 2])).astype(str))[0]
    prng, null = np.random.default_rng([SEED, 3]), []
    for s in batches(N_PERM):
        X = np.repeat(dv.x[None], s.stop - s.start, 0).copy()
        for b in range(len(X)):
            for q in np.unique(blocks):
                i = np.flatnonzero(blocks == q)
                X[b, i, 0] = dv.x[prng.permutation(i), 0]
        null.append(C.estimate(dv, x=X, start=fv).a[:, 0])
    null = np.concatenate(null)
    p = float((1 + np.sum(null <= fv.a[0, 0])) / (1 + len(null)))
    say("permutations done")
    bt = bootstrap(dv, df, fv, ff, N_BOOT, 4)
    say("bootstrap done")
    comp = []
    for name, w in sets.items():
        try:
            zc, f = signed_z(states(pb, xv, w))
            comp.append(dict(set=name, family=name.split("_")[0], z=zc, rate=f.a[0, 0],
                             shared_share=float(np.median(1 / (1 + 2 * np.exp(f.log_psi[0] - f.log_S[0]))))))
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as e:
            comp.append(dict(set=name, family=name.split("_")[0], z=np.nan, error=str(e)[:80]))
    comp = pd.DataFrame(comp)
    comp.to_csv(OUT / "companions.csv", index=False)
    q05 = comp.groupby("family").z.quantile(0.05).to_dict()
    say("companions done", q05)
    est = dict(rate=dict(est=float(fv.a[0, 0]), **interval(bt[:, 0])), own_trend=dict(est=float(fv.g[0, 0]), **interval(bt[:, 1])),
               kappa=dict(est=float(fv.g[0, 0] / fv.a[0, 0]), **interval(bt[:, 1] / bt[:, 0])),
               step=dict(est=float(step_of(fv, ff)[0]), **interval(bt[:, 2])),
               time_constant_d=dict(est=float(-2 / fv.a[0, 0]), lo=float(-2 / np.quantile(bt[:, 0], .05)), hi=float(-2 / np.quantile(bt[:, 0], .95))))
    V = verdicts(est["rate"], est["kappa"], est["step"], p, z, q05)
    pd.DataFrame([dict(test=k, passes=v) for k, v in V.items()]).assign(p_perm=p, z=z, **{f"q05_{k}": v for k, v in q05.items()}).to_csv(
        OUT / "tests.csv", index=False)
    # descriptive
    pm = dv.x[:, 1] < 0
    est["predicted_loss_living_brain"] = dict(est=float(np.log(np.mean(np.exp(RATE * dv.x[pm, 0])))))
    est["measured_loss_living_brain"] = dict(est=float(np.log(np.mean(np.exp(dv.x[pm] @ fv.a[0]))) + step_of(fv, ff)[0]))
    for nm, sel in (("organ_donors", ~pm), ("living_brain", pm)):
        w = C.bootstrap_weights(int(sel.sum()), 200, np.random.default_rng([SEED, 5]))
        sub = C.States(dv.beta[sel], dv.cov[sel], dv.seen[sel], np.delete(dv.x[sel], 1, 1), dv.donors[sel], dv.organs, ["days", "age", "male", "ischaemic"])
        f = C.estimate(sub)
        b = np.concatenate([C.estimate(sub, weights=w[s], start=f).a[:, 0] for s in batches(200)])
        est[f"rate_{nm}"] = dict(est=float(f.a[0, 0]), **interval(b), n=int(sel.sum()))
    x2 = np.column_stack([np.minimum(dv.x[:, 0], 4), np.maximum(dv.x[:, 0] - 4, 0), dv.x[:, 1:]])
    d2 = C.States(dv.beta, dv.cov, dv.seen, x2, dv.donors, dv.organs, ["to_day4", "after_day4", "organ_donor", "age", "male", "ischaemic"])
    f2 = C.estimate(d2)
    w2 = C.bootstrap_weights(len(dv.donors), 200, np.random.default_rng([SEED, 6]), dv.x[:, 1])
    b2 = np.concatenate([C.estimate(d2, weights=w2[s], start=f2).a[:, :2] for s in batches(200)])
    est["rate_to_day4"], est["rate_after_day4"] = (dict(est=float(f2.a[0, j]), **interval(b2[:, j])) for j in (0, 1))
    core, corefast = states(pb, xv, drop=TRIO), states(pb, xf, drop=TRIO)
    fc, fcf = C.estimate(core), C.estimate(corefast)
    bc = bootstrap(core, corefast, fc, fcf, 200, 7)
    est["rate_core"] = dict(est=float(fc.a[0, 0]), **interval(bc[:, 0]))
    est["step_core"] = dict(est=float(step_of(fc, fcf)[0]), **interval(bc[:, 2]))
    for j, nm in enumerate(dv.names[1:], 1):
        est[f"covariate_{nm}"] = dict(est=float(fv.a[0, j]))
    E = pd.DataFrame(est).T
    E.to_csv(OUT / "estimates.csv")
    pd.DataFrame(dict(organ=dv.organs, log_S_day0=fv.log_S[0], log_S_fast=ff.log_S[0], log_psi_vent=fv.log_psi[0], log_psi_fast=ff.log_psi[0])
                 ).to_csv(OUT / "organs.csv", index=False)
    print(E.round(3).to_string())
    say("verdicts", V, "p", p, "z", round(z, 2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    torch.set_num_threads(6)
    OUT.mkdir(parents=True, exist_ok=True)
    power() if a.stage == "power" else score()
