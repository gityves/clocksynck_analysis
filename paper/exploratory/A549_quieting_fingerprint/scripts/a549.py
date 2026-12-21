"""A549 (registered 2026-12-22): do intensive care and COPD quiet the body's clocks in the same way?

For a group difference, the change of the shared variance (a) and of the organs' own clock variance (g), gene-level noise taken
out: lost drive g = 0, damping g = a / 2, a weaker signal as a whole g = a (METHOD 3b). Model `common.clock_strength.estimate`.
  --stage power  nuisance with every group difference at 0; what the designs decide, on simulated data
  --stage score  H549.1-5 and the descriptive readouts (run once, after the power note is committed)
Outputs (`../output/`): design.csv, power.csv, decidable.csv | tests.csv, estimates.csv, organs.csv. Aggregates only.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A549_quieting_fingerprint/scripts/a549.py --stage power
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
from common import clock_strength as C, gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
SOLID = ["Muscle - Skeletal", "Thyroid", "Artery - Tibial", "Heart - Atrial Appendage", "Adipose - Visceral (Omentum)", "Esophagus - Mucosa",
         "Nerve - Tibial", "Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)", "Adipose - Subcutaneous", "Lung"]
MORE = ["Breast - Mammary Tissue", "Heart - Left Ventricle", "Liver", "Artery - Aorta", "Esophagus - Muscularis"]
SIZE = {"icu": -0.41, "icu_living_brain": -0.41, "copd": -0.40}
SEED, N_PERM, N_BOOT, N_SIM, BATCH = 549, 1000, 500, 100, 50
TRIO = ["PER1", "PER2", "NR1D1"]
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)


def batches(n):
    return [slice(i, min(i + BATCH, n)) for i in range(0, n, BATCH)]


# ---- designs ---------------------------------------------------------------------------------------------------------
def sample_table(tissues, hardy):
    """Donor median RIN and ischaemic time (h) over the tissues used."""
    import anndata as ad
    a = ad.read_h5ad(gtex.LABELLED, backed="r")
    o = a.obs[a.obs.tissue.astype(str).isin(tissues) & a.obs.DTHHRDY.isin(hardy)]
    out = pd.DataFrame(dict(rin=o.rin.astype(float), ischaemic=o.ischemic_time.astype(float) / 60)).groupby(o.subject.astype(str)).median()
    a.file.close()
    return out


def covariates(name):
    """(tissues, donor table: case 0 / 1 first, then the covariates centred on all donors, permutation blocks)."""
    icu = name.startswith("icu")
    tissues, hardy = (SOLID, (0, 1, 2)) if icu else (SOLID + MORE, (1, 2))
    q = sample_table(tissues, hardy)
    ph = gtex.phenotypes(["COHORT", "DTHHRDY", "DTHVNT", "DTHVNTD", "AGE", "SEX", "MHCOPD"]).reindex(q.index)
    num = lambda c: pd.to_numeric(ph[c], errors="coerce")  # noqa: E731
    fast = num("DTHHRDY").isin([1, 2]) & (num("DTHVNT") == 0)
    if icu:
        vent = (num("DTHHRDY") == 0) & (num("DTHVNTD") / 24).between(0, 21)
        if name == "icu_living_brain":
            vent &= ph.COHORT.eq("Postmortem")
        case = pd.Series(np.where(vent, 1.0, np.where(fast, 0.0, np.nan)), index=q.index)
    else:
        case = num("MHCOPD").where(fast & num("MHCOPD").isin([0, 1]))
    x = pd.DataFrame(dict(case=case, age=num("AGE") / 10, male=(num("SEX") == 1) * 1.0, rin=q.rin, ischaemic=q.ischaemic / 10))
    if name == "icu":
        x["organ_donor"] = ph.COHORT.eq("Organ Donor (OPO)") * 1.0 * (case == 1)
    x = x.dropna()
    blocks = x.male.astype(str) + (x.age > x.age.median()).astype(str)
    centre = x[x.case == 1].mean() if icu else x.mean()
    for c in x.columns.drop("case"):  # the group difference is read at the mean case (intensive care) or the mean donor (COPD)
        x[c] -= centre[c] * (x.case if c == "organ_donor" else 1.0)
    return tissues, x, blocks


def states(name, drop=None):
    tissues, x, blocks = covariates(name)
    pb, _ = gtex.load(tissues=tissues, hardy=(0, 1, 2) if name.startswith("icu") else (1, 2), genes="clock", depth="library_size", require_tod=False)
    pb = pb[pb.donor.isin(x.index)]
    ds = cs.Dataset(pb, anchors=sorted(set(pb.compartment)), waveform=cs.gtex(), drop_genes=drop)
    d = C.States.from_dataset(ds, x)
    return d.with_gene_noise(ds, x.case), blocks.set_axis(blocks.index.astype(str)).reindex(d.donors).to_numpy()


def permuted(d, blocks, n, rng):
    X = np.repeat(d.x[None], n, 0)
    for b in range(n):
        for q in np.unique(blocks):
            i = np.flatnonzero(blocks == q)
            X[b, i, 0] = d.x[rng.permutation(i), 0]
    return X


# ---- organ heterogeneity ---------------------------------------------------------------------------------------------
def organ_changes(d, case, start0, start1):
    """Per draw: log S of every organ in cases minus controls, each arm fitted alone (covariates kept). `case`: draws x donors."""
    rest = d.with_x(d.x[:, 1:])
    fits = [C.estimate(rest, weights=w, start=s, max_iter=150) for w, s in ((1 - case, start0), (case, start1))]
    return fits[1].log_S - fits[0].log_S


def heterogeneity(change, n):
    """Weighted variance of the organs' changes around their weighted mean (weights: cases seen)."""
    w = n / n.sum()
    return ((change - (change * w).sum(1, keepdims=True)) ** 2 * w).sum(1)


# ---- power -------------------------------------------------------------------------------------------------------------
def power():
    rows, het, design = [], [], []
    for name in SIZE:
        d, _ = states(name)
        case = d.x[:, 0] == 1
        design.append(dict(design=name, cases=int(case.sum()), controls=int((~case).sum()), organs=len(d.organs),
                           organs_per_case=d.seen[case].sum(1).mean(), organs_per_control=d.seen[~case].sum(1).mean()))
        nuisance = C.estimate(d, fixed=("a", "g"))
        base = {k: v[0].copy() for k, v in nuisance.params.items()}
        a = SIZE[name]
        for truth, (da, dg) in dict(drive=(a, 0), damping=(a, a / 2), dilution=(a, a), nothing=(0, 0)).items():
            q = {k: v.copy() for k, v in base.items()}
            q["a"][0], q["g"][0] = da, dg
            q["D"][:, :, 0] = 0
            fits = [C.estimate(C.simulate(d, q, np.random.default_rng([SEED, 1, r])), start=nuisance, max_iter=200) for r in range(N_SIM)]
            x = np.array([[f.a[0, 0], f.g[0, 0]] for f in fits])
            half, full = x[:, 1] - x[:, 0] / 2, x[:, 1] - x[:, 0]
            rows.append(dict(design=name, truth=truth, a=x[:, 0].mean(), a_sd=x[:, 0].std(ddof=1), g=x[:, 1].mean(), g_sd=x[:, 1].std(ddof=1),
                             no_damping=np.mean(half - 1.645 * half.std(ddof=1) > 0), no_dilution=np.mean(full - 1.645 * full.std(ddof=1) > 0),
                             _a=x[:, 0]))
            say(name, truth, {k: round(float(v), 3) for k, v in rows[-1].items() if k not in ("design", "truth", "_a")})
        if name == "copd":
            n = d.seen[case].sum(0)
            for sd in (0.0, 0.5):
                H = []
                for r in range(N_SIM):
                    rng = np.random.default_rng([SEED, 2, r])
                    q = {k: v.copy() for k, v in base.items()}
                    q["a"][0], q["D"][:, :, 0] = a, 0
                    control = C.simulate(d, q, np.random.default_rng([SEED, 3, r]))
                    q["G"] = q["G"] * np.exp(rng.normal(0, sd / 2, len(d.organs)))[:, None]
                    cases = C.simulate(d, q, np.random.default_rng([SEED, 3, r]))
                    s = C.replace(control, beta=np.where(case[:, None, None], cases.beta, control.beta))
                    rest = C.estimate(s.with_x(s.x[:, 1:]), fixed=("a", "g"), max_iter=100)
                    H.append(heterogeneity(organ_changes(s, case[None].astype(float), rest, rest), n)[0])
                het.append(np.array(H))
                say("copd heterogeneity, organ SD", sd, "mean", round(float(np.mean(H)), 3))
    P = pd.DataFrame(rows)
    crit = {n: np.quantile(P[(P.design == n) & (P.truth == "nothing")]._a.iloc[0], 0.05) for n in SIZE}
    P["quieter"] = [np.mean(v < crit[n]) for n, v in zip(P.design, P._a)]
    P = P.drop(columns="_a").set_index(["design", "truth"])
    found = float(np.mean(het[1] > np.quantile(het[0], 0.95)))
    P.to_csv(OUT / "power.csv")
    pd.DataFrame(design).to_csv(OUT / "design.csv", index=False)
    print(pd.DataFrame(design).round(2).to_string(index=False))
    print(P.round(3).to_string())
    ok = lambda n, col, cause: bool(P.loc[(n, "drive"), col] >= .8 and P.loc[(n, cause), col] <= .05)  # noqa: E731
    D = {"H549.1": ok("icu", "no_damping", "damping"), "H549.2": bool(P.loc[("copd", "drive"), "quieter"] >= .8),
         "H549.3": ok("copd", "no_dilution", "dilution"), "H549.4": ok("copd", "no_damping", "damping"), "H549.5": found >= .8,
         "H549.5 share found": round(found, 3)}
    pd.Series(D).to_csv(OUT / "decidable.csv")
    say("decidable:", D)


# ---- score -------------------------------------------------------------------------------------------------------------
def read(name, drop=None, n_boot=N_BOOT, n_perm=N_PERM):
    d, blocks = states(name, drop)
    f = C.estimate(d)
    case = d.x[:, 0] == 1
    rng = np.random.default_rng([SEED, 4])
    null = np.concatenate([np.column_stack([q.a[:, 0], q.g[:, 0]]) for s in batches(n_perm)
                           for q in [C.estimate(d, x=permuted(d, blocks, s.stop - s.start, rng), start=f)]])
    W = C.bootstrap_weights(len(d.donors), n_boot, np.random.default_rng([SEED, 5]), case)
    boot = np.concatenate([np.column_stack([q.a[:, 0], q.g[:, 0]]) for s in batches(n_boot) for q in [C.estimate(d, weights=W[s], start=f)]])
    a, g = f.a[0, 0], f.g[0, 0]
    out = {}
    for key, fn in dict(shared=lambda x: x[:, 0], own=lambda x: x[:, 1], own_minus_half=lambda x: x[:, 1] - x[:, 0] / 2,
                        own_minus_shared=lambda x: x[:, 1] - x[:, 0]).items():
        est, sd = float(fn(np.array([[a, g]]))[0]), max(fn(boot).std(ddof=1), fn(null).std(ddof=1))
        out |= {key: est, f"{key}_lo": est - 1.645 * sd, f"{key}_hi": est + 1.645 * sd}
    out |= dict(design=name, genes="core loop" if drop else "14 genes", p_shared=float((1 + np.sum(null[:, 0] <= a)) / (1 + len(null))),
                kappa=g / a, cases=int(case.sum()), controls=int((~case).sum()))
    say(name, out["genes"], {k: round(v, 3) for k, v in out.items() if isinstance(v, float)})
    return out, d, blocks, f


def score():
    rows, keep = [], {}
    for name in SIZE:
        r, *keep[name] = read(name)
        rows.append(r)
    for name in SIZE:
        rows.append(read(name, TRIO, 200, 200)[0])
    E = pd.DataFrame(rows).set_index(["design", "genes"])
    E.to_csv(OUT / "estimates.csv")
    d, blocks, _ = keep["copd"]
    case = (d.x[:, 0] == 1).astype(float)
    rest = C.estimate(d.with_x(d.x[:, 1:]))
    start = [C.estimate(d.with_x(d.x[:, 1:]), weights=w[None], start=rest) for w in (1 - case, case)]
    n = d.seen[case == 1].sum(0)
    change = organ_changes(d, case[None], *start)
    rng, H = np.random.default_rng([SEED, 6]), []
    for s in batches(500):
        X = permuted(d, blocks, s.stop - s.start, rng)
        H.append(heterogeneity(organ_changes(d, X[:, :, 0], *start), n))
    H, h = np.concatenate(H), float(heterogeneity(change, n)[0])
    p_het = float((1 + np.sum(H >= h)) / (1 + len(H)))
    pd.DataFrame(dict(organ=d.organs, cases=n, change_log_S=change[0])).to_csv(OUT / "organs.csv", index=False)
    say("copd heterogeneity", round(h, 3), "null median", round(float(np.median(H)), 3), "p", round(p_het, 3))
    icu, copd = E.loc[("icu", "14 genes")], E.loc[("copd", "14 genes")]
    quieter = bool(copd.shared < 0 and copd.p_shared < .05)
    V = {"H549.1": bool(icu.shared < 0 and icu.own_minus_half_lo > 0), "H549.2": quieter, "H549.3": bool(quieter and copd.own_minus_shared_lo > 0),
         "H549.4": bool(quieter and copd.own_minus_half_lo > 0), "H549.5": bool(p_het > .05)}
    pd.DataFrame([dict(test=k, passes=v) for k, v in V.items()]).assign(p_heterogeneity=p_het).to_csv(OUT / "tests.csv", index=False)
    print(E.round(3).T.to_string())
    say("verdicts", V)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    torch.set_num_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    power() if a.stage == "power" else score()
