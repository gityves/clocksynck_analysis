"""A532 power note: planted pre-mRNA lead / static states on the real design of the CCLE lines and the GTEx skin control
(settings: "A532 / A533 power-note settings" and "A532 amendment ... Correction", paper/docs/registered_experiments.md).

BLIND: no statistic is ever computed on the real clock-gene structure of any unit. The real counts enter only as per-gene
fractions and depths; each clock gene's (spliced, unspliced) log-fraction pair is first permuted jointly across samples within
stratum, then the planted signal is added by binomial thinning (`clocksync.simulate.thin_clock`). `lead_on` and friends accept only
`Sim` objects, which only `simulate` can build. Only per-gene means are saved.

Units (strata for the gate / residualisation; bootstrap groups):
  ccle_pooled  A529 solid lines with a recount3 run; strata = lineage x library type (A529 `stratum`: stranded / unstranded),
               groups = lineage.
  gtex_skin    the 606 freeze samples, one per donor-sample, no strata, one bootstrap group (A342's skin design adjusts only for
               its volunteer; no volunteer or batch term exists in GTEx, none is added).
  fibroblast   39 Fibroblast lines (descriptive reference), strata = library type (all unstranded), one group.
Waveform: clocksync.gtex() with DBP dropped (13 genes). Scenarios per scale s in {1, 0.5}: C1 (lead 1.27 h), C0.6 (0.61 h),
C1axis (descriptive phase-concentrated variant: one axis, signed amplitude ~ N(0,1), unspliced rotated 1.27 h), S0 (axis -42 deg,
identical in both layers), S0' (S0 with a random half of the genes planted in the spliced layer only).
Estimators: primary `split_lead` (50 splits, 1,000 permutations within strata, 500 bootstrap resamples within groups); companions
`pre_mrna_lead` (matched, 5 thinning reps) and `pergene_lead`, on the same permutation / bootstrap draws.
Rules (primary): cyc = gate p < 0.05 and interval within (0, 6 h) [P532.0 on gtex_skin C1; H532.1 on ccle_pooled additionally needs
the pergene lead > 0]; static = gate p < 0.05 and interval inside (-0.5, 0.5 h) [H532.2].

    python a532_power.py [--reps 200] [--jobs 4] [--check]
"""
from __future__ import annotations

import argparse
import os
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
import clocksync as cs  # noqa: E402
from clocksync import lead as L  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402

D = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "recount3_a532"
INV = HERE.parents[1] / "output" / "inventory"
OUT = HERE.parents[1] / "output" / "power"
MODELS = PAPER / "exploratory/A529_cell_lines/output/units/models.csv"
WF = cs.gtex().drop(["DBP"])
GENES = list(WF.genes)
SEED = 532
LEADS = {"C1": 1.27, "C0.6": 0.61}
AXIS = np.deg2rad(-42.0)
SCALES = (1.0, 0.5)
SCEN = ("C1", "C0.6", "C1axis", "S0", "S0p")
N_SPLITS, N_PERM, N_BOOT, MATCH_REPS = 50, 1000, 500, 5
HOURS = 24 / (2 * np.pi)


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- blindness guard -------------------------------------------------------------------------------------------------
_TOKEN = object()


class Sim:
    """Counts produced by `simulate` (permuted clock genes + planted signal): the only input the estimators accept."""
    def __init__(self, spliced, unspliced, token):
        if token is not _TOKEN:
            raise RuntimeError("Sim objects come from simulate() only: no statistic on real clock-gene counts (A532 blindness)")
        self.s, self.u = spliced, unspliced


class Real:
    """One unit: spliced / unspliced counts (n x 13, waveform order), depths, strata, bootstrap groups, design Z. Read by `simulate` only."""
    def __init__(self, s, u, ds, du, strata, groups):
        self.s, self.u, self.ds, self.du, self.strata, self.groups = s, u, ds, du, strata, groups
        self.Z = np.eye(strata.max() + 1)[strata] if strata.max() > 0 else None


def estimates(sim: Sim, real: Real, rng):
    """Split (primary), matched and per-gene leads on shared bootstrap draws. Returns dict of Lead."""
    if not isinstance(sim, Sim):
        raise RuntimeError("blindness guard: estimators take simulated counts only")
    boot = L.bootstrap(real.groups, rng, N_BOOT)
    out = {"split": L.split_lead(sim.s, sim.u, WF, real.ds, real.du, real.Z, groups=real.strata, n_splits=N_SPLITS,
                                 n_perm=N_PERM, n_boot=N_BOOT, boot=boot, rng=rng),
           "matched": L.pre_mrna_lead(sim.s, sim.u, WF, real.ds, real.du, real.Z, groups=real.strata, strata=real.strata,
                                      reps=MATCH_REPS, n_perm=N_PERM, n_boot=N_BOOT, boot=boot, rng=rng)}
    perm = L.permutations(real.strata, rng, N_PERM)
    ys, yu = L.log_fractions(sim.s, real.ds, real.Z), L.log_fractions(sim.u, real.du, real.Z)
    out["pergene"] = L.pergene_lead(ys, yu, sim.s, WF, perm, boot)[0]
    return out


# ---- real designs ------------------------------------------------------------------------------------------------------
def load_units():
    q = pd.read_csv(D / "qc.csv")
    m = pd.read_csv(MODELS)[["ModelID", "stratum", "OncotreeLineage"]]
    gr = pd.read_csv(INV / "gene_regions.csv")
    gid = {g: gr.gene_id[gr.gene_name == g].iloc[0] for g in GENES}
    assert all((gr.gene_name == g).sum() == 1 for g in GENES)
    units, means = {}, []
    for src in ("ccle", "gtex"):
        sp = pd.read_parquet(D / f"{src}_spliced.parquet", columns=None).loc[[gid[g] for g in GENES]]
        un = pd.read_parquet(D / f"{src}_unspliced.parquet", columns=None).loc[[gid[g] for g in GENES]]
        qs = q[q.source == src].reset_index(drop=True)
        if src == "ccle":
            qs = qs.merge(m, left_on="label", right_on="ModelID", how="left", validate="1:1")
            assert qs.stratum.notna().all()
        sets = {"ccle_pooled": qs[qs.group != "Fibroblast"], "fibroblast": qs[qs.group == "Fibroblast"]} if src == "ccle" \
            else {"gtex_skin": qs}
        for name, Q in sets.items():
            Q = Q.sort_values("sample").reset_index(drop=True)
            if name == "ccle_pooled":
                strata = pd.factorize(Q.group + "|" + Q.stratum)[0]
                groups = pd.factorize(Q.group)[0]
            elif name == "fibroblast":
                strata = pd.factorize(Q.stratum)[0]
                groups = np.zeros(len(Q), int)
            else:
                strata, groups = np.zeros(len(Q), int), np.zeros(len(Q), int)
            S = sp[Q["sample"]].to_numpy().T
            U = un[Q["sample"]].to_numpy().T
            units[name] = Real(S, U, Q.depth_spliced.to_numpy(float), Q.depth_unspliced.to_numpy(float), strata, groups)
            log(name, "n =", len(Q), "strata", strata.max() + 1, "groups", groups.max() + 1)
            means.append(pd.DataFrame({"unit": name, "gene": GENES, "spliced": S.mean(0), "unspliced": U.mean(0)}))
    return units, pd.concat(means)


# ---- simulation ---------------------------------------------------------------------------------------------------------------
def permuted_counts(real: Real, rng):
    """Each gene's (spliced, unspliced) fractions permuted jointly across samples within stratum; integer counts at the sample's depths."""
    n, G = real.s.shape
    idx = np.empty((n, G), int)
    for k in np.unique(real.strata):
        m = np.flatnonzero(real.strata == k)
        for j in range(G):
            idx[m, j] = rng.permutation(m)
    j = np.arange(G)
    return (np.round(real.s[idx, j] / real.ds[idx] * real.ds[:, None]), np.round(real.u[idx, j] / real.du[idx] * real.du[:, None]))


def deltas(kind, n, s, rng):
    """(spliced, unspliced) clock-plane changes (n x 2) and the gene mask of the unspliced layer left unplanted."""
    ax = np.array([np.cos(AXIS), np.sin(AXIS)])
    rot = lambda d, h: d @ np.array([[np.cos(h / HOURS), np.sin(h / HOURS)], [-np.sin(h / HOURS), np.cos(h / HOURS)]])
    skip = np.zeros(len(GENES), bool)
    if kind in LEADS:
        phi = rng.uniform(0, 2 * np.pi, n)
        d = s * np.column_stack([np.cos(phi), np.sin(phi)])
        return d, rot(d, LEADS[kind]), skip
    d = s * rng.normal(0, 1, n)[:, None] * ax
    if kind == "C1axis":
        return d, rot(d, LEADS["C1"]), skip
    if kind == "S0p":
        skip[rng.choice(len(GENES), len(GENES) // 2, replace=False)] = True
    return d, d, skip


def simulate(real: Real, kind, s, rng) -> Sim:
    ps, pu = permuted_counts(real, rng)
    ds_, du_, skip = deltas(kind, len(ps), s, rng)
    Xu = WF.X.copy()
    Xu[skip] = 0.0
    return Sim(thin_clock(ps, WF.X, ds_, rng), thin_clock(pu, Xu, du_, rng), _TOKEN)


def task(t):
    name, si, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    U, s = _UNITS[name], SCALES[si]
    rng = np.random.default_rng([SEED, 7, list(_UNITS).index(name), si, rep])
    rows = []
    for kind in SCEN:
        est = estimates(simulate(U, kind, s, rng), U, rng)
        row = dict(unit=name, s=s, rep=rep, scenario=kind)
        for k, r in est.items():
            row.update(r.as_dict(k + "_"))
        rows.append(row)
    return rows


_UNITS = None


def init(units):
    global _UNITS
    _UNITS = units


# ---- rules and tables ----------------------------------------------------------------------------------------------------------
def rules(R):
    R = R.copy()
    for e in ("split", "matched", "pergene"):
        R[f"{e}_width"] = R[f"{e}_hi"] - R[f"{e}_lo"]
        R[f"{e}_cyc"] = (R[f"{e}_gate_p"] < 0.05) & (R[f"{e}_lo"] > 0) & (R[f"{e}_hi"] < 6)
        R[f"{e}_static"] = (R[f"{e}_gate_p"] < 0.05) & (R[f"{e}_lo"] > -0.5) & (R[f"{e}_hi"] < 0.5)
    R["P532.0"] = R.split_cyc
    R["H532.1"] = R.split_cyc & (R.pergene_delta > 0)
    R["H532.2"] = R.split_static
    return R


def summarise(R):
    rows = []
    for (u, s, sc), g in R.groupby(["unit", "s", "scenario"]):
        r = dict(unit=u, s=s, scenario=sc, n_rep=len(g))
        for rule in ("P532.0", "H532.1", "H532.2"):
            r[f"pass_{rule}"] = g[rule].mean()
        for e in ("split", "matched", "pergene"):
            r[f"{e}_median_est"], r[f"{e}_median_width"] = g[f"{e}_delta"].median(), g[f"{e}_width"].median()
            r[f"{e}_pass_cyc"], r[f"{e}_pass_static"] = g[f"{e}_cyc"].mean(), g[f"{e}_static"].mean()
        rows.append(r)
    return pd.DataFrame(rows)


def decide(P):
    rows = []
    for (u, s), g in P.groupby(["unit", "s"]):
        pr = lambda rule, sc: float(g[g.scenario == sc][f"pass_{rule}"].iloc[0])
        rows.append(dict(unit=u, s=s, rule="P532.0", pass_C1=pr("P532.0", "C1"), decidable=pr("P532.0", "C1") >= 0.8,
                         note="reported; pipeline control on gtex_skin (>= 0.8 at C1)"))
        rows.append(dict(unit=u, s=s, rule="H532.1", pass_C1=pr("H532.1", "C1"), pass_S0=pr("H532.1", "S0"), pass_S0p=pr("H532.1", "S0p"),
                         decidable=pr("H532.1", "C1") >= 0.8 and pr("H532.1", "S0") <= 0.05 and pr("H532.1", "S0p") <= 0.05,
                         note="pass>=0.8 at C1; <=0.05 at S0 and S0'"))
        rows.append(dict(unit=u, s=s, rule="H532.2", pass_S0=pr("H532.2", "S0"), pass_C06=pr("H532.2", "C0.6"),
                         decidable=pr("H532.2", "S0") >= 0.8 and pr("H532.2", "C0.6") <= 0.05, note="pass>=0.8 at S0; <=0.05 at C0.6"))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--check", action="store_true", help="tiny run: outputs go to power/check")
    ap.add_argument("--units", default="ccle_pooled,gtex_skin,fibroblast")
    a = ap.parse_args()
    limit_threads(1)
    out = OUT / "check" if a.check else OUT
    out.mkdir(parents=True, exist_ok=True)
    units, means = load_units()
    units = {k: units[k] for k in a.units.split(",")}
    means.to_csv(out / "gene_means.csv", index=False)
    tasks = [(u, si, r) for u in units for si in range(len(SCALES)) for r in range(a.reps)]
    t0, res = time.time(), []
    with Pool(a.jobs, initializer=init, initargs=(units,)) as pool:
        for i, rows in enumerate(pool.imap_unordered(task, tasks, chunksize=1), 1):
            res.extend(rows)
            if i % 10 == 0 or i == len(tasks):
                log(f"{i}/{len(tasks)} tasks, {time.time() - t0:.0f} s")
    R = rules(pd.DataFrame(res).sort_values(["unit", "s", "scenario", "rep"]))
    R.to_csv(out / "replicates.csv", index=False)
    P = summarise(R)
    P.to_csv(out / "power.csv", index=False)
    decide(P).to_csv(out / "decision.csv", index=False)
    log("done", f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
