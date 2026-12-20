"""A533 power note: planted pre-mRNA lead / static states on the real design of the tumour pseudobulks (settings: "A532 / A533
power-note settings", paper/docs/registered_experiments.md).

BLIND: no statistic is ever computed on the real clock-gene structure of any tumour compartment. The real counts enter only as
per-gene fractions and depths; each clock gene's (spliced, unspliced) log-fraction pair is first permuted jointly across
patients within stratum (destroying the real structure), then a planted signal is added by binomial thinning. The estimator
wrapper `lead_on` accepts only `Sim` objects, which only `simulate` can build (guard below). Nothing real is printed or saved
beyond per-gene means.

Units: ESCA (primary; strata = source x chemistry, GSE160269 + SRP327758 one source) and pooled (cancers with >= 10 patients
with both compartments >= 50 cells). Compartments: cancer, stroma (fibroblast + endothelial counts and depths summed).
Scenarios (per replicate, scale s in {1, 0.5}): cancer under C1 / C0.6 (uniform phase, unspliced rotated forward by 1.27 /
0.61 h), C1axis (descriptive: one phase, signed amplitude ~ N(0,1), unspliced rotated 1.27 h), S0 (one axis at -42 deg,
a ~ N(0,1), both layers identically), S0' (S0 with a random half of the genes planted in the spliced layer only); stroma
under C1. Estimator: `clocksync.lead.pre_mrna_lead`, matched, reps 5, 1,000 permutations, 500 bootstrap resamples (within
stratum = cohort x chemistry, shared by cancer and stroma for the paired difference). Z = one-hot strata, groups = depth-match
strata = strata.

    python a533_power.py [--reps 200] [--jobs 4] [--check]
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(EXP / "A336_two_readouts/scripts"))
import a336_common as C  # noqa: E402
from clocksync import lead as L  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402

DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/scbasecount_a533")
INV = HERE.parents[1] / "output" / "inventory"
OUT = HERE.parents[1] / "output" / "power"
WF = C.WF
GENES = list(WF.genes)
SEED = 533
LEADS = {"C1": 1.27, "C0.6": 0.61}
AXIS = np.deg2rad(-42.0)
SCALES = (1.0, 0.5)
CANCER_SCEN = ("C1", "C0.6", "C1axis", "S0", "S0p")
N_PERM, N_BOOT, REPS = 1000, 500, 5
MIN_PATIENTS = 10
HOURS = 24 / (2 * np.pi)


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- blindness guard -------------------------------------------------------------------------------------------------
_TOKEN = object()


class Sim:
    """Counts produced by `simulate` (permuted clock genes + planted signal). The only input `lead_on` accepts."""
    def __init__(self, spliced, unspliced, token):
        if token is not _TOKEN:
            raise RuntimeError("Sim objects come from simulate() only: no statistic on real clock-gene counts (A533 blindness)")
        self.s, self.u = spliced, unspliced


def lead_on(sim: Sim, real: "Real", boot, rng):
    if not isinstance(sim, Sim):
        raise RuntimeError("blindness guard: lead_on takes simulated counts only")
    return L.pre_mrna_lead(sim.s, sim.u, WF, real.ds, real.du, real.Z, groups=real.strata, strata=real.strata,
                           reps=REPS, n_perm=N_PERM, n_boot=N_BOOT, boot=boot, rng=rng)


# ---- real design (depths, per-gene fractions; never related across genes) ---------------------------------------------------
class Real:
    """One unit x compartment: spliced / unspliced counts (n x 14, waveform order), depths, strata. Only read by `simulate`."""
    def __init__(self, s, u, ds, du, strata, Z):
        self.s, self.u, self.ds, self.du, self.strata, self.Z = s, u, ds, du, strata, Z


def load_units():
    P = pd.read_csv(INV / "patients.csv")
    P = P[P.ok_both & P.cancer.notna() & (P.cancer != "unspecified")].copy()
    P["source"] = P.study.replace({"SRP327758": "GSE160269"})
    P["stratum"] = P.source + "|" + P.chem
    genes = pd.read_parquet(DATA / "genes.parquet")
    gidx = {g: np.flatnonzero(genes.symbol.to_numpy() == g) for g in GENES}
    assert all(len(v) for v in gidx.values())
    cols = {}  # (study, patient, compartment) -> (spliced 14, unspliced 14, depth_s, depth_u), summed for stroma below
    for st in sorted(P.study.unique()):
        T = pd.read_parquet(DATA / f"pseudobulk_{st}.parquet")
        T = T[T.layer.isin(["spliced", "unspliced"]) & T.patient.isin(P[P.study == st].patient.astype(str))]
        T["patient"] = T.patient.astype(str)
        dep = T.groupby(["patient", "compartment", "layer"], observed=True)["count"].sum()
        for (p, c, ly), d in dep.items():
            cols[(st, p, c, ly, "depth")] = float(d)
        for g, ii in gidx.items():
            q = T[T.gene_idx.isin(ii)].groupby(["patient", "compartment", "layer"], observed=True)["count"].sum()
            for (p, c, ly), v in q.items():
                cols[(st, p, c, ly, g)] = float(v)
        log("loaded", st)
    g_ = lambda st, p, comps, ly, key: sum(cols.get((st, p, c, ly, key), 0.0) for c in comps)
    units = {}
    sel = {"ESCA": P[P.cancer == "ESCA"]}
    big = P.groupby("cancer").size()
    pooled = P[P.cancer.isin(big[big >= MIN_PATIENTS].index)]
    sel["pooled"] = pooled
    for name, Q in sel.items():
        Q = Q.sort_values(["stratum", "study", "patient"]).reset_index(drop=True)
        strata = pd.factorize(Q.stratum)[0]
        Z = np.eye(strata.max() + 1)[strata]
        u = {}
        for comp, cs_ in (("cancer", ["cancer"]), ("stroma", ["fibroblast", "endothelial"])):
            S = np.array([[g_(r.study, str(r.patient), cs_, "spliced", g) for g in GENES] for r in Q.itertuples()])
            U = np.array([[g_(r.study, str(r.patient), cs_, "unspliced", g) for g in GENES] for r in Q.itertuples()])
            ds = np.array([g_(r.study, str(r.patient), cs_, "spliced", "depth") for r in Q.itertuples()])
            du = np.array([g_(r.study, str(r.patient), cs_, "unspliced", "depth") for r in Q.itertuples()])
            u[comp] = Real(S, U, ds, du, strata, Z)
        units[name] = u
        log(name, "n =", len(Q), "strata", strata.max() + 1, "cancers", sorted(Q.cancer.unique()))
        # per-gene means only
        for comp in list(u):
            m = pd.DataFrame({"spliced": u[comp].s.mean(0), "unspliced": u[comp].u.mean(0)}, index=GENES)
            m.insert(0, "compartment", comp)
            m.insert(0, "unit", name)
            MEANS.append(m)
    return units


# ---- simulation ---------------------------------------------------------------------------------------------------------------
def permuted_counts(real: Real, rng, idx=None):
    """Each clock gene's (spliced, unspliced) fractions permuted jointly across patients within stratum; integer counts at the
    patient's own depths (A441 `simulate_counts`)."""
    n, G = real.s.shape
    if idx is None:
        idx = np.empty((n, G), int)
        for k in np.unique(real.strata):
            m = np.flatnonzero(real.strata == k)
            for j in range(G):
                idx[m, j] = rng.permutation(m)
    j = np.arange(G)
    ps = np.round(real.s[idx, j] / real.ds[idx] * real.ds[:, None])
    pu = np.round(real.u[idx, j] / real.du[idx] * real.du[:, None])
    return ps, pu


def deltas(kind, n, s, rng):
    """(spliced, unspliced) clock-plane changes (n x 2) and the gene mask of the unspliced layer left unplanted."""
    ax = np.array([np.cos(AXIS), np.sin(AXIS)])
    rot = lambda d, h: d @ np.array([[np.cos(h / HOURS), np.sin(h / HOURS)], [-np.sin(h / HOURS), np.cos(h / HOURS)]])
    skip = np.zeros(len(GENES), bool)
    if kind in LEADS:
        phi = rng.uniform(0, 2 * np.pi, n)
        d = s * np.column_stack([np.cos(phi), np.sin(phi)])
        return d, rot(d, LEADS[kind]), skip
    a = rng.normal(0, 1, n)
    if kind == "C1axis":
        d = s * a[:, None] * ax
        return d, rot(d, LEADS["C1"]), skip
    d = s * a[:, None] * ax
    if kind == "S0p":
        skip[rng.choice(len(GENES), len(GENES) // 2, replace=False)] = True
    return d, d, skip


def simulate(real: Real, kind, s, rng, idx=None) -> Sim:
    ps, pu = permuted_counts(real, rng, idx)
    ds_, du_, skip = deltas(kind, len(ps), s, rng)
    Xu = WF.X.copy()
    Xu[skip] = 0.0
    return Sim(thin_clock(ps, WF.X, ds_, rng), thin_clock(pu, Xu, du_, rng), _TOKEN)


def pair_diff(a, b):
    est = float(L.wrap_hours(a.delta - b.delta))
    d = L.wrap_hours(a.draws - b.draws)
    lo, hi = L.circular_interval(est, d)
    return est, lo, hi


def task(t):
    name, si, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    U = _UNITS[name]
    s = SCALES[si]
    ui = list(_UNITS).index(name)
    rng = np.random.default_rng([SEED, 7, ui, si, rep])
    n = len(U["cancer"].ds)
    boot = L.bootstrap(U["cancer"].strata, rng, N_BOOT)  # shared by cancer and stroma
    rows = []
    sim_st = simulate(U["stroma"], "C1", s, rng)
    st = lead_on(sim_st, U["stroma"], boot, rng)
    rows.append(dict(unit=name, s=s, rep=rep, compartment="stroma", scenario="C1", **st.as_dict(), diff_est=np.nan, diff_lo=np.nan,
                     diff_hi=np.nan))
    for kind in CANCER_SCEN:
        sim = simulate(U["cancer"], kind, s, rng)
        r = lead_on(sim, U["cancer"], boot, rng)
        de, dl, dh = pair_diff(r, st)
        rows.append(dict(unit=name, s=s, rep=rep, compartment="cancer", scenario=kind, **r.as_dict(), diff_est=de, diff_lo=dl,
                         diff_hi=dh))
    return rows


_UNITS = None
MEANS = []


def init(units):
    global _UNITS
    _UNITS = units


# ---- rules and tables -------------------------------------------------------------------------------------------------------------
def rules(R):
    inside = (R.lo > 0) & (R.hi < 6)
    R = R.copy()
    R["pass_cycling"] = (R.gate_p < 0.05) & inside  # P533.0 (stroma), H533.1 (cancer)
    eq = (R.lo > -0.5) & (R.hi < 0.5)
    R["pass_static"] = eq & (R.diff_hi < 0)  # H533.2 (cancer interval inside +-0.5 h and paired difference below 0)
    R["pass_static_gate"] = R.pass_static & (R.gate_p < 0.05)  # variant with the A532 gate
    R["width"] = R.hi - R.lo
    return R


def summarise(R):
    rows = []
    for (u, s, comp, sc), g in R.groupby(["unit", "s", "compartment", "scenario"]):
        base = dict(unit=u, s=s, compartment=comp, scenario=sc, n_rep=len(g), median_lead=g.delta.median(),
                    median_width=g.width.median(), median_gate_p=g.gate_p.median(), median_diff=g.diff_est.median())
        for rule in ("pass_cycling", "pass_static", "pass_static_gate"):
            if rule != "pass_cycling" and comp == "stroma":
                continue
            rows.append(dict(base, rule={"pass_cycling": "P533.0" if comp == "stroma" else "H533.1", "pass_static": "H533.2",
                                         "pass_static_gate": "H533.2+gate"}[rule], pass_rate=g[rule].mean()))
    return pd.DataFrame(rows)


def decide(P):
    rows = []
    for (u, s), g in P.groupby(["unit", "s"]):
        pr = lambda rule, comp, sc: float(g[(g.rule == rule) & (g.compartment == comp) & (g.scenario == sc)].pass_rate.iloc[0])
        a = dict(C1=pr("H533.1", "cancer", "C1"), S0=pr("H533.1", "cancer", "S0"), S0p=pr("H533.1", "cancer", "S0p"))
        rows.append(dict(unit=u, s=s, rule="P533.0", stroma_C1_pass=pr("P533.0", "stroma", "C1"), decidable=np.nan,
                         note="reported"))
        rows.append(dict(unit=u, s=s, rule="H533.1", pass_C1=a["C1"], pass_S0=a["S0"], pass_S0p=a["S0p"],
                         decidable=bool(a["C1"] >= 0.8 and a["S0"] <= 0.05 and a["S0p"] <= 0.05),
                         note="pass>=0.8 at C1; <=0.05 at S0 and S0'"))
        for variant in ("H533.2", "H533.2+gate"):
            b = dict(S0=pr(variant, "cancer", "S0"), C06=pr(variant, "cancer", "C0.6"))
            rows.append(dict(unit=u, s=s, rule=variant, pass_S0=b["S0"], pass_C06=b["C06"],
                             decidable=bool(b["S0"] >= 0.8 and b["C06"] <= 0.05), note="pass>=0.8 at S0; <=0.05 at C0.6"))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--check", action="store_true", help="quick code check: outputs go to power/check")
    a = ap.parse_args()
    limit_threads(1)
    out = OUT / "check" if a.check else OUT
    out.mkdir(parents=True, exist_ok=True)
    units = load_units()
    means = pd.concat(MEANS)
    means.to_csv(out / "gene_means.csv")
    tasks = [(u, si, r) for u in units for si in range(len(SCALES)) for r in range(a.reps)]
    t0 = time.time()
    res = []
    with Pool(a.jobs, initializer=init, initargs=(units,)) as pool:
        for i, rows in enumerate(pool.imap_unordered(task, tasks, chunksize=1), 1):
            res.extend(rows)
            if i % 20 == 0 or i == len(tasks):
                log(f"{i}/{len(tasks)} tasks, {time.time() - t0:.0f} s")
    R = rules(pd.DataFrame(res).sort_values(["unit", "s", "compartment", "scenario", "rep"]))
    R.to_csv(out / "replicates.csv", index=False)
    P = summarise(R)
    P.to_csv(out / "power.csv", index=False)
    decide(P).to_csv(out / "decision.csv", index=False)
    log("done", f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
