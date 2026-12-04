"""A463b stage A: how much of the fitted own noise psi on real data is off-plane gene-level variation (gate for stage B).

    a463b.py --stage A --part gtex|a412|a164|sc|gate [--jobs 4] [--n-sets 100] [--check]

Each part runs in its own process (the A412 and A164 code import different modules named `_shared`).

Per compartment: tau2 (`clocksync.plane.gene_noise`, extra-Poisson variance of the off-plane residual, log scale, per
gene), plane_noise = tau2 tr(L L') / 2 (the per-axis clock-plane variance it adds to psi under the shipped Poisson-only V)
and the gene-noise share g = plane_noise / psi (capped at 1), psi from the published design's own fit (E0).
  gtex    A1 + A2: the 27 peripheral tissues of A104 / A294b (fast deaths, every tissue an anchor, `A104.per_tissue`);
          tau2 of the 100 A294b expression-matched sets (same seed, same construction) per tissue.
  a412    A1: the A412 matched design (fast / ventilated, 12 body tissues, hosts as `a412.restrict`, psi `on_host` per arm).
  a164    A1: the A164 primary designs (t2d, obese; cases / matched controls per cohort; hosts `_hosts` on the A164
          anchors, psi `on_host` per group).
  sc      A3: the A447 tumour compartments per cancer (one dataset per target, `a453.t_dsets`) and the healthy-atlas
          organs of A453 (`a453.h_dataset`); psi from `Dataset.fit(n_boot=0, gate=False)`.
  gate    the registered gate per claim, from the three tables.
`--check`: clock-gene counts scrambled across pseudobulks within compartment before anything is fitted (code check, no
real value). Outputs (aggregates only; GTEx controlled access: no donor rows): output/stageA_{gtex,a412,a164,sc,gate}.csv.
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import clocksync as cs  # noqa: E402
import clocksync.paired  # noqa: E402,F401
from clocksync._core import host as A  # noqa: E402
from clocksync._core.plane import gene_noise  # noqa: E402
from clocksync._core.study import Study  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parent / "output"
META = ["donor", "compartment", "depth"]
G_MIN, G_DIFF, RATIO = 0.2, 0.15, (0.67, 1.5)  # registered gate


def say(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def _module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def scramble(pb: pd.DataFrame, genes, seed: int) -> pd.DataFrame:
    """Code check: each gene's counts permuted across the pseudobulks of a compartment (rates broken, depths kept)."""
    rng = np.random.default_rng(seed)
    pb = pb.reset_index(drop=True)
    X = pb[list(genes)].to_numpy(float).copy()
    for _, i in pb.groupby("compartment").indices.items():
        X[i] = np.take_along_axis(X[i], np.argsort(rng.random((len(i), X.shape[1])), axis=0), axis=0)
    pb[list(genes)] = X
    return pb


def plane_noise(t2: float, L: np.ndarray) -> float:
    return t2 * float(np.trace(L @ L.T)) / 2.0


def share(pn, psi):
    return float(np.clip(pn / psi, 0, 1)) if np.isfinite(pn) and psi > 0 else np.nan


# ---- A1 + A2: GTEx 27 peripheral tissues ------------------------------------------------------------------------------------
def _set_tau2(pb, w):
    limit_threads(1)
    st = Study(pb[META + list(w.genes)].rename(columns={"donor": "resection"}), w, ref=str(pb.compartment.iloc[0]))
    return st.gene_noise


def part_gtex(a):
    A294 = _module("score_a294", EXP / "A294_floor/scripts/score_a294.py")
    A104 = A294.A104
    pb = A294.load()
    wf = cs.gtex()
    genes = [c for c in pb.columns if c not in META]
    x = pb[genes].to_numpy(np.float32)
    lm = pd.Series(np.log((x / pb.depth.to_numpy(float)[:, None]).mean(0) + 1e-12), index=genes)[x.mean(0) >= 1]
    del x
    n = 3 if a.check else a.n_sets
    sets = cs.paired.pseudo_waveforms(lm, n, np.random.default_rng([A294.SEED, 1]), wf, kind="matched")  # as A294b
    keep = sorted(set(wf.genes) | {g for w in sets for g in w.genes})
    pb = pb[META + keep]
    if a.check:
        pb = scramble(pb, keep, 4631)
    say(f"gtex: {pb.compartment.nunique()} tissues, {pb.donor.nunique()} donors, {len(sets)} matched sets")
    comps = sorted(pb.compartment.unique())
    ds = cs.Dataset(pb[META + list(wf.genes)], anchors=comps, name="a463b_gtex")
    pt = A104.per_tissue(ds)
    gn = ds.gene_noise()
    say("gtex: clock fit done")
    ms = Parallel(n_jobs=a.jobs)(delayed(_set_tau2)(pb, w) for w in sets)
    M = pd.DataFrame(ms)
    dep = ds.table.groupby("compartment").depth.median()
    rows = []
    for k in comps:
        rows.append(dict(tissue=k, n=int(pt.loc[k, "n"]), median_depth=float(dep[k]), tau2=gn.loc[k, "tau2"],
                         plane_noise=gn.loc[k, "plane_noise"], psi=float(pt.loc[k, "psi"]),
                         g=share(gn.loc[k, "plane_noise"], float(pt.loc[k, "psi"])), coupling=float(pt.loc[k, "coupling"]),
                         tau2_matched_median=float(M[k].median()), n_sets=int(M[k].notna().sum())))
    t = pd.DataFrame(rows)
    t["tau2_ratio"] = t.tau2 / t.tau2_matched_median
    return t


# ---- A1: group splits (A412 arms, A164 cases / controls) ---------------------------------------------------------------------
def _group_rows(st, d, Hs, k, groups, **lab):
    rows = []
    i0 = st.compartment == k
    for g, ids in groups.items():
        ids = np.intersect1d(ids, Hs[k].resections) if Hs.get(k) is not None else np.array([])
        i = i0 & np.isin(st.resection, ids)
        if i.sum() < 5:
            continue
        e = A.on_host(d, k, Hs[k], ids)
        t2 = gene_noise(st.counts[i], st.depth[i], st.L[k], st.waveform, st.group[i])
        pn = plane_noise(t2, st.L[k])
        rows.append(dict(**lab, tissue=k, group=g, n=int(i.sum()), median_depth=float(np.median(st.depth[i])), tau2=t2,
                         plane_noise=pn, psi=float(e["psi"]), g=share(pn, float(e["psi"]))))
    return rows


def part_a412(a):
    sys.path.insert(0, str(EXP / "A412_icu_own_noise/scripts"))
    import a412
    rows = []
    pb, _, anc, designs, _ = a412.setup()
    if a.check:
        pb = scramble(pb, list(a412.WF.genes), 4632)
    ds = a412.dataset(pb, anc, name="a463b_a412")
    grp = designs["matched"]
    d, Hs = a412.restrict(ds, anc, np.union1d(grp["fast"], grp["ventilated"]))
    for k in a412.H.BODY:
        if k in Hs and Hs[k] is not None:
            rows += _group_rows(ds.study, d, Hs, k, grp, claim="A412", design="matched", cohort="pooled")
    return pd.DataFrame(rows)


def part_a164(a):
    rows = []
    C = _module("compute_a164", EXP / "A164_gtex_metabolic_matched/scripts/compute_a164.py")
    ph = C.K.protected()
    for c, h in C.COH.items():
        pbc, don = C.K.cohort(h, subsample=None, seed=0)
        pbc = pbc[pbc.compartment.isin(set(C.S.TISSUES) | set(C.TISS))].reset_index(drop=True)
        if a.check:
            pbc = scramble(pbc, list(cs.gtex().genes), 4633)
        q = don[["hardy", "male", "ischaemic_h"]].join(ph[["age", "bmi", "t2d", "steroid"]]).dropna(subset=["age", "ischaemic_h"])
        td = {t: set(pbc.donor[pbc.compartment == t]) for t in C.TISS}
        anchors = [x for x in C.S.TISSUES if x in set(pbc.compartment)]
        dsc = cs.Dataset(pbc, anchors=anchors, name=f"a463b_a164_{c}")
        Hs = A._hosts(dsc.data, anchors, [t for t in C.TISS if t in set(pbc.compartment)])
        for dsg in C.PRIMARY:
            plan, _, _ = C.plan_of(q, td, dsg, 10)
            for t, sets in plan.items():
                lab = C.labels(sets)
                g2 = {"case": lab.index[lab == "case"].to_numpy(str), "control": lab.index[lab == "control"].to_numpy(str)}
                rows += _group_rows(dsc.study, dsc.data, Hs, t, g2, claim="A164", design=dsg, cohort=c)
        say(f"a164: {c} done")
    return pd.DataFrame(rows)


# ---- A3: single cell (A447 tumour compartments, A453 healthy organs) ---------------------------------------------------------
def _sc_rows(ds, comps, **lab):
    tab = ds.fit(n_boot=0, gate=False, targets=comps).table
    gn = ds.gene_noise()
    dep = ds.table.groupby("compartment").depth.median()
    return [dict(**lab, compartment=k, n=int(tab.loc[k, "n"]), median_depth=float(dep[k]), tau2=gn.loc[k, "tau2"],
                 plane_noise=gn.loc[k, "plane_noise"], psi=float(tab.loc[k, "psi"]), coupling=float(tab.loc[k, "coupling"]),
                 g=share(gn.loc[k, "plane_noise"], float(tab.loc[k, "psi"]))) for k in comps if k in tab.index]


def _sc_task(fit, check):
    import a453
    limit_threads(1)
    warnings.filterwarnings("ignore")
    try:
        if fit["kind"] == "healthy":
            ds = a453.h_dataset(fit["unit"], a453.BASE, scramble=check)
            fam = a453.h_family(ds, fit["unit"])
            return [dict(r, family=fam.get(r["compartment"])) for r in
                    _sc_rows(ds, ds.compartments, kind="healthy", unit=fit["unit"])]
        out = []
        for comp, ds in a453.t_dsets(fit["unit"], a453.BASE).items():
            out += [dict(r, family=a453.TUM_FAM.get(comp)) for r in _sc_rows(ds, [comp], kind="tumour", unit=fit["unit"])]
        return out
    except Exception as e:  # noqa: BLE001
        return [dict(kind=fit["kind"], unit=fit["unit"], error=f"{type(e).__name__}: {e}"[:200])]


def _sc_star(args):
    return _sc_task(*args)


def part_sc(a):
    import multiprocessing as mp
    sys.path.insert(0, str(EXP / "A401_cancer_timekeeping/scripts"))
    import a453
    a453._init()
    a453._S.update(a453.load_state(check=a.check))
    say("sc: state loaded")
    with mp.get_context("fork").Pool(a.jobs) as pool:  # workers inherit a453._S (as a453.run_pool)
        res = pool.map(_sc_star, [(f, a.check) for f in a453.FITS], chunksize=1)
    return pd.DataFrame([r for x in res for r in x])


# ---- gate ----------------------------------------------------------------------------------------------------------------
def part_gate(tag):
    T = {p: pd.read_csv(OUT / f"stageA_{p}{tag}.csv") for p in ("gtex", "sc")}
    T["groups"] = pd.concat([pd.read_csv(OUT / f"stageA_{p}{tag}.csv") for p in ("a412", "a164")], ignore_index=True)
    rows = []

    def add(claim, stat, value, rule, enters):
        rows.append(dict(claim=claim, statistic=stat, value=value, rule=rule, enters_B=bool(enters)))

    gt = T["gtex"]
    mg, mr = gt.g.median(), gt.tau2_ratio.median()
    for claim in ("B1 A294b departure", "B2 A104 / A291 loudness-coupling"):
        add(claim, "median g (27 tissues)", mg, f">= {G_MIN}", mg >= G_MIN)
        add(claim, "median tau2 clock / matched", mr, f"outside {RATIO}", not RATIO[0] <= mr <= RATIO[1])
    sc = T["sc"]
    sc = sc[sc.get("error").isna()] if "error" in sc else sc
    tum = sc[sc.kind == "tumour"]
    by = tum.groupby("family").g.median()
    med = tum.g.median()
    can = tum[tum.compartment.str.endswith(":malignant")].g.median()
    fib = tum[tum.compartment.str.endswith(":fibroblast")].g.median()
    add("B3 A440 / A447 tumour compartments", "median g (all tumour compartments)", med, f">= {G_MIN}", med >= G_MIN)
    add("B3 A440 / A447 tumour compartments", "median g cancer cells - fibroblasts", can - fib, f"|.| >= {G_DIFF}",
        abs(can - fib) >= G_DIFF)
    add("B3 A440 / A447 tumour compartments", "range of family medians of g", by.max() - by.min(), f">= {G_DIFF}",
        by.max() - by.min() >= G_DIFF)
    hp = sc[(sc.kind == "healthy") & (sc.family == "par")].g.median()
    add("B4 A453 parenchyma -> cancer cells", "median g cancer cells - healthy parenchyma", can - hp, f"|.| >= {G_DIFF}",
        abs(can - hp) >= G_DIFF)
    add("B4 A453 parenchyma -> cancer cells", "median g cancer cells", can, f">= {G_MIN}", can >= G_MIN)
    add("B5 A388 / A423 cancer cells", "median g cancer cells", can, f">= {G_MIN}", can >= G_MIN)
    gr = T["groups"]
    for (claim, design), x in gr.groupby(["claim", "design"]):
        p = x.pivot_table(index=["cohort", "tissue"], columns="group", values="g")
        a_, b_ = ("fast", "ventilated") if claim == "A412" else ("control", "case")
        dlt = (p[b_] - p[a_]).median()
        add(f"{claim} {design} (matched contrast)", f"median g {b_} - {a_}", dlt, f"|.| >= {G_DIFF}", abs(dlt) >= G_DIFF)
    gate = pd.DataFrame(rows)
    gate.to_csv(OUT / f"stageA_gate{tag}.csv", index=False)
    return gate


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["A"], required=True)
    ap.add_argument("--part", choices=["gtex", "a412", "a164", "sc", "gate"], required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--n-sets", type=int, default=100)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    limit_threads(1 if a.jobs > 1 else 4)
    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "_check" if a.check else ""
    p = a.part
    say(f"part {p} start")
    t = part_gate(tag) if p == "gate" else {"gtex": part_gtex, "a412": part_a412, "a164": part_a164, "sc": part_sc}[p](a)
    if p != "gate":
        t.to_csv(OUT / f"stageA_{p}{tag}.csv", index=False)
    say(f"part {p} done: {len(t)} rows")
    if a.check or p == "gate":
        print(t.round(3).to_string(), flush=True)


if __name__ == "__main__":
    main()
