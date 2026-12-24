"""A589 (registered in paper/docs/registered_experiments.md): is the brain's clock quieter between persons in Alzheimer's disease?

    python a589.py --jobs 8      # ../output/{cohorts,pooled,braak,gtex}.csv; aggregates only
"""
import argparse
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402

import a582 as A  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_BOOT, MIN_AGE = 589, 200, 1000, 60
# bundle: (extra covariates, role)
COHORTS = {"brain_ad_gse132903": ([], "pool"), "brain_ad_gse125583": ([], "pool"), "brain_ad_gse84422": (["ph", "pmi_minutes"], "pool"), "brain_ad_gse118553": ([], "pool"),
           "brain_ad_gse15222": ([], "descriptive"), "brain_ad_gse48350": ([], "descriptive"), "brain_ad_gse5281": ([], "descriptive"), "brain_ad_gse95587": (["rin", "pmi"], "descriptive"),
           "brain_hbtrc_gse44772": ([], "seen"), "brain_pfc_gse33000": ([], "seen")}


def overlap_weights(D: pd.DataFrame, case) -> np.ndarray:
    """1 - e for cases, e for controls, e = P(case | covariates): the weighted arms have equal means of every covariate."""
    D = D.astype(float)
    D = D.fillna(D.mean())
    D = D.loc[:, D.std() > 0]
    if not D.shape[1]:
        return np.ones(len(case))
    Z = ((D - D.mean()) / D.std()).to_numpy()
    e = LogisticRegression(C=1e3, max_iter=1000).fit(Z, case).predict_proba(Z)[:, 1]
    return np.where(case, 1 - e, e)


def terms(X: C.Expression, labels, axes, seed):
    """Per sample: shared-variance term of the clock (column 0) and of its companions."""
    clock = C.restrict(C.CLOCK, X.level.index)
    Z = X.without_axes(axes, exclude=clock.genes, labels=labels)
    return np.array([C._set_terms(Z, w, labels)[1] for w in (clock, *C.matched_programmes(X, clock, N_SETS, seed))]).T


def compare(Q: list, persons: pd.Index, case: np.ndarray, w: np.ndarray, rng) -> dict:
    """Q: per region (person index of every sample, terms). Ratio of the mean S_x (over regions) of cases and controls."""
    def level(W):                                              # W: replicates x persons -> replicates x columns, per arm
        out = []
        for arm in (True, False):
            S = 0
            for who, q in Q:
                v = W[:, who] * (case[who] == arm)
                S = S + (v @ q) / v.sum(1, keepdims=True)
            out.append(S / len(Q))
        return out
    a, b = level(w[None])
    B = np.zeros((N_BOOT, len(persons)))
    for arm in (True, False):
        k = np.flatnonzero(case == arm)
        B[:, k] = rng.multinomial(len(k), np.ones(len(k)) / len(k), size=N_BOOT)
    ba, bb = level(B * w)
    with np.errstate(invalid="ignore", divide="ignore"):
        lr = np.log(ba[:, 0] / bb[:, 0])
    pooled = (a[0, 0] + b[0, 0]) / 2
    change = (a[0] - b[0]) / pooled                            # clock and companions, on the clock's scale
    lo, hi = np.nanquantile(lr, [.025, .975])
    return dict(n_case=int(case.sum()), n_control=int((~case).sum()), regions=len(Q), S_case=a[0, 0], S_control=b[0, 0], ratio=a[0, 0] / b[0, 0], lo=np.exp(lo), hi=np.exp(hi),
                log_ratio=np.log(a[0, 0] / b[0, 0]), se=float((np.nanquantile(lr, .84) - np.nanquantile(lr, .16)) / 2), change=change[0],
                companion_median=float(np.median(change[1:])), companion_q05=float(np.quantile(change[1:], .05)), p_companion=float((1 + (change[1:] <= change[0]).sum()) / len(change))), change


def cohort(task):
    i, bundle, axes = task
    limit_threads(1)
    warnings.filterwarnings("ignore")
    extra, role = COHORTS[bundle]
    m = pd.read_csv(ROOT / bundle / "meta.csv", low_memory=False, dtype={"sample": str, "person": str})
    if bundle == "brain_pfc_gse33000":
        m = m[m.condition.isin(["Alzheimer's disease", "non-demented"])]
    m = m[m.arm.isin(["case", "control"])].reset_index(drop=True)
    age = pd.to_numeric(m.age, errors="coerce")
    m = m[~(age < MIN_AGE)].reset_index(drop=True)
    D = pd.concat([A.covariates(m), m[[c for c in extra if c in m]].apply(pd.to_numeric, errors="coerce")], axis=1)
    if bundle == "brain_ad_gse15222":
        D = D.drop(columns="age", errors="ignore")             # given for cases only
    persons = pd.Index(sorted(m.person.unique()))
    one = m.assign(**{f"_{c}": D[c] for c in D}).groupby("person")[[f"_{c}" for c in D]].mean().reindex(persons)
    case = m.groupby("person").arm.first().reindex(persons).eq("case").to_numpy()
    w = overlap_weights(one, case) if D.shape[1] else np.ones(len(persons))
    Q, sev = [], []
    for j, (t, k) in enumerate(m.groupby("tissue").groups.items()):
        k = np.asarray(k)
        lab = (m.arm[k] == "case").to_numpy()
        if min(lab.sum(), (~lab).sum()) < 8:
            continue
        design = D.loc[k]
        if "batch" in m and bundle in ("brain_hbtrc_gse44772",):
            design = pd.concat([design, pd.get_dummies(m.batch[k], drop_first=True).astype(float)], axis=1)
        X = A.expression(bundle, m["sample"][k]).adjusted(design)
        q = terms(X, lab.astype(int), min(axes, len(k) // 8), [SEED, i, j])
        Q.append((persons.get_indexer(m.person[k]), q))
        sev.append(pd.DataFrame(dict(person=m.person[k].to_numpy(), q=q[:, 0], braak=pd.to_numeric(m.severity[k], errors="coerce").to_numpy() if "severity" in m else np.nan)))
    out, change = compare(Q, persons, case, w, np.random.default_rng([SEED, i, 99]))
    row = dict(cohort=bundle, role=role, axes=axes, **out)
    unw, _ = compare([(a, b[:, :1].repeat(2, 1)) for a, b in Q], persons, case, np.ones(len(persons)), np.random.default_rng([SEED, i, 99]))
    row |= dict(ratio_unweighted=unw["ratio"], lo_unweighted=unw["lo"], hi_unweighted=unw["hi"], eff_case=float(w[case].sum() ** 2 / (w[case] ** 2).sum()), eff_control=float(w[~case].sum() ** 2 / (w[~case] ** 2).sum()))
    br = None
    if bundle in ("brain_ad_gse125583", "brain_ad_gse84422"):       # H589.3: person-level slope of S_x on Braak stage, age and sex held
        s = pd.concat(sev).groupby("person").mean().dropna().join(one)
        Z = np.c_[np.ones(len(s)), s.braak, s[[c for c in one]].fillna(s[[c for c in one]].mean())]
        rng = np.random.default_rng([SEED, i, 7])
        f = lambda k: np.linalg.lstsq(Z[k], s.q.to_numpy()[k], rcond=None)[0][1] / s.q.mean()   # noqa: E731
        b = [f(rng.integers(0, len(s), len(s))) for _ in range(N_BOOT)]
        v = f(np.arange(len(s)))
        br = dict(cohort=bundle, axes=axes, persons=len(s), slope_per_stage=v, lo=np.quantile(b, .025), hi=np.quantile(b, .975), p_down=float(np.mean(np.array(b) >= 0)))
    print(bundle, "axes", axes, {k: round(v, 2) if isinstance(v, float) else v for k, v in row.items() if k in ("n_case", "n_control", "regions", "ratio", "lo", "hi", "p_companion", "ratio_unweighted")}, flush=True)
    return row, change, br


def gtex_brain(axes):
    """H589.5: brain clock variance by manner of death (aggregates only)."""
    from common import gtex
    warnings.filterwarnings("ignore")
    pb, don = gtex.load(hardy=(0, 1, 2, 3, 4), genes="all", require_tod=False, min_donors=60)
    pb = pb[pb.compartment.str.startswith("Brain")]
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes, rows = list(cols[~cols.duplicated(keep=False)]), []
    group = {0: "intensive care", 1: "sudden", 2: "sudden", 3: "slow", 4: "slow"}
    for g in ("slow", "intensive care"):
        who = don[don.hardy.map(group).isin([g, "sudden"])]
        persons = pd.Index(sorted(set(who.index) & set(pb.donor)))
        case = don.hardy.loc[persons].map(group).eq(g).to_numpy()
        w, Q = overlap_weights(don.loc[persons, ["age", "male"]], case), []
        for j, (t, r) in enumerate(pb[pb.donor.isin(persons)].groupby("compartment")):
            r = r.set_index("donor")
            lab = case[persons.get_indexer(r.index)]
            if min(lab.sum(), (~lab).sum()) < 8:
                continue
            X = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(don.loc[r.index, ["age", "male", "ischaemic_h"]])
            Q.append((persons.get_indexer(r.index), terms(X, lab.astype(int), min(axes, len(r) // 8), [SEED, 50, j])))
        o, _ = compare(Q, persons, case, w, np.random.default_rng([SEED, 51]))
        rows.append(dict(contrast=f"{g} against sudden deaths", axes=axes, **o))
        print("GTEx brain", rows[-1]["contrast"], "axes", axes, {k: round(v, 2) for k, v in o.items() if isinstance(v, float)}, flush=True)
    return rows


def main(a):
    tasks = [(i, b, k) for k in (0, 10) for i, b in enumerate(COHORTS)]
    with Pool(a.jobs) as pool:
        R = pool.map(cohort, tasks, chunksize=1)
    T = pd.DataFrame([r[0] for r in R])
    T.to_csv(OUT / "cohorts.csv", index=False)
    pd.DataFrame([r[2] for r in R if r[2]]).to_csv(OUT / "braak.csv", index=False)
    rows = []
    for axes in (0, 10):
        for role in ("pool", "seen"):
            k = np.flatnonzero((T.role == role) & (T["axes"] == axes) & np.isfinite(T.log_ratio))
            m, se, tau, phet, w = A.random_effects(T.log_ratio.to_numpy()[k], T.se.to_numpy()[k])
            ch = (w[:, None] * np.array([R[j][1] for j in k])).sum(0)
            rows.append(dict(set=role, axes=axes, cohorts=len(k), cases=int(T.n_case[k].sum()), controls=int(T.n_control[k].sum()), ratio=np.exp(m), lo=np.exp(m - 1.96 * se), hi=np.exp(m + 1.96 * se), p_down=float(stats.norm.cdf(m / se)),
                             p_het=phet, smallest_detectable_ratio=np.exp(-2.49 * se), change=ch[0], companion_median=np.median(ch[1:]), companion_q05=np.quantile(ch[1:], .05), p_companion=float((1 + (ch[1:] <= ch[0]).sum()) / len(ch))))
    P = pd.DataFrame(rows)
    P.to_csv(OUT / "pooled.csv", index=False)
    G = pd.DataFrame(gtex_brain(0) + gtex_brain(10))
    G.to_csv(OUT / "gtex.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40)
    print(T.round(2).to_string(index=False), "\n\n", P.round(3).to_string(index=False), "\n\n", pd.read_csv(OUT / "braak.csv").round(3).to_string(index=False), "\n\n", G.round(2).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    limit_threads(4)
    main(a)
