"""Gap 1, step 1 (descriptive; ledger_gaps_2026-11-30.md): RIN (and, for the A373 designs, T2D) balance of the matched
case / control sets behind the chronic-disease and age loudness / coupling contrasts. Reads covariates only; no clock
statistic of any kind is computed.

Matched sets are not stored (the stage outputs hold counts only), so each design's own blind matching is re-run with its
registered rule and no seed (all matchings are deterministic): A164 `plan_of`; A231 / A373 (parts 1-3) `matched_label.make_plan`
with `compute_a231.DESIGN`; A233 and A382 `make_plan` with `compute_a233.design_of` / `a382.design`; A379 / A380 / A381 the donor
level `match_ratio` of `a379.matched_sets` / `a380_a381.metabolic_sets` on the donor table of the 12 A109 tissues.
Counts are checked against the stored matching.csv / power.csv.

SMD = (mean_case - mean_control) / sqrt((var_case + var_control) / 2). Pairs and strata are not weighted by the designs
(controls enter once, without replacement), and neither are the SMDs. Donor level: median RIN (SMRIN) over the donor's samples in
the tissues where the donor is in a matched set of the design (A379-A381: the 12 body tissues with a sample); donors are the
union over eligible tissues. Tissue level: SMD per tissue, then median and max |SMD| over tissues (tissue of the max).
A373 part 3: the A231 plans restricted to the tissues of out_tissues.csv (Whole Blood dropped).
Controlled access: aggregates only; no donor identifier is written.

    python rin_balance.py
"""
import sys
import warnings
from collections import defaultdict
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
OUT = HERE.parents[1] / "output"
for d in ("A231_age_coupling", "A233_chronic_conditions", "A373_age_loudness", "A382_disease_loudness",
          "A379_disease_arrangement", "A380_disease_hours", "A164_gtex_metabolic_matched"):
    sys.path.insert(0, str(EXP / d / "scripts"))
warnings.simplefilter("ignore")

import compute_a231 as C231  # noqa: E402
import compute_a233 as C233  # noqa: E402
import a382  # noqa: E402
import a379 as D379  # noqa: E402
import a380_a381 as D380  # noqa: E402
import matched_label as ML  # noqa: E402
from common import gtex  # noqa: E402
from common.paths import GTEX_PHENOTYPES  # noqa: E402

A164 = ML.A
ATTRIBUTES = GTEX_PHENOTYPES / "phs000424.v8.pht002743.v8.p2.c1.GTEx_Sample_Attributes.GRU.txt"
FLAG = 0.1


def rin_table() -> pd.Series:
    """SMRIN of the first sample of each (donor, tissue), as `gtex.load` keeps it."""
    import anndata as ad
    a = ad.read_h5ad(gtex.LABELLED, backed="r")
    try:
        o = pd.DataFrame({"donor": a.obs.subject.astype(str).to_numpy(), "tissue": a.obs.tissue.astype(str).to_numpy(),
                          "SAMPID": a.obs_names.astype(str)})
    finally:
        a.file.close()
    o = o.drop_duplicates(["donor", "tissue"])
    att = pd.read_csv(ATTRIBUTES, sep="\t", comment="#", low_memory=False, usecols=["SAMPID", "SMRIN"])
    o = o.merge(att, on="SAMPID", how="left")
    return o.set_index(["donor", "tissue"]).SMRIN.astype(float)


def smd(a, b):
    return A164.smd(a, b)


def summarise(design, contrast, cohort, tsets, rin, q, variables=("rin",)):
    """tsets: {tissue: (case donors, control donors)} -> rows (donor level, tissue level) for RIN (and T2D)."""
    rows = []
    cases, ctrls = defaultdict(set), defaultdict(set)
    for t, (c, k) in tsets.items():
        for d in c:
            cases[d].add(t)
        for d in k:
            ctrls[d].add(t)
    base = dict(design=design, contrast=contrast, cohort=cohort, n_tissues=len(tsets))
    for var in variables:
        if var == "rin":
            val = lambda d, t=None: rin.get((d, t), np.nan) if t else float(np.nanmedian([rin.get((d, x), np.nan) for x in (cases | ctrls)[d]]))  # noqa: E731
        else:
            val = lambda d, t=None: q.t2d.get(d, np.nan)  # noqa: E731
        merged = {**cases, **{d: ctrls[d] for d in ctrls}}
        cv = np.array([val(d) if var != "rin" else float(np.nanmedian([rin.get((d, x), np.nan) for x in cases[d]]))
                       for d in cases])
        kv = np.array([val(d) if var != "rin" else float(np.nanmedian([rin.get((d, x), np.nan) for x in ctrls[d]]))
                       for d in ctrls])
        rows.append(dict(base, variable=var, level="donor", n_case=len(cases), n_control=len(ctrls), smd=smd(cv, kv),
                         n_case_rin_missing=int(np.isnan(cv).sum()) if var == "rin" else 0))
        per = {}
        for t, (c, k) in tsets.items():
            f = (lambda d: rin.get((d, t), np.nan)) if var == "rin" else (lambda d: q.t2d.get(d, np.nan))
            per[t] = smd([f(d) for d in c], [f(d) for d in k])
        s = pd.Series(per).dropna()
        a = s.abs()
        rows.append(dict(base, variable=var, level="tissue", n_case=int(np.median([len(c) for c, _ in tsets.values()])),
                         n_control=int(np.median([len(k) for _, k in tsets.values()])), smd=float(s.median()) if len(s) else np.nan,
                         median_abs_smd=float(a.median()) if len(a) else np.nan,
                         max_abs_smd=float(a.max()) if len(a) else np.nan,
                         max_tissue=a.idxmax() if len(a) else "", n_tissues_flagged=int((a > FLAG).sum()),
                         n_case_rin_missing=0))
    return rows


def pool(plans_by_cohort):
    """{cohort: {tissue: (cases, controls)}} -> the pooled {tissue: (cases, controls)} (cohorts are disjoint in donors)."""
    out = defaultdict(lambda: ([], []))
    for ts in plans_by_cohort.values():
        for t, (c, k) in ts.items():
            out[t][0].extend(c)
            out[t][1].extend(k)
    return dict(out)


def sets_to_arms(plan):
    return {t: ([s[0] for s in ss], [x for s in ss for x in s[1:]]) for t, ss in plan.items()}


def add(rows, design, contrast, by_cohort, rin, q, variables=("rin",)):
    for coh, ts in by_cohort.items():
        if ts:
            rows += summarise(design, contrast, coh, ts, rin, q, variables)
    if len(by_cohort) > 1 and all(by_cohort.values()):
        rows += summarise(design, contrast, "pooled", pool(by_cohort), rin, q, variables)
    elif len([v for v in by_cohort.values() if v]) > 1:
        rows += summarise(design, contrast, "pooled", pool({k: v for k, v in by_cohort.items() if v}), rin, q, variables)


def main():
    rin = rin_table().to_dict()
    cohorts = ML.load_cohorts()
    q_all = pd.concat([q.assign(cohort=c) for c, (_, q, _) in cohorts.items()])
    q_all = q_all[~q_all.index.duplicated()]
    rows, checks = [], []

    # ---- A164 (own plan_of, 8 tissues, primary and sensitivity designs) --------------------------------------------------
    ph = A164.K.protected()
    for dsg in A164.PRIMARY + A164.SENS:
        byc = {}
        for c, (pb, q, don) in cohorts.items():
            qq = don[["hardy", "male", "ischaemic_h"]].join(ph[["age", "bmi", "t2d", "steroid"]]).dropna(subset=["age", "ischaemic_h"])
            td = {t: set(pb.donor[pb.compartment == t]) for t in A164.TISS}
            plan, m, _ = A164.plan_of(qq, td, dsg, 10)
            byc[c] = sets_to_arms(plan)
            checks.append((f"A164 {dsg} {c}", sum(len(v[0]) for v in byc[c].values()),
                           int(pd.read_csv(EXP / "A164_gtex_metabolic_matched/output/a164_matching.csv").query(
                               "design==@dsg and cohort==@c and eligible").n_matched_cases.sum())))
        add(rows, "A164", dsg, byc, rin, q_all)

    # ---- A231 / A373 (age) --------------------------------------------------------------------------------------------
    byc, byc3 = {}, {}
    prog = pd.read_csv(EXP / "A373_age_loudness/output/out_tissues.csv")
    for c, (pb, q, _) in cohorts.items():
        plan, _, _ = ML.make_plan(C231.DESIGN, q, pb, c)
        byc[c] = sets_to_arms(plan)
        keep = set(prog[prog.cohort == c].tissue)
        byc3[c] = {t: v for t, v in byc[c].items() if t in keep}
        pairs = prog[prog.cohort == c].set_index("tissue").pairs
        checks.append((f"A231 age {c}", sum(len(v[0]) for v in byc[c].values()),
                       int(pd.read_csv(EXP / "A231_age_coupling/output/matching.csv").query("cohort==@c and eligible").n_sets.sum())))
        checks.append((f"A373.3 age {c}", sum(len(v[0]) for v in byc3[c].values()), int(pairs.sum())))
    add(rows, "A231_A373", "age", byc, rin, q_all, ("rin", "t2d"))
    add(rows, "A373_part3", "age", byc3, rin, q_all, ("rin", "t2d"))

    # ---- A233 (five conditions) and A382 (seven) -------------------------------------------------------------------------
    m233 = pd.read_csv(EXP / "A233_chronic_conditions/output/matching.csv")
    m382 = pd.read_csv(EXP / "A382_disease_loudness/output/matching.csv")
    for cond in a382.CONDITIONS:
        d = a382.design(cond)
        byc = {}
        for c, (pb, q, _) in cohorts.items():
            plan, _, _ = ML.make_plan(d, q, pb, c)
            byc[c] = sets_to_arms(plan)
            n = sum(len(v[0]) for v in byc[c].values())
            checks.append((f"A382 {cond} {c}", n, int(m382.query("design==@cond and cohort==@c and eligible").n_sets.sum())))
            if cond in C233.COLUMN:
                checks.append((f"A233 {cond} {c}", n, int(m233.query("design==@cond and cohort==@c and eligible").n_sets.sum())))
        add(rows, "A233_A382" if cond in C233.COLUMN else "A382", cond, byc, rin, q_all)

    # ---- A379 / A380 / A381 (donor level matching on the 12 A109 tissues) -------------------------------------------------
    import _helpers as H
    body = set(H.BODY)
    sub = pd.Series({d: {t for t in body if (d, t) in rin} for d in q_all.index})
    donors = sorted(d for d, ts in sub.items() if len(ts) >= 2 and q_all.hardy.get(d) in (0, 1, 2, 3, 4)
                    and gtex_has_tod(cohorts, d))
    qd = q_all.reindex(donors)
    designs = {}
    for cond in D379.CONDITIONS:
        sets = []
        for coh in ("vent", "fast"):
            qc = qd[qd.cohort == coh]
            cas, con, ratio = D379.pools(qc, cond)
            sets += [(coh, s) for s in ML.match_ratio(qc, cas, con, ratio=ratio)]
        designs[cond] = sets
    sets = []
    for coh in ("vent", "fast"):
        qc = qd[qd.cohort == coh]
        cas = (qc.t2d == 1) | (qc.bmi >= 30)
        con = (qc.t2d == 0) & (qc.bmi >= 18.5) & (qc.bmi < 25)
        sets += [(coh, s) for s in ML.match_ratio(qc, cas, con, ratio=3)]
    designs["metabolic"] = sets
    p379 = pd.read_csv(EXP / "A379_disease_arrangement/output/power.csv").set_index("condition")
    for name, ss in designs.items():
        byc = {}
        for coh in ("vent", "fast"):
            cs_, ks_ = [s[0] for c, s in ss if c == coh], [x for c, s in ss if c == coh for x in s[1:]]
            byc[coh] = {t: ([d for d in cs_ if (d, t) in rin], [d for d in ks_ if (d, t) in rin]) for t in sorted(body)}
        if name in p379.index:
            checks.append((f"A379 {name} sets", len(ss), int(p379.loc[name, "sets"])))
            checks.append((f"A379 {name} controls", sum(len(s) - 1 for _, s in ss), int(p379.loc[name, "controls"])))
        add(rows, "A379_A380" if name != "metabolic" else "A381", name, byc, rin, q_all)

    tab = pd.DataFrame(rows)
    tab["abs_smd_donor"] = tab.smd.abs().where(tab.level == "donor")
    tab["flag_gt_0.1"] = np.where(tab.level == "donor", tab.abs_smd_donor > FLAG, tab.max_abs_smd > FLAG)
    cols = ["design", "contrast", "cohort", "variable", "level", "n_case", "n_control", "n_tissues", "smd", "median_abs_smd",
            "max_abs_smd", "max_tissue", "n_tissues_flagged", "n_case_rin_missing", "flag_gt_0.1"]
    OUT.mkdir(exist_ok=True)
    tab[cols].to_csv(OUT / "rin_balance.csv", index=False)
    chk = pd.DataFrame(checks, columns=["check", "recomputed", "stored"])
    chk["match"] = chk.recomputed == chk.stored
    chk.to_csv(OUT / "rin_balance_checks.csv", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 500)
    print(chk.to_string(index=False))
    print(tab[cols].round(3).to_string(index=False))


def gtex_has_tod(cohorts, d):
    """The A109 set needs a recorded time of death (`tod`); in these cohorts only the fast one requires it at load, so read it from the donor table."""
    for _, (_, _, don) in cohorts.items():
        if d in don.index:
            return bool(np.isfinite(don.tod.get(d, np.nan)))
    return False


if __name__ == "__main__":
    main()
