"""Obesity lean, Step 0 (prompt `prompts/lung_dedup_obesity_2026-12-01.md` Part 2; descriptive, before any registration).

What moved A164 H164.2 (pooled module d* 0.004 -> -0.122 under the A450 RIN rematch)? NO NEW CLOCK STATISTIC is computed:
  sets      the A164 obesity matching rebuilt without (A164) and with (A450, RIN caliper 0.25) the RIN caliper, exactly as
            `compute_a164.plan_of` builds it; per cohort x tissue x arm, donors kept in both, dropped by the rematch and new in
            it, with mean BMI, age, RIN, ischaemic time and Hardy shares (aggregates only, cells of < 3 donors masked)
                                                                         -> output/obesity_step0/sets.csv, sets_donors.csv
  loo       leave one module organ out of the pooled module d*, original and rematched, from the stored per-tissue d* and the
            stored donor-bootstrap arrays (500 replicates, host refitted) of A164 and A450 (seen values only)
                                                                         -> output/obesity_step0/loo.csv
Controlled access (GTEx phenotypes): aggregates only; matched sets stay in memory.

    python obesity_step0.py [--stage sets|loo|all]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import rin_balance as RB  # noqa: E402

A = RB.A164
OUT = RB.OUT / "obesity_step0"
ORIG = RB.EXP / "A164_gtex_metabolic_matched" / "output"
REM = RB.OUT / "a450" / "raw" / "a164"
CAL = float(pd.read_csv(RB.OUT / "a450" / "calipers.csv").query("design == 'A164' and contrast == 'obese'").caliper.iloc[0])
MIN_N = 3
VARS = ("bmi", "age", "rin", "ischaemic_h")


def describe(q, donors, **key):
    d = q.loc[sorted(donors)]
    row = dict(**key, n=len(d))
    if len(d) < MIN_N:
        return row
    row.update({f"mean_{v}": float(d[v].mean()) for v in VARS})
    row.update({f"share_hardy{h}": float((d.hardy == h).mean()) for h in (0, 1, 2)})
    return row


def stage_sets():
    rin = RB.rin_table().to_dict()
    ph = A.K.protected()
    rows, drows = [], []
    for c, h in A.COH.items():
        pb, don = A.K.cohort(h)
        q = don[["hardy", "male", "ischaemic_h"]].join(ph[["age", "bmi", "t2d", "steroid"]]).dropna(subset=["age", "ischaemic_h"])
        td = {t: set(pb.donor[pb.compartment == t]) for t in A.TISS}
        po, mo, _ = A.plan_of(q, td, "obese", 10)
        pr, mr, _ = A.plan_of(q, td, "obese", 10, rin, CAL)
        mo, mr = pd.DataFrame(mo).set_index("tissue"), pd.DataFrame(mr).set_index("tissue")
        allarm = {k: {"orig": set(), "rem": set()} for k in ("case", "control")}
        for t in A.TISS:
            qt = q.assign(rin=[rin.get((d, t), np.nan) for d in q.index])
            arms = {}
            for lab, plan in (("orig", po), ("rem", pr)):
                sets = plan.get(t, [])
                arms[lab] = {"case": {s[0] for s in sets}, "control": {x for s in sets for x in s[1:]}}
            for arm in ("case", "control"):
                o, r = arms["orig"][arm], arms["rem"][arm]
                allarm[arm]["orig"] |= {(d, t) for d in o}
                allarm[arm]["rem"] |= {(d, t) for d in r}
                for status, s in (("kept", o & r), ("dropped", o - r), ("new", r - o)):
                    rows.append(describe(qt, s, cohort=c, tissue=t, role="module" if t in A.MET else "companion", arm=arm,
                                         status=status, eligible_orig=t in po, eligible_rem=t in pr))
            rows[-1]["unmatched_cases_rem"] = int(mr.n_unmatched_cases.get(t, 0))
            rows[-1]["cases_no_rin_rem"] = int(mr.n_case_no_rin.get(t, 0)) if "n_case_no_rin" in mr else 0
        # donor level over the module tissues eligible in the original design
        for arm in ("case", "control"):
            for status in ("kept", "dropped", "new"):
                o = {d for d, t in allarm[arm]["orig"] if t in A.MET}
                r = {d for d, t in allarm[arm]["rem"] if t in A.MET}
                s = {"kept": o & r, "dropped": o - r, "new": r - o}[status]
                drin = pd.Series({d: np.nanmedian([rin.get((d, t), np.nan) for t in A.MET]) for d in s}, dtype=float)
                rr = describe(q.assign(rin=drin.reindex(q.index)), s, cohort=c, tissue="module (donors)", role="module", arm=arm,
                              status=status)
                drows.append(rr)
    OUT.mkdir(parents=True, exist_ok=True)
    S, D = pd.DataFrame(rows), pd.DataFrame(drows)
    S.to_csv(OUT / "sets.csv", index=False)
    D.to_csv(OUT / "sets_donors.csv", index=False)
    pd.set_option("display.width", 250)
    print(D.round(2).to_string(index=False))
    print(S[S.role == "module"].round(2).to_string(index=False))


def module_draws(src: Path, cohort: str):
    """Per-tissue observed d* (module and companion order of the plan) and the bootstrap array of the obese design."""
    T = pd.read_csv(src / "a164_tissues.csv").query("cohort == @cohort and design == 'obese'")
    B = np.load(src / "draws" / f"boot_{cohort}_obese.npy")
    assert B.shape[1] == len(T), (src, cohort, B.shape, len(T))
    return T.reset_index(drop=True), B


def stage_loo():
    rows = []
    for lab, src in (("original", ORIG), ("rematched", REM)):
        per = {c: module_draws(src, c) for c in A.COH}
        for drop in [None] + A.MET:
            est, se, ncoh = {}, {}, {}
            for c, (T, B) in per.items():
                keep = [i for i, r in T.iterrows() if r.role == "module" and r.tissue != drop]
                comp = [i for i, r in T.iterrows() if r.role == "companion"]
                if not keep:
                    continue
                for stat, idx in (("module", keep), ("module_minus_companion", keep)):
                    m = T.d_star[keep].mean() - (T.d_star[comp].mean() if stat != "module" else 0)
                    bm = np.nanmean(B[:, keep], 1) - (np.nanmean(B[:, comp], 1) if stat != "module" else 0)
                    est[c, stat], se[c, stat] = m, float(np.nanstd(bm, ddof=1))
                ncoh[c] = len(keep)
            for stat in ("module", "module_minus_companion"):
                cs_ = [c for c in A.COH if (c, stat) in est]
                w = {c: 1 / se[c, stat] ** 2 for c in cs_}
                D = sum(w[c] * est[c, stat] for c in cs_) / sum(w.values())
                s = float(np.sqrt(1 / sum(w.values())))
                rows.append(dict(set=lab, left_out=drop or "none", statistic=stat, D=D, se=s, lo90=D - 1.645 * s, hi90=D + 1.645 * s,
                                 **{f"d_{c}": est.get((c, stat), np.nan) for c in A.COH},
                                 **{f"module_tissues_{c}": ncoh.get(c, 0) for c in A.COH}))
    L = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    L.to_csv(OUT / "loo.csv", index=False)
    pd.set_option("display.width", 250)
    print(L.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("sets", "loo", "all"), default="all")
    a = ap.parse_args()
    if a.stage in ("loo", "all"):
        stage_loo()
    if a.stage in ("sets", "all"):
        stage_sets()
