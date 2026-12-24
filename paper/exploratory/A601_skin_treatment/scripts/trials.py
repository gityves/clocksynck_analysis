"""A601: the trials and their contrasts (lesion after treatment against the same patient's lesion before), from the metadata only.

    python trials.py      # prints the list; ../output/trials.csv
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contrasts as K  # noqa: E402
from bundle import ROOT  # noqa: E402

OUT = HERE.parents[1] / "output"
MIN_PERSONS, FIRST_WEEK, TARGET_WEEK = 8, 3.9, 12
PAPER_WEEK = {"c601_gse27887": 12, "c601_gse59294": 4}                                 # GEO says only "post" (coded week 1): up to 12 weeks of UVB; four weekly doses of dupilumab
WORKS = {"psoriasis": r"etanercept|ustekinumab|secukinumab|ixekizumab|guselkumab|adalimumab|risankizumab|brodalumab|infliximab|tofacitinib|brepocitinib|pf-?0?6700841|uvb|phototherapy",
         "atopic dermatitis": r"cyclospor|dupilumab|tralokinumab|uvb|phototherapy|^40 ?mg|^80 ?mg|asn002 (40|80)",           # 40 and 80 mg: ASN002, a JAK / SYK inhibitor; 20 mg did not work in the trial
         "hidradenitis": r"adalimumab|infliximab|brodalumab|anti-tnf"}


def meta(b):
    return pd.read_csv(ROOT / b / "meta.csv", low_memory=False, dtype={"sample": str, "person": str})


def visit(m):
    """The visit nearest to week 12 from week 4 on; if there is none, the last one (early: shown, not pooled)."""
    w = pd.to_numeric(m.week, errors="coerce")
    v = np.sort(w[(m.tissue == "skin lesional") & (w > 0)].dropna().unique())
    late = v[v >= FIRST_WEEK]
    if len(late):
        return float(late[np.lexsort((-late, np.abs(late - TARGET_WEEK)))[0]]), True
    return (float(v[-1]), False) if len(v) else (np.nan, False)


def at(week, pattern, wanted):
    w = lambda m: pd.to_numeric(m.week, errors="coerce")                               # noqa: E731
    arm = lambda m: m.treatment.astype(str).str.contains(pattern.replace("(", "(?:"), case=False, regex=True) == wanted          # noqa: E731
    les = lambda m: (m.tissue == "skin lesional") & arm(m)                             # noqa: E731
    return dict(case=lambda m: (les(m) & np.isclose(w(m), week)).to_numpy(), control=lambda m: (les(m) & (w(m) == 0)).to_numpy())


def trials():
    L, rows = [], []
    for f in sorted(ROOT.glob("c601_*/bundle.json")):
        j, m = json.loads(f.read_text()), meta(f.parent.name)
        cls, week = j["cls"], visit(m)
        shown = PAPER_WEEK.get(f.parent.name, week[0])
        week = (week[0], week[1] or shown >= FIRST_WEEK)
        for works in (True, False):
            c = K.TX(f"{cls}, {'drug' if works else 'other arm'} (GSE{f.parent.name.split('gse')[1]})", cls, f.parent.name, at(week[0], WORKS.get(cls, "^$"), works), "drug" if works else "other", gtex=K.SKIN)
            try:
                s, case, _ = K.select(m, c)
            except Exception as e:                                                      # no pair in this arm
                continue
            n = int(case.sum())
            arms = "; ".join(sorted(s.treatment.astype(str).unique()))
            entry = dict(name=c["name"], cls=cls, bundle=f.parent.name, week=round(shown, 1), late=week[1], kind=c["kind"], patients=n, arms=arms, uninvolved_later=int(((m.tissue == "skin uninvolved") & np.isclose(pd.to_numeric(m.week, errors="coerce"), week[0])).sum()))
            rows.append(entry)
            if n >= MIN_PERSONS:
                L.append(c | dict(late=week[1], week=shown, visit=week[0], patients=n))
    return L, pd.DataFrame(rows)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    L, T = trials()
    T.to_csv(OUT / "trials.csv", index=False)
    pd.set_option("display.width", 220, "display.max_colwidth", 70)
    print(T.to_string(index=False))
    print(len(L), "contrasts with at least", MIN_PERSONS, "patients")
