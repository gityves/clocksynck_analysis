"""Which disease classes has the clock-output reading covered, and how far is each decided? Both sets of cohorts (A582 + A597), shared outputs (the
programme that is readable in most tissues), ungated pooling; tumours from A586.

    python coverage.py      # ../output/coverage.csv

kept: a halving is excluded (lower end of the 95 % interval >= 0.5) as measured or with the cell mix removed, and no estimate lies below 0.7;
loosened: upper end below 1 in both readings; leans down: upper end below 1 in one of them; undecided: the rest."""
import pickle

import a597 as T5  # sets the paths
import numpy as np
import pandas as pd

import a582 as A
import ungated as U

GROUP = [("skin", ("psoriasis", ("psoriasis", "psoriatic arthritis (skin)"), "psoria"), ("atopic dermatitis", ("atopic dermatitis",), "atopic"), ("hidradenitis", ("hidradenitis",), None), ("scleroderma", ("autoimmune",), "scleroderma|sclerosis"),
          ("other (lupus, rosacea, vitiligo, sarcoid, alopecia)", ("cutaneous lupus", "rosacea", "vitiligo", "cutaneous sarcoidosis", "alopecia areata"), None)),
         ("lung, airway", ("lung fibrosis", ("lung fibrosis",), None), ("COPD", ("COPD",), None), ("pulmonary hypertension", ("pulmonary hypertension",), None), ("asthma", ("airway",), None), ("COVID-19", ("COVID-19", "infection"), None), ("nasal polyps", ("chronic rhinosinusitis",), None)),
         ("heart, vessels", ("heart failure, cardiomyopathy", ("heart failure", "heart failure / HCM", "hypertrophic cardiomyopathy"), None), ("atrial fibrillation", ("atrial fibrillation",), None), ("atherosclerosis", ("atherosclerosis",), None),
          ("aneurysm, dissection", ("aortic aneurysm", "aortic dilation", "aortic dissection"), None)),
         ("liver", ("fatty liver, fibrosis, cirrhosis, hepatitis", ("liver", "fatty liver", "liver fibrosis (NAFLD)", "cirrhosis (hepatitis C)", "alcoholic hepatitis", "biliary atresia"), None)),
         ("gut", ("inflammatory bowel disease", ("gut", "ulcerative colitis", "inflammatory bowel disease"), None), ("oesophagitis, reflux, Barrett", ("eosinophilic oesophagitis", "reflux disease", "reflux oesophagitis", "Barrett's oesophagus"), None), ("gastritis", ("Helicobacter gastritis", "gastritis"), None)),
         ("metabolism", ("obesity, insulin resistance", ("obesity", "insulin resistance (obese)"), None), ("type 2 diabetes", ("type 2 diabetes",), None)),
         ("muscle", ("dystrophy, myositis, sarcopenia", ("muscle", "muscular dystrophy (FSHD)", "myositis"), None), ("muscle in COPD", ("COPD (muscle)",), None), ("cachexia", ("cancer cachexia (pancreatic)",), None), ("after intensive care", ("after intensive care",), None)),
         ("kidney", ("chronic kidney disease", ("kidney",), None), ("transplant rejection", ("transplant rejection",), None)),
         ("brain, nerve, eye", ("Alzheimer, Parkinson, Huntington", ("neurodegeneration",), None), ("motor neuron disease", ("motor neuron disease",), None), ("depression, bipolar, schizophrenia", ("psychiatric",), None), ("macular degeneration", ("eye",), None)),
         ("joint, gland, mouth", ("rheumatoid arthritis", ("rheumatoid arthritis",), None), ("osteoarthritis", ("osteoarthritis",), None), ("Sjögren, other autoimmune", ("autoimmune",), "Sj"), ("thyroid eye disease", ("thyroid eye disease",), None), ("periodontitis", ("periodontitis",), None)),
         ("reproduction", ("endometriosis", ("endometriosis",), None), ("fibroids", ("uterine fibroids",), None), ("pre-eclampsia (placenta)", ("pregnancy",), None), ("prostate hyperplasia", ("prostate hyperplasia",), None))]


def main():
    import re
    T = {}
    for axes in (0, 10):
        s = "_axes10" if axes else ""
        T[axes] = [r for x in ("", "_new") for r in pickle.load(open(A.OUT / f"ungated_terms{s}{x}.pkl", "rb"))]
    rows = []
    for organ, *classes in GROUP:
        for label, cls, name in classes:
            row = dict(organ=organ, disease=label)
            allr = [r for r in T[0] + T[10] if r["programme"] == "shared" and r["pool"] and ((r["cls"] in cls and (name is None or re.search(name, r["name"], re.I))) or (r["cls"] == "skin" and name and re.search(name, r["name"], re.I)))]
            u = {r["name"]: r for r in allr}
            row |= dict(cohorts=len(u), cases=sum(r["n_case"] for r in u.values()), controls=sum(r["n_control"] for r in u.values()))
            keep, down, low = False, 0, False
            for axes, tag in ((0, "as_measured"), (10, "mix_removed")):
                R = [r for r in T[axes] if any(r["name"] == n for n in u) and r["programme"] == "shared" and r["pool"] and min(r["rel"]) >= A.MIN_REL]
                if not R:
                    continue
                P = U.pooled(R)
                wild = P["control_lo"] <= 0                                          # controls without a readable link: the ratio means nothing
                row |= {tag: np.nan if wild else P["ratio"], tag + "_lo": np.nan if wild else P["ratio_lo"], tag + "_hi": np.nan if wild else P["ratio_hi"]}
                if not wild:
                    keep |= P["ratio_lo"] >= .5
                    low |= P["ratio"] < .7
                    down += P["ratio_hi"] < 1
            rows.append(row | dict(verdict="loosened" if down == 2 else "leans down" if down == 1 else "kept" if keep and not low else "undecided"))
    Q = pd.DataFrame(rows)
    Q.to_csv(T5.OUT / "coverage.csv", index=False)
    pd.set_option("display.width", 220, "display.max_colwidth", 60)
    print(Q.round(2).to_string(index=False))
    print(Q.verdict.value_counts().to_dict(), "cohorts", Q.cohorts.sum())


if __name__ == "__main__":
    main()
