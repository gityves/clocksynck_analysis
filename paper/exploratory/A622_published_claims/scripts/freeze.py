"""A622, step 1 and 2: the frozen list of published claims, what each could show, its own data, and the cohorts of other patients.

    python -I freeze.py      # ../claims.csv (one row per paper that counts), ../own_data.csv (one row per public series that a claim used)

Input: ../output/kept.csv (abstracts, after ../review.csv), ../output/methods.csv (full texts). Every decision made by hand stands below, with its reason.
Nothing here opens expression data: group sizes come from the sample records of GEO / ArrayExpress and from the papers."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve()
ROOT, OUT = HERE.parents[1], HERE.parents[1] / "output"
csv.field_size_limit(10**8)

# readings of a full text that I changed after going through the passages myself (columns of methods.csv)
CORRECT = {
    "36302706": dict(rhythm="between groups", rhythm_quote="we performed gain/loss of rhythmicity analyses"),
    "31399567": dict(rhythm="between groups", rhythm_quote="The effects of schizophrenia on the rhythmicity pattern were assessed through permutation"),
    "42119922": dict(rhythm="levels only", rhythm_quote="our measurements cannot be used to infer internal phase"),                    # a ratio of three genes, one biopsy each
    "40131242": dict(rhythm="within each group", rhythm_quote="a lower overall amplitude of oscillation was observed"),                # no test of it is named
}
# classes the hours alone do not give
CLASS = {
    "40774247": "rhythm in tissue, hours inferred",      # CYCLOPS
    "40799385": "rhythm in tissue, hours inferred",      # unsupervised network
    "PPR188576": "rhythm in tissue, hours inferred",     # samples ordered by their genes
    "33301345": "rhythm in tissue",                      # hours of collection around the clock, both groups
    "19444745": "rhythm in tissue",                      # operations around the clock, three groups
    "42119922": "level in tissue",                       # biopsies through the day, hours not used
    "22390238": "two hours in tissue",                   # morning and afternoon
    "28082353": "rhythm in tissue",                      # five windows, both groups
    "30084520": "rhythm in hair or swabs",               # hour of the peak from plucked hair
    "40844134": "rhythm in hair or swabs",               # hour of the peak of PER3
}
TWO = {2, "2"}


def kind(k, m) -> str:
    """What the design can show. Hours: from the full text if read, else from the abstract."""
    if k["id"] in CLASS:
        return CLASS[k["id"]]
    h = m["hours"] if m else {"several hours, different people": "different people at different hours"}.get(k["hours"], k["hours"])
    two = bool(m) and m["n_hours"] in TWO
    series = h in ("series in the same people", "different people at different hours")
    if k["material"] == "blood":
        return "blood, two hours" if series and two else "blood, rhythm" if series else "blood, level"
    if h == "culture series":
        return "rhythm in cultured cells"
    if k["material"] == "cultured cells":
        return "level in cultured cells"
    where = "tissue" if k["material"] == "tissue" else "hair or swabs"
    if h == "time of death" or (series and not two):
        return f"rhythm in {where}"
    return f"two hours in {where}" if series else f"level in {where}"


# cohorts of A619's main pool with the same disease in the same tissue (names of its cohorts.csv)
BOWEL = ["Crohn, ileum (RISK)", "Crohn, ileum (UNITI)", "colitis, rectum (RISK)", "inflamed bowel, rectum (MSCCR)", "inflammatory bowel disease (GSE165512)", "inflammatory bowel disease (GSE179285)",
         "inflammatory bowel disease (GSE4183)", "ulcerative colitis (GSE107499)", "ulcerative colitis (GSE11223)", "ulcerative colitis (GSE38713)", "ulcerative colitis (GSE47908)", "ulcerative colitis (GSE75214)",
         "ulcerative colitis, colon (PURSUIT)", "ulcerative colitis, rectum (PROTECT)"]
COPD = ["COPD (GSE103174)", "COPD (GSE37768)", "COPD (GSE8581)", "COPD, lung (GSE57148)", "COPD, lung (GSE76925)"]
LIVER = ["fatty liver (GSE48452)", "fatty liver, fibrosis 2-4 against 0-1 (GSE130970)", "fatty liver, fibrosis 3-4 against 0-1 (GSE135251)", "fatty liver, fibrosis 3-4 against 0-1 (GSE193066)", "liver fibrosis (NAFLD) (GSE49541)"]
FAT = ["insulin resistance (obese) (GSE20950)", "obesity (GSE110729)", "obesity (GSE141432)", "obesity (GSE156906)", "obesity (GSE162653)", "obesity (GSE94752)", "obesity, fat (GSE25401)", "obesity, fat (GSE70353)"]
MUSCLE = ["type 2 diabetes (GSE19420)", "type 2 diabetes (GSE202295)", "type 2 diabetes (GSE22309)", "type 2 diabetes (GSE25462)", "type 2 diabetes, muscle"]
PSORIASIS = ["psoriasis (GSE114286)", "psoriasis (GSE14905)", "psoriasis (GSE171012)", "psoriasis (GSE41662)", "psoriasis (GSE67785)", "psoriasis, lesion (GSE117468)", "psoriasis, lesion (GSE121212)",
             "psoriasis, lesion (GSE13355)", "psoriasis, lesion (GSE201827)", "psoriasis, lesion (GSE252029)", "psoriasis, lesion (GSE30999)"]
CLASSES = {      # disease and tissue: (claims, cohorts of other patients)
    "bowel disease, gut": ("31586011 36325141 37762536 38338765 26172092 28902123 30981000 33729814 39097147 PPR1100273", BOWEL),
    "reflux, oesophagus": ("26337663", ["reflux disease (GSE226303)", "reflux oesophagitis (GSE190027)"]),
    "COPD, lung": ("40337332 25905433 24025728", COPD),
    "asthma, airways": ("28401936", ["asthma, airway brushing", "asthma, nasal brushing"]),
    "lung fibrosis, lung": ("31879343 38671456", ["lung fibrosis (LGRC)"]),
    "fatty liver and fibrosis, liver": ("39289323 39173955 42119922 42479835 42783754", LIVER),
    "kidney disease, kidney": ("40489010 37690659", ["kidney disease, tubules (GSE175759)"]),
    "obesity, fat": ("37515923 22390238 17653067 21898035 35198059 21411511 PPR676759 39351493 25365257 19478785 33888702 36435269", FAT),
    "type 2 diabetes, fat": ("30737520 40057615 32816832", ["type 2 diabetes (GSE27951)"]),
    "type 2 diabetes, islets": ("22304835 31964806", ["type 2 diabetes, islets"]),
    "type 2 diabetes, muscle": ("34669477", MUSCLE),                            # its biopsies (GSE182120)
    "depression, cortex": ("23671070", ["major depression, prefrontal cortex"]),
    "schizophrenia, cortex": ("31399567", ["schizophrenia, bipolar, depression, prefrontal cortex"]),
    "psychosis, striatum": ("36302706", ["psychosis, caudate"]),
    "Alzheimer, cortex": ("33114015 41588460 40774247 40799385 PPR188576 42483877", ["Alzheimer, prefrontal cortex (GSE33000)"]),
    "gum disease, gum": ("42557791 43000485 PPR1234513", ["periodontitis, gum (GSE16134)"]),
    "Sjögren, salivary gland": ("42003372", ["Sjogren, parotid gland"]),
    "pre-eclampsia, placenta": ("36284122", ["preeclampsia, placenta"]),
    "thoracic aneurysm, aorta": ("41270048", ["aortic dilation (GSE26155)"]),
    "psoriasis, skin": ("32132203 35008548", PSORIASIS),
}

# public series that the claims used. use: "hours" (amplitude at known hours) | "size" (A619's measure) | "counts" (H622.6 only) | "no".
# collection: "same" (patients and comparison people collected and processed alike: pooled) | "differs" (read, shown apart).
S = lambda series, claims, disease, tissue, cases, controls, n1, n0, use, collection, seen, note: dict(                                     # noqa: E731
    series=series, claims=claims, disease=disease, tissue=tissue, cases=cases, controls=controls, n_cases=n1, n_controls=n0, use=use, collection=collection, seen=seen, note=note)
OWN = [
    S("GSE104674", "30737520", "type 2 diabetes", "subcutaneous fat", "type 2 diabetes, obese", "lean healthy", 6, 6, "hours", "same", "A593", "four hours per person"),
    S("GSE202537", "36302706", "psychosis", "striatum (caudate)", "schizophrenia or bipolar psychosis", "no psychiatric illness", 36, 36, "hours", "same", "A568, A619", "one hour of death per person; caudate as in A619"),
    S("GSE182117", "34669477 40495716", "type 2 diabetes", "cultured muscle cells", "type 2 diabetes", "normal glucose", 5, 7, "hours", "same", "A593", "eight hours per person after synchronisation"),
    S("GSE109142", "38338765", "ulcerative colitis (children)", "rectum", "colitis", "no bowel disease", 206, 20, "size", "same", "A619", ""),
    S("GSE117993", "38338765", "inflammatory bowel disease (children)", "rectum", "inflamed rectum", "no bowel disease", 75, 55, "size", "same", "A619", ""),
    S("GSE76925", "40337332", "COPD", "lung", "COPD", "smokers without COPD", 111, 40, "size", "same", "A619", ""),
    S("GSE47460", "31879343", "lung fibrosis", "lung", "interstitial lung disease", "no chronic lung disease", 254, 108, "size", "same", "A619", ""),
    S("GSE75010", "36284122", "pre-eclampsia", "placenta", "pre-eclampsia", "no pre-eclampsia", 80, 77, "size", "same", "A619", ""),
    S("GSE135251", "39173955", "liver fibrosis", "liver", "fibrosis 3-4", "fibrosis 0-1", 68, 85, "size", "same", "A619", ""),
    S("GSE53306", "37762536", "ulcerative colitis", "colon", "active colitis", "no bowel disease", 16, 12, "size", "same", "no", "the same patients' quiet stage is left out"),
    S("GSE182120", "34669477", "type 2 diabetes", "thigh muscle, fasting biopsies", "type 2 diabetes", "normal glucose", 25, 24, "size", "same", "no", "two laboratories (strata)"),
    S("GSE249298", "40057615", "type 2 diabetes", "subcutaneous fat", "type 2 diabetes", "no diabetes, normal weight or overweight", 8, 15, "size", "same", "no", "all biopsies between 7:00 and 8:00; pre-diabetes left out"),
    S("GSE131617", "40799385", "Alzheimer's disease", "frontal cortex", "Braak V-VI", "Braak 0-II", 19, 33, "size", "same", "no", "three regions of equal size: the frontal one, as A619's Alzheimer cohort"),
    S("GSE138260", "41588460", "Alzheimer's disease", "brain", "Alzheimer's disease", "no neurological illness", 17, 19, "size", "same", "no", ""),
    S("GSE29378", "41588460", "Alzheimer's disease", "hippocampus CA1", "Alzheimer's disease", "no dementia", 16, 16, "size", "same", "no", "two brain banks (strata); CA3: 15 / 16"),
    S("GSE174415", "36712876", "spontaneous preterm birth", "placenta", "preterm birth, 30 weeks", "term, 39 weeks", 16, 16, "size", "same", "no", "weeks of pregnancy and disease cannot be told apart"),
    S("GSE6011", "35917173", "Duchenne muscular dystrophy", "thigh muscle", "Duchenne, first years of life", "children without muscle disease", 23, 14, "size", "same", "no", ""),
    S("GSE48350", "40799385 41588460 42483877", "Alzheimer's disease", "postcentral gyrus", "Alzheimer's disease", "no dementia, 60 years or older", 25, 24, "size", "differs", "no", "patients added and scanned later than all controls"),
    S("GSE5281", "41588460 42483877", "Alzheimer's disease", "visual cortex, captured neurons", "Alzheimer's disease", "no dementia", 19, 12, "size", "differs", "no", "patients: 10 ng RNA, controls: 10 ug"),
    S("GSE120642", "39633575", "critical limb ischaemia", "calf muscle", "critical limb ischaemia", "healthy older adults", 16, 15, "size", "differs", "no", "patients: amputated legs, controls: needle biopsies"),
    S("GSE55235", "42147794", "rheumatoid arthritis", "synovium", "rheumatoid arthritis", "healthy joints", 10, 10, "size", "differs", "no", "healthy joints: after death or injury"),
    S("GSE3307", "35917173", "Duchenne muscular dystrophy", "thigh muscle", "Duchenne", "healthy volunteers", 10, 13, "size", "differs", "no", "children against adult volunteers"),
    S("GSE126848", "39173955 42783754", "fatty liver", "liver", "fatty liver", "normal weight", 31, 14, "size", "differs", "A597", "controls collected elsewhere (A597)"),
    S("GSE57338", "36699999", "heart failure", "left ventricle", "heart failure", "organ donors", 177, 136, "size", "differs", "A582", "controls are organ donors; the claim's own new samples are blood"),
    S("GSE5406", "36699999", "heart failure", "left ventricle", "heart failure", "organ donors", 194, 16, "size", "differs", "A597", "controls are organ donors"),
    S("E-MTAB-11937, E-MTAB-11938", "36810732", "chronic tendinopathy", "patellar tendon", "tendinopathy", "healthy men", 9, 5, "counts", "differs", "no", "healthy: five men, day and night; patients: one hour each (five day, four night)"),
    S("GSE54456, GSE63979", "32132203", "psoriasis", "skin", "lesion", "healthy or own uninvolved skin", None, None, "no", "", "A570, A617", "psoriasis has its own study (A570, A617)"),
    S("GSE73712", "36712876", "spontaneous preterm birth", "placenta", "preterm birth", "term", 10, 5, "no", "", "no", "too few: 5 term placentas"),
    S("GSE109178", "35917173", "Duchenne muscular dystrophy", "thigh muscle", "Duchenne", "normal", 17, 6, "no", "", "no", "too few: 6 controls"),
    S("GSE133099", "39351493", "obesity", "fat cells", "obese", "lean", 6, 6, "no", "", "no", "too few: 6 and 6"),
    S("GSE133666", "39351493", "obesity", "omental fat", "obese", "", 18, 0, "no", "", "no", "no lean people"),
    S("GSE55008", "39351493", "obesity", "omental fat", "obese", "lean", 3, 4, "no", "", "no", "too few: 3 and 4"),
    S("GSE155960", "39351493", "obesity", "fat, single cells", "obese", "lean", 3, 3, "no", "", "no", "too few: 3 and 3"),
    S("GSE231656", "39351493", "obesity", "two fat depots", "", "", None, None, "no", "", "no", "too few: 6 men"),
    S("GSE74000", "38822329", "acute liver failure", "liver", "acetaminophen", "healthy", 3, 2, "no", "", "no", "too few: 3 and 2"),
    S("GSE38941", "38822329", "acute liver failure", "liver", "hepatitis B", "normal", 4, 10, "no", "", "no", "too few: 4 patients (17 pieces)"),
    S("GSE206528", "42304925", "erectile dysfunction", "corpus cavernosum, single cells", "erectile dysfunction", "normal", 5, 3, "no", "", "no", "too few: 5 and 3"),
    S("GSE41571", "36946412", "carotid plaque", "captured macrophages", "ruptured", "stable", 5, 6, "no", "", "no", "too few: 5 and 6"),
    S("CommonMind", "31399567", "schizophrenia", "prefrontal cortex", "schizophrenia", "no psychiatric illness", 46, 46, "no", "", "no", "not public: access by application"),
    S("ROSMAP single nuclei", "40774247", "Alzheimer's disease", "prefrontal cortex", "Alzheimer's disease", "no dementia", 159, 250, "no", "", "no", "not public: access by application"),
    S("GSE45642", "23671070", "major depression", "six brain regions", "depression", "no psychiatric illness", 34, 55, "no", "", "no", "only the controls were deposited"),
    S("Lille liver cohort", "42479835", "fatty liver and fibrosis", "liver", "steatohepatitis", "normal liver", 71, 71, "no", "", "no", "not public; hours of biopsy recorded"),
]


def main():
    kept = list(csv.DictReader(open(OUT / "kept.csv")))
    full = {r["id"]: r for r in csv.DictReader(open(OUT / "methods.csv"))}
    for i, c in CORRECT.items():
        full[i].update(c)
    link = {i: name for name, (ids, _) in CLASSES.items() for i in ids.split()}
    own = {}
    for s in OWN:
        for i in s["claims"].split():
            own.setdefault(i, []).append(s)
    ids = {k["id"] for k in kept}
    assert set(link) <= ids and set(own) <= ids and set(CLASS) <= ids and set(CORRECT) <= set(full), "a decision names a paper that is not in the list"
    rows = []
    for k in kept:
        m = full.get(k["id"])
        num = lambda key: (m and m[key]) or k[key]                                                                                       # noqa: E731
        used = {s["series"] for s in own.get(k["id"], [])}
        other = [c for c in CLASSES[link[k["id"]]][1] if not any(a.strip() in c for s in used for a in s.split(","))] if k["id"] in link else []
        same = {"ulcerative colitis, rectum (PROTECT)": "GSE109142", "colitis, rectum (RISK)": "GSE117993", "lung fibrosis (LGRC)": "GSE47460", "preeclampsia, placenta": "GSE75010", "psychosis, caudate": "GSE202537"}
        other = [c for c in other if same.get(c) not in used]                                                                             # cohorts the claim itself used, under their short names
        rows.append(dict(id=k["id"], year=k["year"], group=k["group"], disease=k["disease"], material=k["material"], tissue=k["tissue"], compared_with=k["compared_with"], evidence=kind(k, m), full_text="yes" if m else "no",
                         result=k["result"], kinds=k["kinds"], test=m["rhythm"] if m else "", n_cases=num("n_cases"), n_controls=num("n_controls"), genes_down=k["genes_down"], genes_up=k["genes_up"],
                         own_data="; ".join(f"{s['series']} ({s['use']})" for s in own.get(k["id"], [])), disease_tissue=link.get(k["id"], ""), other_patients="; ".join(other), title=k["title"], quote=k["quote"]))
    rows.sort(key=lambda r: (r["evidence"], r["group"], r["disease"], r["id"]))
    for name, R in (("claims.csv", rows), ("own_data.csv", OWN)):
        with open(ROOT / name, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(R[0]))
            w.writeheader()
            w.writerows(R)
    c = Counter(r["evidence"] for r in rows)
    print(len(rows), "papers;", len(full), "with full text")
    for e, n in c.most_common():
        q = [r for r in rows if r["evidence"] == e]
        print(f"  {n:4d}  {e:36s} {dict(Counter(r['result'] for r in q))}  tests: {dict(Counter(r['test'] for r in q if r['test']))}")
    print("own data:", dict(Counter((s["use"], s["collection"]) for s in OWN)), "| linked to other patients:", sum(bool(r["other_patients"]) for r in rows), "claims,", len({r["disease_tissue"] for r in rows if r["other_patients"]}), "classes")


if __name__ == "__main__":
    main()
