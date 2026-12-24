"""A597 blind bundles (liver, colon, stomach, oesophagus, thyroid, pancreas): disease against control, human bulk tissue.

Parsing only: no rhythm, correlation or contrast is computed here. Usage: build_liver_gut.py <key> [<key> ...]  (keys: see BUILDERS).
Bundles go to $SCCC_DATA/outputs_bundles/c97_<tissue>_<gse>/ (expr.parquet, meta.csv, bundle.json, PROVENANCE.md, raw/).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import bundle as B  # noqa: E402
import build_common as C  # noqa: E402

num = lambda s: pd.to_numeric(s, errors="coerce")  # noqa: E731


def finish(key, expr, m, *, acc, kind, title, cls, gtex, design, source, notes, tissue):
    """Write the bundle with the A597 schema (B.save + extra fields in bundle.json)."""
    name = f"c97_{key}"
    m = m.copy()
    m["tissue"] = tissue
    m["timepoint"] = np.nan
    m["timepoint"] = m["timepoint"].astype("object")
    if m.person.isna().any() or m.index.duplicated().any():
        raise ValueError("duplicated samples")
    if design == "groups" and m.duplicated(["person", "arm"]).any():
        raise ValueError("more than one sample per person and arm")
    B.save(name, expr, m, acc=acc, disease_class=cls, title=title, kind="log2" if kind == "ratio" else kind, notes=notes)
    p = B.ROOT / name / "bundle.json"
    info = json.loads(p.read_text())
    info.update(name=name, acc=acc, kind=kind, title=title, cls=cls, gtex=gtex, design=design, source=source, notes=notes)
    p.write_text(json.dumps(info, indent=1))
    mm = pd.read_csv(B.ROOT / name / "meta.csv")
    q = [0.01, 0.5, 0.99]
    print(f"  persons case/control: {mm[mm.arm == 'case'].person.nunique()} / {mm[mm.arm == 'control'].person.nunique()}; "
          f"quantiles of values {q}: {np.round(np.nanquantile(expr.to_numpy(float)[:, ::20], q), 2).tolist()}")
    miss = [g for g in B.CLOCK_GENES if g not in expr.columns]
    print("  missing clock genes:", miss, "| arms:", mm.arm.value_counts().to_dict(), flush=True)


def array_series(key, acc, platform=None):
    n = f"c97_{key}"
    d = B.series_matrix(n, acc)
    pl = platform or next(iter(d))
    m, x = d[pl]
    return n, m, x, pl


def arr(n, pl, x):
    return B.array_matrix(n, pl, x)


# ---------------------------------------------------------------- liver
def liver_nafld_gse89632():
    key, acc = "liver_nafld_gse89632", "GSE89632"
    n, m, x, pl = array_series(key, acc)
    d = m["diagnosis"]
    m = m[d.isin(["HC", "SS", "NASH"])]
    m = m.assign(person=m.title.str.extract(r"((?:CL|HLD)-\d+)")[0], arm=np.where(m.diagnosis == "HC", "control", "case"),
                 condition=m.diagnosis.map({"HC": "healthy control", "SS": "simple steatosis", "NASH": "NASH"}),
                 severity=num(m["nafld activity score"]), age=num(m["age (y)"]), sex=m["gender"])
    finish(key, arr(n, pl, x.loc[:, m.index]), m, acc=acc, kind="log2", cls="fatty liver", gtex="Liver", design="groups", source="differs",
           title="Hepatic gene expression in NAFLD (simple steatosis, NASH) and healthy controls, Illumina HT-12",
           tissue="liver biopsy", notes="Cases: biopsy-proven simple steatosis (20) and NASH (19); controls: healthy control liver (24). Collection of healthy controls "
           "(by whom, which operation) not verified from the record, marked 'differs' as a precaution. Controls are living-donor livers (ids HLD-n), cases patients (CL-n). Person from sample title.")


def liver_nafld_gse48452():
    key, acc = "liver_nafld_gse48452", "GSE48452"
    n, m, x, pl = array_series(key, acc)
    after = m.source_name_ch1.str.contains("after surgery", case=False)
    m = m[~after & m.group.isin(["Control", "Nash", "Steatosis"])]
    m = m.assign(person=m.title.str.extract(r"(A\d+-\d+)")[0], arm=np.where(m.group == "Control", "control", "case"),
                 condition=m.group.map({"Control": "control", "Nash": "NASH", "Steatosis": "steatosis"}), severity=num(m.nas),
                 age=num(m.age), sex=m.sex)
    m = m[~m.duplicated("person")]
    finish(key, arr(n, pl, x.loc[:, m.index]), m, acc=acc, kind="log2", cls="fatty liver", gtex="Liver", design="groups", source="same",
           title="Liver biopsies of control, healthy obese, steatosis and NASH patients (Affymetrix HuGene 1.1 ST)",
           tissue="liver biopsy", notes="Cases: steatosis and NASH before any bariatric surgery; controls: group 'Control' (lean). 'Healthy obese' (obese without "
           "steatosis, 27) and all after-surgery samples dropped. Persons taken from the title id. Control biopsies' collection (intra-operative) as "
           "stated in the group names; not verified from the full record.")


def liver_nafld_gse49541():
    key, acc = "liver_nafld_gse49541", "GSE49541"
    n, m, x, pl = array_series(key, acc)
    adv = m.stage.str.startswith("advanced")
    m = m.assign(person=m.title.str.extract(r"(\d+)$")[0], arm=np.where(adv, "case", "control"),
                 condition=np.where(adv, "NAFLD advanced fibrosis (stage 3-4)", "NAFLD mild fibrosis (stage 0-1)"),
                 severity=np.where(adv, 3.5, 0.5))
    finish(key, arr(n, pl, x), m, acc=acc, kind="log2", cls="liver fibrosis (NAFLD)", gtex="Liver", design="groups", source="same",
           title="NAFLD liver biopsies, advanced against mild fibrosis (Affymetrix U133 Plus 2)", tissue="liver biopsy",
           notes="NO healthy control: all 72 patients have NAFLD; control = mild fibrosis (stage 0-1, 40), case = advanced fibrosis (stage 3-4, 32).")


def liver_nafld_gse126848():
    key, acc = "liver_nafld_gse126848", "GSE126848"
    n, m, _, _ = array_series(key, acc)
    x = B.ncbi_counts(n, acc)
    m = m[m.disease.isin(["healthy", "NAFLD", "NASH"])]
    m = m.assign(person=m.title, arm=np.where(m.disease == "healthy", "control", "case"),
                 condition=m.disease.map({"healthy": "healthy normal-weight", "NAFLD": "NAFL", "NASH": "NASH"}), sex=m.gender)
    finish(key, x, m, acc=acc, kind="counts", cls="fatty liver", gtex="Liver", design="groups", source="differs",
           title="Liver needle biopsy RNA-seq: healthy, obese, NAFL and NASH (NCBI counts)", tissue="liver biopsy",
           notes="Cases: NAFL (15) and NASH (16); controls: healthy normal-weight (14). Obese without NAFLD (12) dropped. Controls were obtained from "
           "liver needle biopsies like cases per GEO source name; whether healthy volunteers were biopsied in the same clinic not verified.")


def liver_hcv_cirrhosis_gse14323():
    key, acc = "liver_cirrhosis_gse14323", "GSE14323"
    n, m, x, pl = array_series(key, acc, "GPL571")
    m = m[m.tissue.isin(["Normal", "cirrhosis"])]
    m = m.assign(person=m.title, arm=np.where(m.tissue == "Normal", "control", "case"),
                 condition=np.where(m.tissue == "Normal", "normal liver", "HCV-associated cirrhosis (no HCC in this sample)"))
    finish(key, arr(n, pl, x.loc[:, m.index]), m, acc=acc, kind="log2", cls="cirrhosis (hepatitis C)", gtex="Liver", design="groups", source="differs",
           title="Liver tissue of normal, HCV cirrhosis and HCV-HCC patients (Affymetrix HG-U133A 2.0)", tissue="liver (surgical or biopsy)",
           notes="Only the GPL571 samples: cirrhosis without HCC (41) against normal liver (19). Cirrhosis-adjacent-to-HCC ('cirrhosisHCC') and HCC samples "
           "dropped. Normal tissue source (donor or resection margin) not verified; person = sample title (no patient id in record; same person in "
           "two classes cannot be excluded but titles differ).")


def liver_hcv_cirrhosis_gse6764():
    key, acc = "liver_cirrhosis_gse6764", "GSE6764"
    n, m, x, pl = array_series(key, acc)
    s = m.source_name_ch1
    m = m[s.str.contains("normal liver tissue") | s.str.contains("cirrhotic liver tissue")]
    case = m.source_name_ch1.str.contains("cirrhotic")
    m = m.assign(person=m.title, arm=np.where(case, "case", "control"),
                 condition=np.where(case, "HCV cirrhosis", "normal liver"))
    finish(key, arr(n, pl, x.loc[:, m.index]), m, acc=acc, kind="log2", cls="cirrhosis (hepatitis C)", gtex="Liver", design="groups", source="differs",
           title="HCV-related cirrhosis and normal liver (Affymetrix U133 Plus 2; series also holds dysplastic nodules and HCC)", tissue="liver (surgical)",
           notes="Cirrhotic liver (13: 10 labelled 'cirrhotic liver tissue' and 3 'from patients without HCC'; whether the 10 come from HCC patients is not "
           "stated) against normal liver (10); dysplastic, early and advanced HCC samples dropped. Normal liver likely from donors or resections (not verified).")


def liver_ah_gse142530():
    key, acc = "liver_ah_gse142530", "GSE142530"
    n, m, _, _ = array_series(key, acc)
    x = B.ncbi_counts(n, acc)
    d = m["disease state"]
    m = m[d.isin(["Normal", "Alcoholic Hepatitis"])]
    m = m.assign(person=m.title, arm=np.where(m["disease state"] == "Normal", "control", "case"),
                 condition=m["disease state"].map({"Normal": "normal liver", "Alcoholic Hepatitis": "severe alcoholic hepatitis"}))
    finish(key, x, m, acc=acc, kind="counts", cls="alcoholic hepatitis", gtex="Liver", design="groups", source="differs",
           title="Liver biopsy RNA-seq: severe alcoholic hepatitis, alcohol-related cirrhosis, normal liver (NCBI counts)", tissue="liver biopsy",
           notes="Severe AH (10) against normal liver (12); alcohol-related cirrhosis (6) dropped. Normal liver origin (donor liver, surgical margin) not "
           "verified. Person = sample title.")


def liver_ba_gse46960():
    key, acc = "liver_biliary_atresia_gse46960", "GSE46960"
    n, m, x, pl = array_series(key, acc)
    m = m[m.condition.isin(["Biliary Atresia", "Diseased control", "Normal control"])]
    case = m.condition == "Biliary Atresia"
    m = m.assign(person=m.title.str.extract(r"_([A-Za-z0-9]+)$")[0], arm=np.where(case, "case", "control"), condition=m.condition,
                 age=num(m["age of biopsy"].str.extract(r"([\d.]+)")[0]))
    finish(key, arr(n, pl, x.loc[:, m.index]), m, acc=acc, kind="log2", cls="biliary atresia", gtex="Liver", design="groups", source="differs",
           title="Biliary atresia liver biopsies against other cholestasis and deceased-donor controls (Affymetrix HuGene 1.0 ST)", tissue="liver biopsy",
           notes="PAEDIATRIC (infants at diagnosis; GTEx liver is adult). Control = 14 'diseased controls' (intrahepatic cholestasis of other cause) + 7 "
           "'normal controls' (deceased-donor children); separable via the condition column. The 10 pooled adult-donor internal-control chips dropped. "
           "Biliary atresia 64.")


# ---------------------------------------------------------------- colon
def _colon(key, acc, builder_meta, *, kind="log2", platform=None, **kw):
    n, m, x, pl = array_series(key, acc, platform)
    m = builder_meta(m)
    if kind == "ratio":
        e = C.ratio_matrix(n, pl, x.loc[:, m.index])
    else:
        e = arr(n, pl, x.loc[:, m.index])
    finish(key, e, m, acc=acc, kind=kind, tissue="colon mucosal biopsy", gtex="Colon - Transverse", **kw)


def colon_uc_gse87466():
    def f(m):
        return m.assign(person=m.subject, arm=np.where(m.disease.str.startswith("Normal"), "control", "case"),
                        condition=m.disease, severity=m.diseaseextent.replace("--", np.nan), age=num(m.age))
    _colon("colon_uc_gse87466", "GSE87466", f, cls="ulcerative colitis", design="groups", source="same",
           title="Colonic mucosal biopsies of ulcerative colitis and normal controls (Affymetrix U133 Plus 2)",
           notes="UC (87) against normal (21). Biopsy site within colon not given in the record used; transverse chosen as the GTEx label for mucosal biopsy. "
           "Treatment status of UC patients not stated (a fraction is probably treated; not verified).")


def colon_uc_gse75214():
    def f(m):
        m = m[(m.tissue == "colon") & ((m.disease == "control") | ((m.disease == "ulcerative colitis") & (m["disease activity"] == "active")))]
        return m.assign(person=m.title, arm=np.where(m.disease == "control", "control", "case"),
                        condition=np.where(m.disease == "control", "healthy control colon", "active ulcerative colitis, inflamed colon"))
    _colon("colon_uc_gse75214", "GSE75214", f, cls="ulcerative colitis", design="groups", source="same",
           title="Colonic mucosa: active ulcerative colitis against healthy controls (Affymetrix HuGene 1.0 ST)",
           notes="Colon only: active UC (74 inflamed) against healthy control colon (11). Inactive UC and Crohn's dropped; ileum dropped. GSE59071 is the "
           "colon subset of the same samples and is NOT bundled. Persons = sample (no patient id in record; one sample per title).")


def colon_uc_gse38713():
    def f(m):
        s = m.source_name_ch1
        keep = s.str.contains("non-inflammatory control") | s.str.contains("active disease \\(involved")
        m = m[keep]
        ctrl = m.source_name_ch1.str.contains("control")
        return m.assign(person=m.title, arm=np.where(ctrl, "control", "case"),
                        condition=np.where(ctrl, "non-inflammatory control", "active ulcerative colitis, involved mucosa"),
                        age=num(m["age (years)"]), sex=m.gender, batch=np.nan)
    _colon("colon_uc_gse38713", "GSE38713", f, cls="ulcerative colitis", design="groups", source="same",
           title="Colonic mucosa of ulcerative colitis (active, involved), remission and controls (Affymetrix U133 Plus 2)",
           notes="Active UC involved mucosa (15) against non-inflammatory controls (13); remission (8) and non-involved mucosa of active UC (7) dropped. "
           "UC patients are on treatment (azathioprine 15, 5-ASA 12, steroids 1 in the whole series), i.e. not untreated.")


def colon_uc_gse47908():
    def f(m):
        m = m[m["disease state"].isin(["control", "left-sided coltis", "pancolitis"])]
        return m.assign(person=m.title, arm=np.where(m["disease state"] == "control", "control", "case"),
                        condition=m["disease state"].replace({"left-sided coltis": "UC left-sided colitis", "pancolitis": "UC pancolitis"}))
    _colon("colon_uc_gse47908", "GSE47908", f, cls="ulcerative colitis", design="groups", source="same",
           title="Colonic mucosa (left colon) of ulcerative colitis and controls (Affymetrix U133 Plus 2)",
           notes="Left-sided colitis (20) and pancolitis (19) against controls (15); UC-associated dysplasia (6) dropped. All biopsies from the left colon "
           "(sigmoid would fit GTEx Colon - Sigmoid; transverse kept by the rule for mucosal biopsy). Treatment not stated.")


def colon_ibd_gse4183():
    def f(m):
        k = m.title.str.extract(r"colon_(normal|IBD)_(\d+)")
        m = m[k[0].notna()].copy()
        k = k.loc[m.index]
        return m.assign(person=k[1], arm=np.where(k[0] == "normal", "control", "case"),
                        condition=np.where(k[0] == "normal", "normal colon", "inflammatory bowel disease (colon, type not given)"))
    _colon("colon_ibd_gse4183", "GSE4183", f, cls="inflammatory bowel disease", design="groups", source="same",
           title="Colon biopsies of IBD, adenoma, colorectal cancer and normal (Affymetrix U133 Plus 2)",
           notes="IBD (15, UC/CD not separated in record) against normal (8); adenoma and CRC samples dropped. The IBD biopsies may be from inflamed mucosa.")


def colon_uc_gse11223():
    def f(m):
        m = m[(m.anatomic_location == "sigmoid colon")].copy()
        m = m.assign(person=m.patient, arm=np.where(m.disease == "Normal", "control", "case"), batch=m.run_date,
                     condition=m.disease + " " + m.inflammation_status.str.lower() + " sigmoid colon")
        m = m[((m.arm == "control") & (m.inflammation_status == "Uninflamed")) | ((m.arm == "case") & (m.inflammation_status == "Inflamed"))]
        return m[~m.duplicated(["person", "arm"])]
    n, m, x, pl = array_series("colon_uc_gse11223", "GSE11223")
    m = f(m)
    e = C.ratio_matrix(n, pl, x.loc[:, m.index])
    finish("colon_uc_gse11223", e, m, acc="GSE11223", kind="ratio", tissue="sigmoid colon mucosal biopsy", gtex="Colon - Sigmoid", cls="ulcerative colitis",
           design="groups", source="same", title="Sigmoid colon: inflamed ulcerative colitis against normal, two-colour arrays against a universal reference",
           notes="Two-colour log ratios against Stratagene Universal Human Reference (kind ratio, not log2 intensity): levels are relative to the reference. "
           "Sigmoid colon, one sample per patient; case = inflamed UC sigmoid, control = normal uninflamed sigmoid. Batch = run date.")


def colon_ibd_gse179285():
    n, m, x, pl = array_series("colon_ibd_gse179285", "GSE179285")
    m = m[(m.tissue == "Colon") & (((m.diagnosis == "Healthy control")) | ((m.diagnosis != "Healthy control") & (m.inflammation == "Inflamed")))].copy()
    m = m.assign(person=m.title.str.split("_").str[0], arm=np.where(m.diagnosis == "Healthy control", "control", "case"),
                 condition=m.diagnosis + ", " + m.inflammation.str.lower() + " colon", sex=m.sex.replace("not determined", np.nan))
    m = m[~m.duplicated(["person", "arm"])]
    e = C.ratio_matrix(n, pl, x.loc[:, m.index])
    finish("colon_ibd_gse179285", e, m, acc="GSE179285", kind="ratio", tissue="colon mucosal biopsy", gtex="Colon - Transverse", cls="inflammatory bowel disease",
           design="groups", source="same", title="Colon biopsies, inflamed UC and Crohn's colitis against healthy controls, two-colour vs universal reference",
           notes="Two-colour log ratios against a universal reference (kind ratio). Case = inflamed colon of UC or Crohn's patients, control = healthy "
           "control colon (sites: sigmoid or ascending/descending, pooled). One sample per person (first in series order). Batch column from record.")


def colon_ibd_gse165512():
    key, acc = "colon_ibd_gse165512", "GSE165512"
    n, m, _, _ = array_series(key, acc)
    x = B.ncbi_counts(n, acc)
    m = m[m.tissue == "colon"]
    healthy = m["disease state"] == "Healthy"
    m = m.assign(person=m.title, arm=np.where(healthy, "control", "case"), condition=m["disease state"].replace({"Chrohn's Disease": "Crohn's disease"}))
    finish(key, x, m, acc=acc, kind="counts", tissue="colon mucosal biopsy", gtex="Colon - Transverse", cls="inflammatory bowel disease", design="groups",
           source="same", title="Colon biopsies, UC and Crohn's against healthy, RNA-seq (NCBI counts)",
           notes="Colon only (ileum dropped): UC (40) and Crohn's (40) against healthy (35). Biopsy site and inflammation state not in the series-matrix "
           "record; person = sample title (no separate patient id, repeats cannot be excluded).")


def colon_uc_gse107499():
    key, acc = "colon_uc_gse107499", "GSE107499"
    n, m, x, pl = array_series(key, acc)
    m = m.assign(person=m["patient id"], loc=m["tissue location"], st=m["tissue state"])
    rows = []
    for p, g in m.groupby("person"):
        les, non = g[g.st == "Lesional"], g[g.st == "Non-lesional"]
        if len(les) == 0 or len(non) == 0:
            continue
        common = sorted(set(les["loc"]) & set(non["loc"]))
        if common:
            a, b = les[les["loc"] == common[0]].index[0], non[non["loc"] == common[0]].index[0]
        else:
            a, b = les.index[0], non.index[0]
        rows += [(a, p, "case"), (b, p, "control")]
    sel = pd.DataFrame(rows, columns=["gsm", "person", "arm"]).set_index("gsm")
    mm = m.loc[sel.index].assign(person=sel.person, arm=sel.arm, condition=np.where(sel.arm == "case", "UC lesional colon", "UC non-lesional colon"),
                                 age=num(m["age"].loc[sel.index]), sex=m["sex"].loc[sel.index], batch=m["hospital site"].loc[sel.index])
    finish(key, arr(n, pl, x.loc[:, mm.index]), mm, acc=acc, kind="log2", tissue="colon mucosal biopsy", gtex="Colon - Transverse", cls="ulcerative colitis",
           design="pairs", source="same", title="Ulcerative colitis lesional and non-lesional colon biopsies of the same patients (Affymetrix HuGene 2.0 ST)",
           notes="Pairs: per patient one lesional and one non-lesional biopsy, same colon segment when available (else the first of each; segments are in "
           "the 'tissue location' of the record, not carried here). 13 patients, 12 with both states. Patients are on treatment (not stated). Batch = hospital site.")


# ---------------------------------------------------------------- stomach
def stomach_hp_gse60427():
    key, acc = "stomach_gastritis_gse60427", "GSE60427"
    n, m, x, pl = array_series(key, acc)
    g = m["gastritis grade"]
    m = m[g.isin(["normal", "mild", "severe"])]
    m = m.assign(person=m.title, arm=np.where(m["gastritis grade"] == "normal", "control", "case"), batch=m.country, age=num(m.age), sex=m.gender,
                 condition=np.where(m["gastritis grade"] == "normal", "H. pylori-negative normal epithelium", "H. pylori-positive " + m["gastritis grade"] + " gastritis"),
                 severity=m["gastritis grade"].map({"normal": 0, "mild": 1, "severe": 2}))
    finish(key, arr(n, pl, x.loc[:, m.index]), m, acc=acc, kind="log2", tissue="gastric epithelium biopsy", gtex="Stomach", cls="Helicobacter gastritis",
           design="groups", source="same", title="Gastric epithelium of Bhutan and Dominican Republic donors: H. pylori gastritis grades (Agilent)",
           notes="H. pylori-positive mild (8) and severe (8) gastritis against H. pylori-negative normal (8); intestinal metaplasia (8) dropped. Two "
           "populations (batch = country, 4 per grade each). Stomach region (antrum/corpus) not stated. Person = sample title. GSE60662 (4 per group) "
           "looks like a subset and is not bundled.")


def stomach_hp_gse5081():
    key, acc = "stomach_hp_gse5081", "GSE5081"
    n, m, x, pl = array_series(key, acc)
    t = m.tissue
    m = m[t.isin(["HP+ erosive gastritis, non-erosive site", "HP- erosive gastritis, non-erosive site"])]
    pos = m.tissue.str.startswith("HP+")
    m = m.assign(person=m.title, arm=np.where(pos, "case", "control"), condition=np.where(pos, "H. pylori-positive, non-erosive site", "H. pylori-negative erosive gastritis, non-erosive site"),
                 age=num(m.age), sex=m.gender)
    finish(key, arr(n, pl, x.loc[:, m.index]), m, acc=acc, kind="log2", tissue="gastric biopsy", gtex="Stomach", cls="Helicobacter gastritis", design="groups",
           source="same", title="Gastric biopsies of H. pylori-positive and -negative patients with erosive gastritis (Affymetrix U133 Plus 2)",
           notes="Control is NOT healthy: H. pylori-negative patients who have erosive gastritis (non-erosive site sampled), against H. pylori-positive ones "
           "(8 / 8). Erosion-site biopsies dropped. Person = sample title (the 'sample N' label; sites of one patient may not be linked).")


# ---------------------------------------------------------------- oesophagus
def eso_eoe_gse113341():
    key, acc = "eso_eoe_gse113341", "GSE113341"
    n, m, _, _ = array_series(key, acc)
    x = B.ncbi_counts(n, acc)
    case = m["eoe diagnosis"] == "EoE"
    m = m.assign(person=m.title, arm=np.where(case, "case", "control"), condition=np.where(case, "eosinophilic oesophagitis", "control"),
                 severity=num(m["eosinophils per high powered field"]), sex=m.sex)
    finish(key, x, m, acc=acc, kind="counts", tissue="oesophageal mucosal biopsy", gtex="Esophagus - Mucosa", cls="eosinophilic oesophagitis", design="groups",
           source="same", title="Oesophageal biopsies, paediatric EoE (10) and controls (10), RNA-seq (NCBI counts)",
           notes="Paediatric (ages in titles/file names, children). Controls are children biopsied and found normal (GEO 'control'); EoE ones may be on treatment "
           "(not stated). Person = title.")


def eso_eoe_gse184182():
    key, acc = "eso_eoe_gse184182", "GSE184182"
    n, m, x, pl = array_series(key, acc)
    case = m["pathological state"].str.contains("patient")
    m = m.assign(person=m.individual, arm=np.where(case, "case", "control"), condition=np.where(case, "eosinophilic oesophagitis", "control"), sex=m.sex)
    finish(key, arr(n, pl, x), m, acc=acc, kind="log2", tissue="oesophageal biopsy", gtex="Esophagus - Mucosa", cls="eosinophilic oesophagitis", design="groups",
           source="same", title="Oesophageal biopsies, EoE patients (10) and controls (10) (Affymetrix HuGene 2.0 ST)",
           notes="Platform GPL21185 (probes to symbol through GEO annotation). Biopsy site, age and treatment not stated in the record.")


def _eso_counts(key, acc, f, **kw):
    n, m, _, _ = array_series(key, acc)
    x = B.ncbi_counts(n, acc)
    m = f(m)
    finish(key, x, m, acc=acc, kind="counts", tissue="oesophageal mucosal biopsy", gtex="Esophagus - Mucosa", design="groups", **kw)


def _xlsx(n, acc, fname, sym, how):
    """Series-level xlsx (genes x samples) -> samples x symbols; the file is only parsed."""
    f = B.fetch(n, f"{B.GEO}/series/{B.folder(acc)}/{acc}/suppl/{fname}")
    t = pd.read_excel(f)
    x = t.set_index(sym).drop(columns=[c for c in t.columns if not str(c)[:2].isalnum() or c == sym], errors="ignore")
    return t, x


def eso_ee_gse190027():
    key, acc = "eso_reflux_gse190027", "GSE190027"
    n, m, _, _ = array_series(key, acc)
    t, _ = _xlsx(n, acc, "GSE190027_FPKM_EE_vs_HC.xlsx", "gene_name", "max")
    cols = [c for c in t.columns if str(c).startswith(("RE", "HC")) and str(c)[2:].isdigit() or (str(c).startswith("HC") and str(c)[2:].isdigit())]
    cols = [c for c in cols if c not in ("RE", "HC")]
    x = t[cols].apply(pd.to_numeric, errors="coerce").astype(np.float32)
    x.index = B._symbols(t.gene_name.fillna(""))
    x = B._collapse(x.T, "sum")        # FPKM of one symbol summed over Ensembl ids
    num_ = m.title.str.extract(r"(\d+)$")[0]
    ee = m.disease == "Erosive Esophagitis"
    col = np.where(ee, "RE", "HC") + num_
    x.index = x.index.astype(str)
    x = x.loc[col]
    x.index = m.index
    m = m.assign(person=m.title, arm=np.where(ee, "case", "control"),
                 condition=np.where(ee, "erosive esophagitis (treatment-naive)", "healthy control"))
    finish(key, x, m, acc=acc, kind="tpm", tissue="oesophageal mucosal biopsy", gtex="Esophagus - Mucosa", design="groups", cls="reflux oesophagitis", source="same",
           title="Oesophageal biopsies of treatment-naive erosive esophagitis (8) and healthy controls (8), FPKM (series xlsx)",
           notes="FPKM from the series xlsx, genes by gene_name (summed per symbol over Ensembl ids; FPKM kept, called tpm). Sample columns RE1-8 and HC1-8 "
           "matched to titles by number (GEO does not state the mapping). Control = healthy volunteers; biopsy site, age and sex not in the record.")


def _eso_xlsx(key, acc, fname, label, **kw):
    n, m, _, _ = array_series(key, acc)
    t, _ = _xlsx(n, acc, fname, "symbol", "sum")
    x = t.drop(columns=["Feature", "baseMean", "symbol", "entrez"], errors="ignore").apply(pd.to_numeric, errors="coerce").astype(np.float32)
    x.index = B._symbols(t.symbol.fillna(""))
    x = B._collapse(x.T, "sum")
    d = m.description
    if not d.isin(x.index).all():
        raise ValueError("samples without a column")
    x = x.loc[d.values]
    x.index = m.index
    case = m.health == "Disease"
    m = m.assign(person=m.title, arm=np.where(case, "case", "control"), condition=np.where(case, "eosinophilic oesophagitis", "control"))
    finish(key, x, m, acc=acc, kind="counts", tissue="oesophageal mucosal biopsy", gtex="Esophagus - Mucosa", design="groups", cls="eosinophilic oesophagitis",
           source="same", **kw)


def eso_eoe_gse242303():
    _eso_xlsx("eso_eoe_gse242303", "GSE242303", "GSE242303_Countsraw_peds.xlsx", "peds", title="Oesophageal biopsies, paediatric eosinophilic oesophagitis and controls, RNA-seq (series xlsx counts)",
              notes="PAEDIATRIC (per the series title). Raw counts from the series xlsx, columns matched to samples via the GEO 'description' (PedRNAseq id); "
              "extra 'GH-*' columns not in GEO dropped. Origin of controls, treatment and site not in the record. Overlap with other EoE cohorts not excluded.")


def eso_eoe_gse242300():
    _eso_xlsx("eso_eoe_gse242300", "GSE242300", "GSE242300_Countsraw_adults.xlsx", "adult", title="Oesophageal biopsies, adult eosinophilic oesophagitis and controls, RNA-seq (series xlsx counts)",
              notes="Adult (per the series title). 9 cases against 14 controls. Raw counts from the series xlsx, columns matched to samples via the GEO "
              "'description' (AdultRNAseq id). Origin of controls, treatment and site not in the record. Overlap with other EoE cohorts not excluded.")


def eso_reflux_gse226303():
    def f(m):
        g = m.group.str.replace(r"\(.*\)", "", regex=True).str.strip()
        g = g.replace({"Erosive reflux disease": "ERD", "Nonerosive reflux disease": "NERD", "Functional heartburn": "FH", "healthy control": "HC"})
        m = m.assign(g=g)
        m = m[m.g.isin(["ERD", "NERD", "HC"])]
        return m.assign(person=m.title.str.replace(r"\s*\[.*\]", "", regex=True) + "_" + m.title.str.extract(r"\[(.*)\]")[0].fillna(""),
                        arm=np.where(m.g == "HC", "control", "case"),
                        condition=m.g.map({"ERD": "erosive reflux disease", "NERD": "non-erosive reflux disease", "HC": "healthy control"}), sex=m.genotype)
    _eso_counts("eso_reflux_gse226303", "GSE226303", f, cls="reflux disease", source="same",
                title="Oesophageal mucosa of reflux disease (ERD, NERD) and healthy controls, RNA-seq (NCBI counts)",
                notes="Cases ERD and NERD against healthy controls; functional heartburn and Barrett's dropped. 'cell type: squamous epithelial' in the record, "
                "the biopsies are mucosa (not stated whether epithelium was separated). Sex given under the record's key 'genotype'. Person = title + initials code.")


def eso_barrett_gse28302():
    key, acc = "eso_barrett_gse28302", "GSE28302"
    n, m, x, pl = array_series(key, acc)
    t = m["tissue type"]
    m = m[t.isin(["normal esophageal squamous", "Barrett's esophagus (without dysplasia)"])]
    ctrl = m["tissue type"].str.startswith("normal")
    m = m.assign(person=m["individual id"], arm=np.where(ctrl, "control", "case"), condition=np.where(ctrl, "normal squamous oesophagus", "Barrett's oesophagus without dysplasia"),
                 age=num(m["subject age (years)"]), sex=m["subject gender"])
    e = arr(n, pl, x.loc[:, m.index])
    e = np.log2(e)   # the record: lowess-normalised to the per-chip median, linear ratio (median ~1, floor 0.01), so log2 taken here
    finish(key, e, m, acc=acc, kind="ratio", tissue="oesophageal biopsy (whole)", gtex="Esophagus - Mucosa", cls="Barrett's oesophagus",
           design="groups", source="same", title="Whole oesophageal biopsies: normal squamous, Barrett's and adenocarcinoma (Illumina)",
           notes="Barrett's without dysplasia (22) against normal squamous (9); adenocarcinoma dropped. Whole biopsy: Barrett's epithelium is columnar, so "
           "the contrast changes cell composition. Control source (patients with reflux symptoms or healthy) not verified. Not GSE26886. The deposited values are linear and centred near 1 for every gene (GeneSpring median normalisation, per gene across samples probably): kind ratio, log2 applied here, gene levels are not comparable between genes.")


BUILDERS = {f.__name__: f for f in [
    liver_nafld_gse89632, liver_nafld_gse48452, liver_nafld_gse49541, liver_nafld_gse126848, liver_hcv_cirrhosis_gse14323,
    liver_hcv_cirrhosis_gse6764, liver_ah_gse142530, liver_ba_gse46960, colon_uc_gse87466, colon_uc_gse75214, colon_uc_gse38713,
    colon_uc_gse47908, colon_ibd_gse4183, colon_uc_gse11223, colon_ibd_gse179285, colon_ibd_gse165512, colon_uc_gse107499,
    stomach_hp_gse60427, stomach_hp_gse5081, eso_eoe_gse113341, eso_eoe_gse184182, eso_ee_gse190027, eso_reflux_gse226303,
    eso_eoe_gse242303, eso_eoe_gse242300, eso_barrett_gse28302]}

if __name__ == "__main__":
    for k in sys.argv[1:] or list(BUILDERS):
        print("==", k, flush=True)
        try:
            BUILDERS[k]()
        except Exception as e:  # keep going: report, do not hide
            import traceback
            traceback.print_exc()
            print("FAILED", k, repr(e), flush=True)
