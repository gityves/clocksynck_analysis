"""Bundles: endometriosis (GSE51981 endometrium; GSE141549 endometrium, peritoneum and lesions; local files). Menstrual cycle phase is the batch."""
import hashlib
import numpy as np, pandas as pd
import bundle as B, build_common as C

D = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/endometrium_gse51981/"

# ---- GSE51981
n = "endometriosis_gse51981"
C.use_local(n, [D + "GSE51981_series_matrix.txt.gz"])
(m, x), = B.series_matrix(n, "GSE51981").values()
endo = m["endometriosis/no endometriosis"] == "Endometriosis"
phase = m.tissue.str.replace(" Endometrial tissue", "", regex=False).replace("Unknown", np.nan)
sev = m["endometriosis severity"].map({"Minimal/Mild": 1, "Moderate/Severe": 2})
cond = np.where(endo, "endometriosis", np.where(m["presence or absence of uterine/pelvic pathology"].str.startswith("No"), "no pathology", "other uterine/pelvic pathology"))
m = m.assign(person="woman_" + m.title.astype(str), tissue="endometrium", arm=np.where(endo, "case", "control"), condition=cond, severity=sev, batch=phase,
             cycle_phase=phase)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE51981", disease_class="endometriosis", kind="log2",
       title="Endometrium of women with and without endometriosis, by cycle phase",
       notes="One endometrial biopsy per woman (title = running id). batch = menstrual cycle phase (proliferative, early/mid/late secretory), the main confounder: "
             "check arm balance per phase. Severity: minimal/mild 1, moderate/severe 2 (cases only; stage not given for some). Controls include women with other uterine/pelvic "
             "pathology (condition). No age/sex/BMI/medication in GEO. Single array platform.")

# ---- GSE141549
n = "endometriosis_gse141549"
link = pd.read_excel(D + "GSE141549_Sample_link.xlsx", header=None).iloc[1:]
sl = {}
for _, r in link.iterrows():
    for v in r.iloc[1:].dropna():
        sl[str(v).replace(" Replicate", "").strip()] = str(r.iloc[0]).replace(" ", "_")
files = [D + "GSE141549-GPL10558_series_matrix.txt.gz", D + "GSE141549-GPL13376_series_matrix.txt.gz", D + "GSE141549_Sample_link.xlsx",
         D + "derived/GSE141549_HT12.parquet", D + "derived/GSE141549_WG6.parquet"]
C.use_local(n, files)
ms, es = [], []
for plat, f in (("GPL10558", "GSE141549_HT12.parquet"), ("GPL13376", "GSE141549_WG6.parquet")):
    p = pd.read_parquet(D + "derived/" + f)
    g = p.pop("ILMN_Gene").astype(str).str.upper()
    p.index = g
    p = p.T.astype(np.float32)
    p.columns = B._symbols(p.columns)
    p = B._collapse(p, "max")
    mm = B.series_matrix(n, "GSE141549")[plat][0]
    key = dict(zip(mm.title, mm.index))
    p.index = p.index.map(key)
    p = p[p.index.notna()]
    mm = mm.loc[p.index].assign(platform=plat)
    ms.append(mm); es.append(p)
m = pd.concat(ms); genes = sorted(set(es[0].columns) & set(es[1].columns)); x = pd.concat([e[genes] for e in es])
desc, ph = m.description, m["cycle phase"].replace({"unknown": np.nan, "No disease": np.nan})
tis = m.tissue.str.replace(" Replicate", "", regex=False)
ctl_endo = desc.str.startswith("Control")
pat_perit = desc.str.contains("Patient peritoneum")
lesion = ~desc.str.startswith(("Control", "Patient"))
arm = np.where(lesion | (desc.str.startswith("Patient endometrium")), "case", "control")
stage = pd.to_numeric(m["disease stage"], errors="coerce")
key = m.title.str.replace(" Replicate", "", regex=False).str.extract(r"^(SAMPLE \d+)")[0]
slmap = {k.split(" ")[0] + " " + k.split(" ")[1]: v for k, v in sl.items()}
person = key.map(slmap).fillna("woman_" + key.str.replace(" ", "_"))
m = m.assign(person=person, tissue=tis, arm=arm, condition=np.where(ctl_endo, "healthy control endometrium", np.where(desc.str.startswith("Patient"), "endometriosis patient " + tis.str.lower(), "endometriosis lesion: " + tis.str.lower())),
             severity=stage, age=pd.to_numeric(m.age, errors="coerce"), batch=ph, cycle_phase=ph, medication=(m["cycle phase"] == "medication").astype(int))
B.save(n, x, m, acc="GSE141549", disease_class="endometriosis", kind="log2",
       title="Endometrium, peritoneum and endometriosis lesions (ovarian, peritoneal, deep infiltrating) with healthy controls",
       notes="Values from the authors' normalised supplementary tables (two Illumina platforms merged on common symbols; `platform` column; gene symbols as given, some "
             "Excel-mangled). Person = sample-link id (SL nnn) from GEO's Sample_link table, linking several tissues of one woman; samples not in the link table get "
             "their own id. arm: lesions and patient endometrium = case; patient peritoneum (uninvolved) and healthy control endometrium = control: contrast by `tissue`. "
             "batch = cycle phase (proliferative, secretory, menstruation; 'medication' = hormone treatment, NaN = unknown), the main confounder, and healthy controls "
             "are mostly cycle-matched only in part. Severity = rASRM stage (cases). Age given. Replicates share person and tissue. Healthy control endometria are all on platform GPL13376 (WG-6), so arm is partly confounded with platform in the endometrium contrast (HT-12 has patients only).")
