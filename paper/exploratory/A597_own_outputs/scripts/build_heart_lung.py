"""A597 blind bundles (heart, lung, artery): disease against control, human bulk tissue. Parsing only, no clock reading.

Usage: python -I build_heart_lung.py [key ...]   (no key = all). Bundles go to $SCCC_DATA/outputs_bundles/c97_<tissue>_<gse>/.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import bundle as B  # noqa: E402


def done(n, expr, m, *, acc, kind, title, cls, gtex, design, source, notes):
    """Write the bundle (B.save) and add the A597 fields to bundle.json."""
    m = m.copy()
    m["timepoint"] = np.nan
    if "person" not in m:
        m["person"] = m.index
    assert not m.person.duplicated().any() or design == "pairs", "one sample per person and arm"
    B.save(n, expr, m, acc=acc, disease_class=cls, title=title, kind=kind, notes=notes)
    p = B.ROOT / n / "bundle.json"
    d = json.loads(p.read_text())
    d.update(name=n, cls=cls, gtex=gtex, design=design, source=source)
    p.write_text(json.dumps(d, indent=1))


def one(n, acc, k=0):
    return list(B.series_matrix(n, acc).values())[k]


def arr(n, acc, m, x, **kw):
    return B.array_matrix(n, m.platform_id.iloc[0], x)


def num(s):
    return pd.to_numeric(s.astype(str).str.extract(r"(-?\d+\.?\d*)")[0], errors="coerce")


def heart_gse5406():
    n, acc = "c97_heart_gse5406", "GSE5406"
    m, x = one(n, acc)
    case = ~m.title.str.contains("donor|Non-?failing", case=False) & m.source_name_ch1.str.contains("explanted")
    m = m.assign(person=m.index, tissue="left ventricle", arm=np.where(case, "case", "control"),
                 condition=np.where(m.source_name_ch1.str.contains("explanted"),
                                    np.where(m.title.str.contains("Ischemic"), "ischemic cardiomyopathy",
                                             "idiopathic dilated cardiomyopathy"), "unused donor heart"))
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Failing LV (ischemic, idiopathic dilated) at transplant against unused donor hearts",
         cls="heart failure", gtex="Heart - Left Ventricle", design="groups", source="differs",
         notes="Cases explanted at transplantation, controls unused donor hearts (brain-dead donors). Affymetrix U133A (GPL96) RMA from GEO. No age/sex/batch in GEO. One sample per person (GSM = person; "
               "GEO gives no patient ids, duplicates across samples not excluded).")


def heart_gse120895():
    n, acc = "c97_heart_gse120895", "GSE120895"
    m, x = one(n, acc)
    case = m.condition.str.startswith("DCM")
    m = m.assign(person=m.title, tissue="left ventricle endomyocardial biopsy", arm=np.where(case, "case", "control"),
                 condition=np.where(case, "dilated cardiomyopathy (LVEF<45%, NYHA II-III)", "control biopsy"))
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Dilated cardiomyopathy endomyocardial biopsies (47) and controls (8)",
         cls="heart failure", gtex="Heart - Left Ventricle", design="groups", source="differs",
         notes="Endomyocardial biopsies (Charite). Controls are 'control' biopsies (kind not stated in GEO: probably patients without DCM). GEO says a subset of the DCM patients was reported in an "
               "immunoadsorption study (GSE17800, not used here). GPL570 RMA/GEO values.")


def heart_gse116250():
    n, acc = "c97_heart_gse116250", "GSE116250"
    (m, _), = B.series_matrix(n, acc).values()
    case = m.disease != "non-failing"
    m = m.assign(person=m.title, tissue="left ventricle", arm=np.where(case, "case", "control"), condition=m.disease, age=num(m.age), sex=m.sex)
    done(n, B.ncbi_counts(n, acc), m, acc=acc, kind="counts", title="Non-failing, dilated and ischemic cardiomyopathy left ventricles, poly-A RNA-seq",
         cls="heart failure", gtex="Heart - Left Ventricle", design="groups", source="differs",
         notes="Explanted failing hearts (DCM 37, ICM 13) against non-failing donor hearts (14). NCBI GRCh38 counts. Possibly overlaps persons of other left-ventricle series (GSE141910, MAGNet; not checked).")


def heart_gse79962():
    n, acc = "c97_heart_gse79962", "GSE79962"
    m, x = one(n, acc)
    case = ~m.condition.str.contains("nonfailing")
    m = m.assign(person=m.description, tissue="left ventricle free wall", arm=np.where(case, "case", "control"),
                 condition=m.condition.where(case, "non-failing donor heart"))
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Septic cardiomyopathy (post-mortem), ischemic and dilated cardiomyopathy against donor hearts",
         cls="heart failure", gtex="Heart - Left Ventricle", design="groups", source="differs",
         notes="Cases: sepsis post-mortem (20), IHD (11) and DCM (9) pre-transplant; controls 11 donor hearts not suitable for transplant. Mixed case types (see condition). GPL6244 array.")


def heart_gse2240():
    n, acc = "c97_heart_gse2240", "GSE2240"
    m, x = one(n, acc, 0)   # GPL96 half of the U133A+B pair
    af = m.title.str.contains("atrial fibrillation")
    sr = m.title.str.contains("sinus rhythm")
    m = m.loc[af | sr]
    x = x[m.index]
    m = m.assign(person=m.title, tissue="right atrial appendage", arm=np.where(af.loc[m.index], "case", "control"),
                 condition=np.where(af.loc[m.index], "permanent atrial fibrillation", "sinus rhythm"))
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Right atrial appendage of atrial fibrillation (10) and sinus rhythm (20) patients, U133A",
         cls="atrial fibrillation", gtex="Heart - Atrial Appendage", design="groups", source="same",
         notes="Patients in open-heart surgery (valve repair/CABG). Only the U133A half (GPL96) of the U133A+B pair is used; the five left-ventricle donors are left out. No age or sex in GEO.")


def heart_gse135055():
    n, acc = "c97_heart_gse135055", "GSE135055"
    (m, _), = B.series_matrix(n, acc).values()
    m = m.loc[m.library_strategy.eq("RNA-Seq")]
    case = m.source_name_ch1.eq("Heart failure")
    m = m.assign(person=m.title, tissue="left ventricle", arm=np.where(case, "case", "control"),
                 condition=np.where(case, "heart failure (" + m.diagnosis + ")", "healthy donor"), age=num(m.age), sex=m.sex)
    e = B.ncbi_counts(n, acc)
    done(n, e, m, acc=acc, kind="counts", title="Heart failure (21) and healthy donor (9) left ventricle, mRNA-seq",
         cls="heart failure", gtex="Heart - Left Ventricle", design="groups", source="differs",
         notes="Series mixes mRNA-seq and miRNA-seq samples; only RNA-Seq libraries used. Failing hearts (DCM / other) at transplantation, donors not described further. NCBI counts.")


def heart_gse133054():
    import build_common as C
    n, acc = "c97_heart_gse133054", "GSE133054"
    d = B.series_matrix(n, acc)
    m = [v[0] for v in d.values() if v[0].title.str.startswith("h_").any()][0]
    m = m.loc[m.title.str.startswith("h_")].copy()
    f = B.fetch(n, f"{B.GEO}/series/GSE133nnn/GSE133054/suppl/GSE133054_human_heart_tissue_readCount.csv.gz")
    x = pd.read_csv(f, index_col=0).T
    x.columns = x.columns.astype(str)
    s = C.entrez_symbols(n)
    x = x.loc[:, x.columns.isin(s.index)]
    x.columns = B._symbols(s.reindex(x.columns))
    x = B._collapse(x.astype(np.float32), "sum")
    key = m.title.str.replace("h_", "").str.replace("-", "")
    m.index = key.values
    key = pd.Series(key.values, index=key.values)
    case = ~key.str.startswith("NCM")
    m = m.assign(person=key, tissue="heart tissue", arm=np.where(case, "case", "control"), sex="male",
                 condition=np.where(key.str.startswith("HCM"), "hypertrophic cardiomyopathy", np.where(key.str.startswith("HF"), "heart failure", "normal heart")))
    done(n, x, m, acc=acc, kind="counts", title="Human heart tissue: hypertrophic cardiomyopathy (8), heart failure (7), normal (8)",
         cls="heart failure / HCM", gtex="Heart - Left Ventricle", design="groups", source="differs",
         notes="Read counts from the authors' file (Entrez ids mapped to symbols, summed). Cases HCM and HF pooled (condition keeps the type). All male. Chamber not stated in GEO (assumed left ventricle); "
               "origin of normal hearts not described. Samples keyed HF1.. in the count file and h_HF-1.. in GEO (matched by name). Small: 15 cases, 8 controls.")


def lung_gse15197():
    n, acc = "c97_lung_gse15197", "GSE15197"
    m, x = one(n, acc)
    pah = m.title.str.startswith(("PAH", "PHA"))
    ctl = m.title.str.startswith("control")
    m = m.loc[pah | ctl]
    x = x[m.index]
    m = m.assign(person=m.title, tissue="lung", arm=np.where(ctl.loc[m.index], "control", "case"),
                 condition=np.where(ctl.loc[m.index], "normal lung margin of cancer resection", "pulmonary arterial hypertension"))
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Pulmonary arterial hypertension (18) and normal lung (13), Pittsburgh tissue bank",
         cls="pulmonary hypertension", gtex="Lung", design="groups", source="differs",
         notes="PAH lungs (explants, tissue bank) against disease-free margins of cancer resections. The 8 IPF-with-PH samples are left out (IPF done elsewhere). Agilent GPL6480. "
               "Possible shared controls with GSE113439/GSE53408 (same Pittsburgh group), not checked: use at most one of the three if shared.")


def lung_gse113439():
    n, acc = "c97_lung_gse113439", "GSE113439"
    m, x = one(n, acc)
    ctl = m["disease state"].eq("normal control")
    m = m.assign(person=m.title, tissue="lung", arm=np.where(ctl, "control", "case"), condition=m["disease state"])
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Pulmonary arterial hypertension recipient lungs (15) and normal lung tissue (11)",
         cls="pulmonary hypertension", gtex="Lung", design="groups", source="differs",
         notes="Cases recipient organs (IPAH 6, PAH-CHD 4, PAH-CTD 4, CTEPH 1); controls normal tissue flanking lung cancer resections. Possible overlap of controls with GSE15197/GSE53408 not checked. GPL6244.")


def lung_gse53408():
    n, acc = "c97_lung_gse53408", "GSE53408"
    m, x = one(n, acc)
    ctl = m["sample group"].eq("normal control")
    m = m.assign(person=m.title, tissue="lung", arm=np.where(ctl, "control", "case"), condition=m["sample group"])
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Severe pulmonary arterial hypertension (12) and normal lung (11)",
         cls="pulmonary hypertension", gtex="Lung", design="groups", source="differs",
         notes="Series matrix has a reduced probe set (few thousand probes), check clock gene coverage. Controls normal lung (likely margins of cancer resections; not stated). Possible overlap with GSE113439/GSE15197.")


def lung_gse103174():
    n, acc = "c97_lung_gse103174", "GSE103174"
    m, x = one(n, acc)
    case = m.copd.eq("yes")
    m = m.assign(person=m.title, tissue="lung", arm=np.where(case, "case", "control"), condition=np.where(case, "COPD", "no COPD (" + m.group + ")"),
                 age=num(m.age), sex=m.sex, severity=num(m["fev1/fvc"]), batch=m.batch)
    m["smoking_group"] = m.group
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Lung tissue, mild-moderate COPD (37) and no COPD (16), REPOC",
         cls="COPD", gtex="Lung", design="groups", source="same",
         notes="Fresh lung tissue from resections (REPOC). Controls mix never- and current/former smokers (column smoking_group; group NS/FS/CS/S), cases are mostly smokers: smoking is not balanced. Two batches kept in batch. "
               "severity column = FEV1/FVC.")


def lung_gse8581():
    n, acc = "c97_lung_gse8581", "GSE8581"
    m, x = one(n, acc)
    case = m.title.str.contains("COPD_Case")
    ctl = m.title.str.contains("Human_Control")
    m = m.loc[case | ctl]
    x = x[m.index]
    desc = m.description + " " + m["characteristics_ch1" if "characteristics_ch1" in m else m.columns[-1]].astype(str)
    allc = m.apply(lambda r: " ".join(map(str, r.values)), axis=1)
    m = m.assign(person=m.title, tissue="lung", arm=np.where(case.loc[m.index], "case", "control"), condition=np.where(case.loc[m.index], "COPD", "control (no COPD)"),
                 age=num(allc.str.extract(r"Age:\s*(\d+)")[0]), sex=allc.str.extract(r"Gender:\s*(\w+)")[0])
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Lung lobectomy tissue, COPD against controls (Mariani lab)",
         cls="COPD", gtex="Lung", design="groups", source="same",
         notes="Histologically normal tissue away from the tumour in lobectomy patients; cases/controls by spirometry as given in the titles; 'Unclassified' and the unused sample are left out. GPL570.")


def lung_gse37768():
    n, acc = "c97_lung_gse37768", "GSE37768"
    m, x = one(n, acc)
    case = m.phenotype.eq("moderate COPD")
    ctl = m.phenotype.eq("healthy smoker")
    m = m.loc[case | ctl]
    x = x[m.index]
    m = m.assign(person=m.title, tissue="lung", arm=np.where(case.loc[m.index], "case", "control"),
                 condition=np.where(case.loc[m.index], "moderate COPD (smoker)", "healthy smoker"))
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="Peripheral lung, moderate COPD (18) against healthy smokers (11)",
         cls="COPD", gtex="Lung", design="groups", source="same",
         notes="All patients had lung resection for localised carcinoma. Nonsmokers (9) left out so controls are smoking matched. GPL570.")


def lung_gse183533():
    import build_common as C
    n, acc = "c97_lung_gse183533", "GSE183533"
    (m, _), = B.series_matrix(n, acc).values()
    f = B.fetch(n, f"{B.GEO}/series/GSE183nnn/GSE183533/suppl/GSE183533_counts_cov_41CovarMatrix.csv.gz")
    x = pd.read_csv(f, index_col=0).T            # authors' counts, all 41 samples, Ensembl ids with version
    x.columns = x.columns.str.replace(r"\.\d+$", "", regex=True)
    x = C.to_symbols(x.astype(np.float32), n)
    key = m.title.str.extract(r"(cov\d+|N_?\d+|\d+N)$")[0].str.replace(r"^(\d+)N$", r"N_\1", regex=True)
    miss = set(key) - set(x.index)
    print("title keys not in the count file:", sorted(miss))
    m = m.assign(key=key)
    m = m.loc[m.key.isin(x.index)].copy()
    case = m["disease state"].eq("covid-19")
    m.index = m.key
    x = x.loc[m.index]
    case = pd.Series(case.values, index=m.index)
    m = m.assign(person=m.key, tissue="lung", arm=np.where(case, "case", "control"), condition=np.where(case, "fatal COVID-19 (autopsy)", "normal lung"), sex=m.gender)
    done(n, x, m, acc=acc, kind="counts", title="Lung of fatal COVID-19 (31) and normal lungs (10), total RNA-seq",
         cls="COVID-19", gtex="Lung", design="groups", source="differs",
         notes="Cases post-mortem; controls 'healthy non-covid-19 individuals' lung biopsies (source not further described). Post-mortem interval not given. Authors' count matrix (Ensembl -> symbol, summed); "
               "NCBI's own counts lack 16 of the 41 samples. One sample per person assumed from titles (not stated).")


def aorta_gse153434():
    n, acc = "c97_aorta_gse153434", "GSE153434"
    (m, _), = B.series_matrix(n, acc).values()
    case = m.disease.eq("TAAD")
    m = m.assign(person=m.description, tissue="ascending aorta", arm=np.where(case, "case", "control"),
                 condition=np.where(case, "Stanford type A aortic dissection", "normal ascending aorta"))
    done(n, B.ncbi_counts(n, acc), m, acc=acc, kind="counts", title="Ascending aorta, type A aortic dissection (10) and normal (10)",
         cls="aortic dissection", gtex="Artery - Aorta", design="groups", source="differs",
         notes="Dissected aorta from emergency surgery; normal aorta origin not described in GEO (probably donors or other surgery). Emergency surgery vs controls: tissue handling differs. NCBI counts.")


def aorta_gse47472():
    n, acc = "c97_aorta_gse47472", "GSE47472"
    m, x = one(n, acc)
    case = m.subjects.str.startswith("patient")
    m = m.assign(person=m.title, tissue="abdominal aorta wall", arm=np.where(case, "case", "control"),
                 condition=np.where(case, "AAA patient, non-aneurysmal neck", "organ donor aorta"))
    done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title="AAA neck (14) against organ donor aorta (8)",
         cls="aortic aneurysm", gtex="Artery - Aorta", design="groups", source="differs",
         notes="Cases: neck of the aneurysm (non-aneurysmal part) in open repair; controls heart-beating brain-dead donors (8, minimum size). Illumina HT-12 v4 (GPL10558). Not the same series as GSE57691 (done).")


def artery_gse100927():
    for site, gt in (("Carotid", "Artery - Aorta"), ("Femoral", "Artery - Tibial"), ("Infra-popliteal", "Artery - Tibial")):
        n, acc = f"c97_artery_{site.lower().replace('-', '')}_gse100927", "GSE100927"
        m, x = one(n, acc)
        m = m.loc[m.tissue.str.contains(site, case=False)]
        x = x[m.index]
        case = m.tissue.str.startswith("Atherosclerotic")
        m = m.assign(person=m.title.str.extract(r"^(H\d+)_")[0], tissue=f"{site.lower()} artery", arm=np.where(case, "case", "control"), sex=m.gender,
                     condition=np.where(case, "atherosclerotic lesion", "control artery (organ donor)"))
        done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title=f"Atherosclerotic and control {site.lower()} artery",
             cls="atherosclerosis", gtex=gt, design="groups", source="differs",
             notes=f"Site {site}: lesions from endarterectomy/amputation against arteries of deceased organ donors. One bundle per site (persons are distinct across sites, ids from title), "
                   "they come from one series and one platform (Agilent GPL17077), so they are not independent replications. No age in GEO.")


def aorta_gse26155():
    for layer, tag in (("Aorta intima-media", "im"), ("Aorta adventitia", "adv")):
        n, acc = f"c97_aorta_{tag}_gse26155", "GSE26155"
        m, x = one(n, acc)
        m = m.loc[m.source_name_ch1.eq(layer) & m["aorta dilation"].isin(["Yes", "No"])]
        x = x[m.index]
        case = m["aorta dilation"].eq("Yes")
        m = m.assign(person=m.title, tissue=layer.lower(), arm=np.where(case, "case", "control"),
                     condition=np.where(case, "dilated ascending aorta (valve surgery)", "non-dilated aorta (valve surgery)"))
        done(n, arr(n, acc, m, x), m, acc=acc, kind="log2", title=f"ASAP: {layer.lower()} of dilated against non-dilated ascending aorta",
             cls="aortic dilation", gtex="Artery - Aorta", design="groups", source="same",
             notes="Patients with tricuspid aortic valves in cardiac surgery (ASAP biobank); control = no aortic dilation. Borderline dilation excluded. Controls are surgical patients with valve disease, "
                   "not healthy persons. Persons per layer distinct by title; whether a patient contributes to both layer bundles is not stated.")


BUILD = dict(h5406=heart_gse5406, h120895=heart_gse120895, h116250=heart_gse116250, h79962=heart_gse79962, h2240=heart_gse2240,
             h135055=heart_gse135055, h133054=heart_gse133054, l15197=lung_gse15197, l113439=lung_gse113439, l53408=lung_gse53408,
             l103174=lung_gse103174, l8581=lung_gse8581, l37768=lung_gse37768, l183533=lung_gse183533, a153434=aorta_gse153434,
             a47472=aorta_gse47472, a100927=artery_gse100927, a26155=aorta_gse26155)

if __name__ == "__main__":
    for k in sys.argv[1:] or list(BUILD):
        print("=====", k)
        try:
            BUILD[k]()
        except Exception as e:  # keep going with the next bundle
            import traceback
            traceback.print_exc()
            print("FAILED", k, e)
