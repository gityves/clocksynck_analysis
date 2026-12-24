"""A582: case against control, one row per contrast, fixed before any of them is scored (2026-12-24).

name, class, bundle, tissue (None: all samples), case / control (conditions, or a function of the metadata), strata (column or
function; None: one stratum), design ("groups" | "pairs": same person), gtex (tissue whose own programme is the second reading),
source ("same" | "differs": cases and controls were collected differently), blind (False: outputs read before in this project),
pool (False: shares its controls with a larger contrast, left out of the pooled estimate)."""
from __future__ import annotations

import numpy as np


def later(s):
    return s.batch.astype(str).str.split("/").str[-1]


def first(m):
    return m[m.timepoint.isna() | (m.timepoint.astype(str).isin(["1", "1.0", "baseline", "m0"]))]


def sev(lo, hi):
    """Advanced against mild disease by a severity score: case >= hi, control <= lo."""
    return dict(case=lambda m: (m.arm == "case") & (m.severity >= hi), control=lambda m: (m.arm == "case") & (m.severity <= lo))


ALL = dict(case=lambda m: m.arm == "case", control=lambda m: m.arm == "control")


def cond(case, control=None):
    f = lambda v: (lambda m: m.condition.isin([v] if isinstance(v, str) else v))   # noqa: E731
    return dict(case=f(case), control=f(control) if control else (lambda m: m.arm == "control"))


def C(name, cls, bundle, groups, tissue=None, strata=None, design="groups", gtex=None, source="same", blind=True, pool=True, times=False):
    return dict(times=times, name=name, cls=cls, bundle=bundle, tissue=tissue, strata=strata, design=design, gtex=gtex, source=source, blind=blind, pool=pool, **groups)


LUNG, LIVER, SKIN = "Lung", "Liver", "Skin - Not Sun Exposed (Suprapubic)"
CONTRASTS = [
    # airway and lung
    C("asthma, nasal brushing", "airway", "asthma_nasal_gse152004", ALL),
    C("asthma, airway brushing", "airway", "tx_air_gse4302", cond("asthma", "healthy")),
    C("COPD, airway brushing", "COPD", "copd_brush_gse37147", ALL, strata="batch"),
    C("COPD, lung (LGRC)", "COPD", "copd_ild_lung_gse47460", cond("COPD", "control"), strata="batch", gtex=LUNG, pool=False),
    C("COPD, lung (GSE57148)", "COPD", "copd_lung_gse57148", ALL, gtex=LUNG),
    C("COPD, lung (GSE76925)", "COPD", "copd_lung_gse76925", ALL, gtex=LUNG),
    C("lung fibrosis (LGRC)", "lung fibrosis", "copd_ild_lung_gse47460", cond("ILD", "control"), strata="batch", gtex=LUNG),
    C("lung fibrosis (GSE150910)", "lung fibrosis", "ild_lung_gse150910", ALL, strata=later, gtex=LUNG, source="differs"),
    C("lung fibrosis (GSE32537)", "lung fibrosis", "ild_lung_gse32537", ALL, gtex=LUNG, source="differs"),
    C("pulmonary hypertension", "pulmonary hypertension", "pah_lung_gse117261", ALL, gtex=LUNG, source="differs"),
    # heart and vessels
    C("heart failure (GSE141910)", "heart failure", "heart_failure_gse141910", ALL, strata="batch", gtex="Heart - Left Ventricle", source="differs"),
    C("heart failure (GSE57338)", "heart failure", "heart_failure_gse57338", ALL, gtex="Heart - Left Ventricle", source="differs"),
    C("carotid plaque against intact wall", "atherosclerosis", "carotid_atheroma_gse43292", ALL, design="pairs", gtex="Artery - Tibial"),
    # joint, autoimmune
    C("rheumatoid arthritis, synovium", "rheumatoid arthritis", "ra_synovium_gse89408", cond(["RA early", "RA established"], "control"), source="differs"),
    C("osteoarthritis, damaged against preserved cartilage", "osteoarthritis", "oa_cartilage_gse57218",
      dict(case=lambda m: m.tissue == "cartilage damaged", control=lambda m: m.tissue == "cartilage preserved"), design="pairs"),
    C("scleroderma, skin (GSE130955)", "autoimmune", "ssc_skin_gse130955", ALL, gtex=SKIN),
    C("scleroderma, skin (GSE181549)", "autoimmune", "ssc_skin_gse181549", ALL, gtex=SKIN),
    C("Sjogren, parotid gland", "autoimmune", "sjogren_glands_gse173808", ALL, tissue="parotid gland"),
    # infection, eye, pregnancy
    C("viral infection, nasal swab", "infection", "swab_virus_gse156063", ALL),
    C("macular degeneration, retina", "eye", "amd_retina_gse115828", cond(["AMD MGS3", "AMD MGS4"], "no AMD (MGS1)"), strata="batch"),
    C("preeclampsia, placenta", "pregnancy", "preeclampsia_placenta_gse75010", ALL),
    # muscle, fat, islets
    C("sarcopenia, muscle", "muscle", "sarcopenia_muscle_gse111016", ALL, strata="batch", gtex="Muscle - Skeletal"),
    C("type 2 diabetes, muscle", "type 2 diabetes", "t2d_muscle_gse18732", cond("type 2 diabetes", "normal glucose"), gtex="Muscle - Skeletal"),
    C("type 2 diabetes, islets", "type 2 diabetes", "t2d_islets_gse164416", cond("T2D", ["ND", "IGT", "IFG"]), strata="batch"),
    C("obesity, fat (GSE70353)", "obesity", "t2d_fat_gse70353", ALL, gtex="Adipose - Subcutaneous"),
    C("obesity, fat (GSE25401)", "obesity", "t2d_fat_gse25401", ALL, gtex="Adipose - Subcutaneous"),
    # liver, kidney
    C("fatty liver disease (GSE162694)", "liver", "liver_nafld_gse162694", ALL, gtex=LIVER, source="differs"),
    C("fatty liver disease (GSE213621)", "liver", "liver_nafld_gse213621", ALL, gtex=LIVER, source="differs"),
    C("fatty liver, fibrosis 3-4 against 0-1 (GSE135251)", "liver", "liver_masld_gse135251", sev(1, 3), gtex=LIVER),
    C("fatty liver, fibrosis 2-4 against 0-1 (GSE130970)", "liver", "liver_nafld_gse130970", sev(1, 2), gtex=LIVER),
    C("fatty liver, fibrosis 3-4 against 0-1 (GSE193066)", "liver", "liver_nafld_gse193066", sev(1, 3), gtex=LIVER),
    C("hepatitis B, score 3-4 against 0-1", "liver", "liver_hbv_gse84044", sev(1, 3), strata="batch", gtex=LIVER),
    C("kidney disease, tubules (GSE175759)", "kidney", "kidney_tubint_gse175759", ALL),
    C("kidney disease, tubules (ERCB)", "kidney", "kidney_ercb_gse104948_54", ALL, tissue="tubulointerstitium", strata="batch", source="differs"),
    C("kidney disease, glomeruli (ERCB)", "kidney", "kidney_ercb_gse104948_54", ALL, tissue="glomerulus", strata="batch", source="differs", pool=False),
    # gut
    C("Crohn, ileum (RISK)", "gut", "gut_risk_ileum_gse57945", cond("CD", "not IBD")),
    C("Crohn, ileum (UNITI)", "gut", "tx_ucb_gse112366", cond("Crohn's disease", "healthy")),
    C("colitis, rectum (RISK)", "gut", "gut_risk_rectum_gse117993", cond(["UC", "colonic CD"], "not IBD")),
    C("ulcerative colitis, rectum (PROTECT)", "gut", "gut_protect_rectum_gse109142", ALL),
    C("ulcerative colitis, colon (PURSUIT)", "gut", "tx_ucb_gse92415", cond("ulcerative colitis", "healthy"), gtex="Colon - Transverse"),
    C("inflamed bowel, rectum (MSCCR)", "gut", "gut_msccr_gse193677", cond(["CD.I", "UC.I"], "Control.NonI"), tissue="Rectum"),
    C("inflamed bowel, ileum (MSCCR)", "gut", "gut_msccr_gse193677", cond("CD.I", "Control.NonI"), tissue="Ileum", pool=False),
    C("coeliac disease, duodenum", "gut", "gut_celiac_gse131705", ALL, strata="batch"),
    # brain
    C("Huntington, caudate", "neurodegeneration", "hd_brain_gse3790", ALL, tissue="caudate"),
    C("Huntington, cerebellum", "neurodegeneration", "hd_brain_gse3790", ALL, tissue="cerebellum", gtex="Brain - Cerebellum", pool=False),
    # skin, lesion against the same person's uninvolved skin
    C("psoriasis, lesion (GSE117468)", "skin", "tx_skin_gse117468", dict(case=lambda m: m.tissue == "skin lesional", control=lambda m: m.tissue == "skin uninvolved"),
      design="pairs", gtex=SKIN, blind=False),
    C("psoriasis, lesion (GSE201827)", "skin", "tx_skin_gse201827", dict(case=lambda m: m.tissue == "skin lesional", control=lambda m: m.tissue == "skin uninvolved"),
      design="pairs", gtex=SKIN, blind=False),
    C("psoriasis, lesion (GSE252029)", "skin", "tx_skin_gse252029", dict(case=lambda m: m.tissue == "skin lesional", control=lambda m: m.tissue == "skin uninvolved"),
      design="pairs", gtex=SKIN, blind=False),
    C("atopic dermatitis, lesion (GSE130588)", "skin", "tx_skin_gse130588", dict(case=lambda m: m.tissue == "skin lesional", control=lambda m: m.tissue == "skin uninvolved"),
      design="pairs", gtex=SKIN),
    C("atopic dermatitis, lesion (GSE133477)", "skin", "tx_skin_gse133477", dict(case=lambda m: m.tissue == "skin lesional crisaborole-lesion", control=lambda m: m.tissue == "skin uninvolved"),
      design="pairs", gtex=SKIN),
]


def pair(case, control):
    """Two conditions in the same person."""
    return dict(case=lambda m: m.condition == case, control=lambda m: m.condition == control)


# second set (cohorts finished after the first was scored; fixed before any of them is scored). pool=False: persons already in the pool, or
# very likely the same (GSE44772 and GSE33000: one brain bank; GSE10334: first patients of GSE16134)
MUSCLE, CORTEX = "Muscle - Skeletal", "prefrontal cortex (DLPFC)"
SECOND = [
    C("Alzheimer, prefrontal cortex (GSE33000)", "neurodegeneration", "brain_pfc_gse33000", cond("Alzheimer's disease", "non-demented")),
    C("Huntington, prefrontal cortex (GSE33000)", "neurodegeneration", "brain_pfc_gse33000", cond("Huntington's disease", "non-demented"), pool=False),
    C("Alzheimer, prefrontal cortex (GSE44772)", "neurodegeneration", "brain_hbtrc_gse44772", ALL, tissue=CORTEX, strata="batch", pool=False),
    C("Alzheimer, visual cortex (GSE44772)", "neurodegeneration", "brain_hbtrc_gse44772", ALL, tissue="visual cortex", strata="batch", pool=False),
    C("Alzheimer, cerebellum (GSE44772)", "neurodegeneration", "brain_hbtrc_gse44772", ALL, tissue="cerebellum", strata="batch", gtex="Brain - Cerebellum", pool=False),
    C("Parkinson, prefrontal cortex", "neurodegeneration", "brain_pd_gse68719", ALL),
    C("ALS, cervical spinal cord", "motor neuron disease", "als_nygc_gse153960", ALL, tissue="Spinal Cord Cervical", strata="batch", source="differs"),
    C("ALS, frontal cortex", "motor neuron disease", "als_nygc_gse153960", ALL, tissue="Cortex Frontal", strata="batch", source="differs", pool=False),
    C("ALS, motor cortex", "motor neuron disease", "als_nygc_gse153960", ALL, tissue=lambda t: t.str.startswith("Cortex Motor"), strata="batch", source="differs", pool=False),
    C("ALS, cerebellum", "motor neuron disease", "als_nygc_gse153960", ALL, tissue="Cerebellum", strata="batch", gtex="Brain - Cerebellum", source="differs", pool=False),
    C("schizophrenia, bipolar, depression, prefrontal cortex", "psychiatric", "psych_3region_gse80655", ALL, tissue="DLPFC"),
    C("psychosis, caudate", "psychiatric", "psych_striatum_gse202537", ALL, tissue="Caudate"),
    C("major depression, prefrontal cortex", "psychiatric", "psych_mdd_gse102556", ALL, tissue=lambda t: t.str.startswith("Dorsolateral prefrontal")),
    C("kidney transplant, rejection against no abnormality", "transplant rejection", "tx_kidney_gse98320",
      cond(["T-cell-mediated rejection", "antibody-mediated rejection", "mixed rejection"], "no major abnormalities")),
    C("inflammatory myositis, muscle", "muscle", "myositis_gse220915", ALL, gtex=MUSCLE, source="differs"),
    C("myotonic dystrophy, limb muscle", "muscle", "dystrophy_dm1_gse86356", ALL, tissue=lambda t: t != "Heart", strata="batch", gtex=MUSCLE, source="differs"),
    C("periodontitis, gum (GSE16134)", "periodontitis", "mouth_perio_gse16134", ALL, design="pairs"),
    C("periodontitis, gum (GSE10334)", "periodontitis", "mouth_perio_gse10334", ALL, design="pairs", pool=False),
    C("endometriosis, endometrium (GSE51981)", "endometriosis", "endometriosis_gse51981", ALL, strata="batch"),
    C("endometriosis, endometrium (GSE141549)", "endometriosis", "endometriosis_gse141549", cond("endometriosis patient endometrium", "healthy control endometrium"),
      tissue="Endometrium", strata="batch", source="differs"),
    C("atopic dermatitis, lesion (GSE121212)", "skin", "skin_gse121212", pair("atopic dermatitis", "atopic dermatitis non-lesional"), design="pairs", gtex=SKIN),
    C("atopic dermatitis, lesion (GSE157194)", "skin", "skin_ad_gse157194", ALL, design="pairs", gtex=SKIN),
    C("psoriasis, lesion (GSE121212)", "skin", "skin_gse121212", pair("psoriasis", "psoriasis non-lesional"), design="pairs", gtex=SKIN, blind=False),
    C("psoriasis, lesion (GSE30999)", "skin", "skin_pso_gse30999", ALL, design="pairs", gtex=SKIN, blind=False),
    C("psoriasis, lesion (GSE13355)", "skin", "skin_pso_gse13355", pair("psoriasis lesion", "psoriasis non-lesional"), design="pairs", gtex=SKIN, blind=False),
]


# A585: the same persons after against before treatment (case = after), fixed before any of them is scored
def after(time, drug=None, tissue=None):
    """Sample at `time` against the baseline sample of the same person. drug: regular expression for the treatment ("~x": not x)."""
    def keep(m):
        k = np.ones(len(m), bool)
        if drug is not None:
            hit = m.treatment.astype(str).str.contains(drug.lstrip("~"), case=False, regex=True)
            k &= (~hit if drug.startswith("~") else hit).to_numpy()
        return k & (True if tissue is None else (m.tissue == tissue).to_numpy())
    times = [time] if isinstance(time, str) else list(time)
    return dict(case=lambda m: keep(m) & m.timepoint.isin(times).to_numpy(), control=lambda m: keep(m) & (m.timepoint.isin(["baseline", "m0"])).to_numpy())


def TX(name, cls, bundle, groups, kind, **k):
    """kind: "drug" (a treatment that works), "weak" (one that does not, or not reported to), "placebo"."""
    return C(name, cls, bundle, groups, design="pairs", times=True, **k) | dict(kind=kind)


LES, RESP = "skin lesional", lambda g, r: dict(case=lambda m: g["case"](m) & (m.response == r).to_numpy(), control=lambda m: g["control"](m) & (m.response == r).to_numpy())
TREATMENT = [
    TX("psoriasis, brodalumab or ustekinumab, week 12 (GSE117468)", "psoriasis", "tx_skin_gse117468", after("week 12", "~placebo", LES), "drug", gtex=SKIN),
    TX("psoriasis, secukinumab, week 12 (GSE201827)", "psoriasis", "tx_skin_gse201827", after("week 12", "secukinumab", LES), "drug", gtex=SKIN),
    TX("psoriasis, guselkumab or adalimumab, week 24 (GSE252029)", "psoriasis", "tx_skin_gse252029", after("week 24", None, LES), "drug", gtex=SKIN),
    TX("psoriasis, brodalumab, week 12 (GSE268958)", "psoriasis", "tx_skin_gse268958", after("week 12", None, LES), "drug", gtex=SKIN),
    TX("psoriasis, brodalumab, day 43 (GSE53552)", "psoriasis", "tx_skin_gse53552", after("day 43", "~placebo", LES), "drug", gtex=SKIN),
    TX("psoriasis, methotrexate or adalimumab, week 16 (GSE85034)", "psoriasis", "tx_skin_gse85034", after("week 16", None, LES), "drug", gtex=SKIN),
    TX("psoriasis, placebo, week 12 (GSE117468)", "psoriasis", "tx_skin_gse117468", after("week 12", "placebo", LES), "placebo", gtex=SKIN),
    TX("psoriasis, placebo, week 12 (GSE201827)", "psoriasis", "tx_skin_gse201827", after("week 12", "placebo", LES), "placebo", gtex=SKIN),
    TX("atopic dermatitis, dupilumab, week 4 (GSE130588)", "atopic dermatitis", "tx_skin_gse130588", after("week 4", "dupilumab", LES), "drug", gtex=SKIN),
    TX("atopic dermatitis, dupilumab or cyclosporine, month 3 (GSE157194)", "atopic dermatitis", "skin_ad_gse157194",
       dict(case=lambda m: (m.arm == "case") & (m.timepoint == "m3"), control=lambda m: (m.arm == "case") & (m.timepoint == "m0")), "drug", gtex=SKIN),
    TX("atopic dermatitis, crisaborole, day 15 (GSE133477)", "atopic dermatitis", "tx_skin_gse133477", after("day 15", None, "skin lesional crisaborole-lesion"), "drug", gtex=SKIN),
    TX("atopic dermatitis, vehicle, day 15 (GSE133477)", "atopic dermatitis", "tx_skin_gse133477", after("day 15", None, "skin lesional vehicle-lesion"), "placebo", gtex=SKIN),
    TX("atopic dermatitis, fezakinumab, week 12 (GSE99802)", "atopic dermatitis", "tx_skin_gse99802", after("week 12", "fezakinumab", LES), "weak", gtex=SKIN),
    TX("atopic dermatitis, ustekinumab or placebo, week 16 (GSE140684)", "atopic dermatitis", "tx_skin_gse140684", after("week 16", None, LES), "weak", gtex=SKIN),
    TX("ulcerative colitis, golimumab, week 6 (GSE92415)", "gut", "tx_ucb_gse92415", after("week 6", "golimumab"), "drug", gtex="Colon - Transverse"),
    TX("ulcerative colitis, infliximab, week 8 (GSE23597)", "gut", "tx_ucb_gse23597", after("week 8", "infliximab"), "drug", gtex="Colon - Transverse"),
    TX("ulcerative colitis or Crohn, infliximab, week 4-6 (GSE16879)", "gut", "tx_ucb_gse16879", after("week 4-6", "infliximab"), "drug", tissue="colon mucosa", gtex="Colon - Transverse"),
    TX("Crohn, ustekinumab, week 8 (GSE112366)", "gut", "tx_ucb_gse112366", after("week 8", "ustekinumab induction"), "drug"),
    TX("heart failure, assist device (GSE21610)", "heart failure", "tx_heart_gse21610", after("after VAD"), "drug", gtex="Heart - Left Ventricle"),
    TX("heart failure, assist device (GSE46224)", "heart failure", "tx_heart_gse46224", after("after LVAD"), "drug", gtex="Heart - Left Ventricle"),
    TX("rheumatoid arthritis, tocilizumab or methotrexate, week 12 (GSE45867)", "rheumatoid arthritis", "tx_joint_gse45867", after("week 12"), "drug"),
    TX("rheumatoid arthritis, three drugs, month 6 (GSE97165)", "rheumatoid arthritis", "tx_joint_gse97165", after("month 6"), "drug"),
    TX("obesity, fat, gastric bypass, year 2 (GSE199063)", "obesity", "tx_fat_gse199063", after("year 2"), "drug", gtex="Adipose - Subcutaneous"),
    TX("obesity, fat, surgery, year 1 (GSE72158)", "obesity", "tx_fat_gse72158", after("year 1"), "drug", gtex="Adipose - Subcutaneous"),
    TX("obesity, fat, surgery (GSE59034)", "obesity", "tx_fat_gse59034", after("post-surgery"), "drug", gtex="Adipose - Subcutaneous"),
    TX("obesity, fat, surgery (GSE53376)", "obesity", "tx_fat_gse53376", after("post-surgery"), "drug", gtex="Adipose - Subcutaneous"),
    TX("obesity, muscle, surgery, week 52 (GSE135066)", "obesity", "tx_mus_gse135066", after("week 52"), "drug", gtex=MUSCLE),
    TX("obesity, liver, surgery or diet, month 12 (GSE83452)", "obesity", "tx_liver_gse83452", after("month 12"), "drug", gtex=LIVER),
    TX("fatty liver, weight loss, month 12 (GSE106737)", "liver", "tx_liver_gse106737", after("month 12"), "drug", gtex=LIVER, pool=False),
    TX("COPD, inhaled steroid, month 30 (GSE36221)", "airway", "tx_air_gse36221", after("month 30", "30 months.*|fluticasone.*30") | {}, "weak"),
    TX("asthma, inhaled steroid, week 4 (GSE4302)", "airway", "tx_air_gse4302", after("week 4", "fluticasone"), "drug"),
    TX("sleep apnoea, fat, CPAP (GSE135917)", "sleep apnoea", "tx_beh_gse135917", after("after CPAP"), "drug", gtex="Adipose - Subcutaneous"),
]
for t in TREATMENT:      # the COPD arm: everyone still on an inhaled steroid at month 30
    if t["bundle"] == "tx_air_gse36221":
        t.update(after("month 30", "^fluticasone( . salmeterol)? 30 months"))


def response(no, yes, drug=None, tissue=None):
    """Non-responders (case) against responders (control), both before treatment."""
    def keep(m):
        k = m.timepoint.isna() | m.timepoint.isin(["baseline", "WEEK I-0"])
        if drug is not None:
            hit = m.treatment.astype(str).str.contains(drug.lstrip("~"), case=False)
            k &= ~hit if drug.startswith("~") else hit
        return (k & (m.arm == "case") & (True if tissue is None else m.tissue == tissue)).to_numpy()
    return dict(case=lambda m: keep(m) & (m.response == no).to_numpy(), control=lambda m: keep(m) & (m.response == yes).to_numpy())


NR = ("non-responder", "responder")
RESPONSE = [
    C("no response: colitis, ustekinumab (UNIFI)", "gut", "gut_unifi_colon_gse206285", response("N", "Y", "~placebo"), gtex="Colon - Transverse", times=True),
    C("no remission: colitis, steroids or mesalamine (PROTECT)", "gut", "gut_protect_rectum_gse109142", response("No", "Yes"), times=True),
    C("no response: colitis, golimumab (GSE92415)", "gut", "tx_ucb_gse92415", response(*NR, "golimumab"), gtex="Colon - Transverse", times=True),
    C("no response: colitis, vedolizumab or infliximab (GSE73661)", "gut", "tx_ucb_gse73661", response(*NR, "~^placebo"), gtex="Colon - Transverse", times=True),
    C("no response: colitis or Crohn, infliximab (GSE16879)", "gut", "tx_ucb_gse16879", response(*NR, "infliximab", "colon mucosa"), gtex="Colon - Transverse", times=True),
    C("no response: colitis, infliximab (GSE23597)", "gut", "tx_ucb_gse23597", response(*NR, "infliximab"), gtex="Colon - Transverse", times=True),
    C("no response: Crohn, ustekinumab (GSE112366)", "gut", "tx_ucb_gse112366", response(*NR, "ustekinumab induction"), times=True),
]


# A586: tumour against the same patient's adjacent normal tissue
def TUMOUR(name, bundle, gtex=None):
    return C(name, "cancer", bundle, ALL, design="pairs", gtex=gtex)


CANCER = [TUMOUR(f"{c} (TCGA)", f"tcga_{c.lower()}", g) for c, g in
          dict(BLCA=None, BRCA="Breast - Mammary Tissue", COAD="Colon - Transverse", HNSC=None, KICH=None, KIRC=None, KIRP=None, LIHC=LIVER, LUAD=LUNG, LUSC=LUNG,
               PRAD=None, STAD="Stomach", THCA="Thyroid", UCEC=None).items()]
CANCER2 = [TUMOUR(f"{c} (CPTAC)", f"cptac_{c.lower()}", g) for c, g in
           dict(CCRCC=None, HNSCC=None, LSCC=LUNG, LUAD=LUNG, PDAC="Pancreas", UCEC=None, STAD="Stomach", SKCM=SKIN).items()]


# A589: the link in independent Alzheimer's cohorts, one region each
ALZHEIMER = [C(f"Alzheimer, {t.lower()} ({g.upper()})", "neurodegeneration", f"brain_ad_{g}", ALL, tissue=t if many else None) for g, t, many in
             (("gse132903", "middle temporal gyrus", False), ("gse125583", "fusiform gyrus", False), ("gse118553", "Temporal Cortex", True), ("gse84422", "Frontal Pole", True))]


# third set (A591, 2026-12-24): inflamed-skin diseases not read before (prediction from A582), and disease classes without a cohort so far
def tis(case, control):
    return dict(case=lambda m: m.tissue == case, control=lambda m: m.tissue == control)


LESION = tis("skin lesional", "skin uninvolved")
THIRD = [
    C("alopecia areata, lesion (GSE68801)", "alopecia areata", "dz_skin_aa_gse68801", tis("scalp lesional", "scalp uninvolved"), design="pairs", gtex=SKIN),
    C("hidradenitis, lesion (GSE155176)", "hidradenitis", "dz_skin_hs_gse155176", LESION, design="pairs", gtex=SKIN),
    C("hidradenitis, lesion (GSE151243)", "hidradenitis", "dz_skin_hs_gse151243", tis("skin lesional", "skin perilesional"), design="pairs", gtex=SKIN),
    C("hidradenitis, lesion (GSE72702)", "hidradenitis", "dz_skin_hs_gse72702", LESION, design="pairs", gtex=SKIN),
    C("hidradenitis, lesion (GSE249027)", "hidradenitis", "dz_skin_hs_gse249027", LESION, design="pairs", gtex=SKIN),
    C("hidradenitis, lesion against healthy skin (GSE154773)", "hidradenitis", "dz_skin_hs_gse154773", ALL, gtex=SKIN),
    C("cutaneous lupus, lesion against healthy skin (GSE81071)", "cutaneous lupus", "dz_skin_cle_gse81071", ALL, gtex=SKIN),
    C("rosacea, lesion against healthy skin (GSE65914)", "rosacea", "dz_skin_rosacea_gse65914", ALL, gtex=SKIN, times=True),
    C("vitiligo, lesion (GSE75819)", "vitiligo", "dz_skin_vitiligo_gse75819", LESION, design="pairs", gtex=SKIN),
    C("cutaneous sarcoidosis, lesion (GSE32887)", "cutaneous sarcoidosis", "dz_skin_sarcoid_gse32887", LESION, design="pairs", gtex=SKIN),
    C("nasal polyp against own turbinate (GSE136825)", "chronic rhinosinusitis", "dz_nose_crs_gse136825", tis("nasal polyp", "inferior turbinate of CRSwNP patient"), design="pairs"),
    C("nasal polyp against healthy mucosa (GSE179265)", "chronic rhinosinusitis", "dz_nose_crs_gse179265", ALL),
    C("Barrett metaplasia (GSE26886)", "Barrett's oesophagus", "dz_eso_barrett_gse26886", ALL, gtex="Esophagus - Mucosa"),
    C("gastritis (GSE233973)", "gastritis", "dz_stomach_gastritis_gse233973", ALL, gtex="Stomach"),
    C("after intensive care, muscle, day 7 (GSE78929)", "after intensive care", "dz_muscle_icu_gse78929", dict(case=lambda m: m.timepoint == "day 7", control=lambda m: m.arm == "control"),
      gtex="Muscle - Skeletal", times=True),
    C("hypertrophic cardiomyopathy (GSE36961)", "hypertrophic cardiomyopathy", "heart_hcm_gse36961", ALL, gtex="Heart - Left Ventricle", source="differs"),
    C("aortic aneurysm, media (GSE232911)", "aortic aneurysm", "aorta_aaa_gse232911", ALL, tissue="media (thrombus-free)", gtex="Artery - Aorta", source="differs"),
    C("aortic aneurysm, adventitia (GSE232911)", "aortic aneurysm", "aorta_aaa_gse232911", ALL, tissue="adventitia (thrombus-free)", gtex="Artery - Aorta", source="differs", pool=False),
    C("aortic aneurysm, wall (GSE57691)", "aortic aneurysm", "aorta_aaa_gse57691", ALL, gtex="Artery - Aorta", source="differs"),
    C("uterine fibroid against own myometrium (GSE199849)", "uterine fibroids", "uterus_fibroid_gse199849", tis("Fibroid", "Myometrium"), design="pairs", gtex="Uterus"),
    C("thyroid eye disease, orbit (GSE58331)", "thyroid eye disease", "thyroid_ted_gse58331", ALL, tissue="Anterior Orbit", gtex="Adipose - Subcutaneous"),
    C("Down syndrome, fetal cortex (GSE301886)", "Down syndrome", "down_fetalbrain_gse301886", ALL, tissue="DLPFC"),
    C("Down syndrome, fetal hippocampus (GSE301886)", "Down syndrome", "down_fetalbrain_gse301886", ALL, tissue="Hippocampus", pool=False),
    C("osteoporosis, bone (E-MEXP-1618)", "osteoporosis", "bone_bmd_emexp1618", ALL, strata="batch"),
    C("prostate hyperplasia, progression (GSE262946)", "prostate hyperplasia", "prostate_bph_gse262946", ALL, gtex="Prostate"),
    C("atrial fibrillation, right atrium (GSE115574)", "atrial fibrillation", "heart_af_gse115574", ALL, tissue="right atrium", gtex="Heart - Atrial Appendage"),
    C("atrial fibrillation, left atrium (GSE115574)", "atrial fibrillation", "heart_af_gse115574", ALL, tissue="left atrium", gtex="Heart - Atrial Appendage", pool=False),
]
SKIN_NEW = ("alopecia areata", "hidradenitis", "cutaneous lupus", "rosacea", "vitiligo", "cutaneous sarcoidosis")


# lung fibrosis in series not read before (A596, 2026-12-24); the last five may share persons with the three series already read
FIBROSIS = [
    C("lung fibrosis (GSE213001)", "lung fibrosis", "ipf2p_gse213001", ALL, strata="batch", gtex=LUNG, source="differs") | dict(min_stratum=4),
    C("lung fibrosis (GSE134692)", "lung fibrosis", "ipf2_gse134692", dict(case=lambda m: (m.arm == "case") & (m.batch.astype(str) == "1"), control=lambda m: (m.arm == "control") & (m.batch.astype(str) == "1")), gtex=LUNG, source="differs"),
    C("lung fibrosis (GSE199949)", "lung fibrosis", "ipf2p_gse199949", ALL, gtex=LUNG, source="differs"),
    C("lung fibrosis (GSE231693)", "lung fibrosis", "ipf2_gse231693", ALL, gtex=LUNG, source="differs"),
    C("lung fibrosis (GSE110147)", "lung fibrosis", "ipf2_gse110147", ALL, gtex=LUNG, source="differs"),
    C("lung fibrosis (GSE53845)", "lung fibrosis", "ipf2_gse53845", ALL, gtex=LUNG, source="differs"),
    C("lung fibrosis (GSE92592)", "lung fibrosis", "ipf2_gse92592", ALL, gtex=LUNG, source="differs", pool=False),
    C("lung fibrosis (GSE173355)", "lung fibrosis", "ipf2_gse173355", ALL, gtex=LUNG, source="differs", pool=False),
    C("lung fibrosis (GSE10667)", "lung fibrosis", "ipf2_gse10667", ALL, gtex=LUNG, source="differs", pool=False),
    C("lung fibrosis (GSE48149)", "lung fibrosis", "ipf2_gse48149", ALL, gtex=LUNG, source="differs", pool=False),
    C("lung fibrosis (GSE184316)", "lung fibrosis", "ipf2p_gse184316", ALL, gtex=LUNG, source="differs", pool=False),
]


def select(meta, c):
    """The samples of a contrast: (rows of meta, case, strata), one sample per person and arm; strata with >= 5 persons per arm (`min_stratum`)."""
    m = meta if c.get("times") else first(meta)
    if c["tissue"] is not None:
        m = m[c["tissue"](m.tissue.astype(str)) if callable(c["tissue"]) else m.tissue == c["tissue"]]
    a, b = np.asarray(c["case"](m), bool), np.asarray(c["control"](m), bool)
    m = m[a | b].assign(is_case=a[a | b])
    m = m.drop_duplicates(["person", "is_case"])
    if c["design"] == "pairs":
        m = m[m.groupby("person").is_case.transform("nunique") == 2].sort_values(["person", "is_case"])
        return m, m.is_case.to_numpy(bool), None
    m = m.drop_duplicates("person")
    s = c["strata"]
    m = m.assign(stratum="all" if s is None else (s(m) if callable(s) else m[s]).astype(str))
    n = m.groupby(["stratum", "is_case"]).size().unstack(fill_value=0).reindex(columns=[False, True], fill_value=0)
    m = m[m.stratum.isin(n.index[n.min(axis=1) >= c.get("min_stratum", 5)])]
    return m, m.is_case.to_numpy(bool), m.stratum.to_numpy()


SAME_PERSONS = 0.85      # A597: samples of two cohorts that correlate more than this are one sample (shared_samples.py; read: 0.88-1.00, else <= 0.82)


RECORDED_OVERLAP = {"c97_skin_gse54456"}                 # 42 of its samples were also run on arrays in GSE13355 (its GEO record)
SECOND_SAMPLE = {"c97_artery_femoral_gse100927", "c97_artery_infrapopliteal_gse100927", "c97_aorta_adv_gse26155", "c97_fat_gse20950", "c97_fat_gse133979"}
#                                                         other vessels, layers or tissues of a series already in the pool (its largest contrast stays)


def new_cohorts(root, prefix="c97_", shared=None):
    """A597: one contrast per bundle `c97_*`, read from its bundle.json; case against control, or the same person's two samples (pairs).
    `shared`: table of shared_samples.py; a new cohort that holds samples of an earlier one is left out."""
    import json

    import pandas as pd

    if shared is not None:
        t = pd.read_csv(shared)
        shared = set(t.b[(t.top > SAME_PERSONS) & t.b.str.startswith(prefix)]) | RECORDED_OVERLAP

    out = []
    for f in sorted(root.glob(f"{prefix}*/bundle.json")):
        b = json.loads(f.read_text())
        if b.get("cls") and (f.parent / "expr.parquet").exists() and f.parent.name not in (shared or ()):
            acc = str(b.get("acc", f.parent.name.split("_")[-1])).upper()
            out.append(C(f"{b['cls']} ({acc})", b["cls"], f.parent.name, ALL, design=b["design"], gtex=b["gtex"], source=b["source"], strata="batch" if b.get("strata") else None, pool=f.parent.name not in SECOND_SAMPLE))
    return out
