"""A597 blind bundles (skin, skeletal muscle, fat): human bulk biopsies, disease against control. Parsing and checks only.

Usage: python -I build_skin_muscle_fat.py <key> [<key> ...]   (keys = names in BUILD). Writes outputs_bundles/c97_<tissue>_<gse>/.
No rhythm, correlation or contrast is computed here."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import bundle as B  # noqa: E402
import build_tx_clockfix  # noqa: E402,F401  (keeps clock genes that share a probe)

SKIN, MUS = "Skin - Not Sun Exposed (Suprapubic)", "Muscle - Skeletal"
SC, OM = "Adipose - Subcutaneous", "Adipose - Visceral (Omentum)"
BUILD = {}


def reg(f):
    BUILD[f.__name__.removeprefix("b_")] = f
    return f


def ch(m, *names):
    """First characteristic column whose name contains one of `names`."""
    for n in names:
        for c in m.columns:
            if n in c.lower():
                return m[c]
    raise KeyError(names)


def single(name, acc):
    (m, x), = B.series_matrix(name, acc).values()
    return m, x


def arr(name, acc, plat=None):
    d = B.series_matrix(name, acc)
    if plat is None:
        (plat, (m, x)), = d.items()
    else:
        m, x = d[next(k for k in d if plat in k)]
    return m, B.array_matrix(name, m.platform_id.iloc[0], x)


def finish(name, acc, expr, m, *, kind, title, cls, gtex, design, source, notes, tissue):
    """m: indexed by sample, with person, arm, condition (+ extras). Keeps one sample per person and arm; pairs: both arms only."""
    m = m.copy()
    m["tissue"] = tissue
    m = m[m.arm.isin(["case", "control"])]
    assert not m.duplicated(["person", "arm"]).any(), m[m.duplicated(["person", "arm"], keep=False)].head()
    if design == "pairs":
        ok = m.groupby("person").arm.nunique().eq(2)
        m = m[m.person.isin(ok[ok].index)]
    else:
        assert not m.person.duplicated().any(), "a person in both arms in a groups design"
    m["timepoint"] = ""
    n = name
    B.save(n, expr, m, acc=acc, disease_class=cls, title=title, kind=kind, notes=notes)
    d = B.ROOT / n
    info = json.loads((d / "bundle.json").read_text())
    info.update(name=n, cls=cls, gtex=gtex, design=design, source=source, notes=notes)
    (d / "bundle.json").write_text(json.dumps(info, indent=1))
    x = pd.read_parquet(d / "expr.parquet")
    mm = pd.read_csv(d / "meta.csv", low_memory=False)
    miss = [g for g in B.CLOCK_GENES if g not in x.columns]
    q = np.nanquantile(x.to_numpy(float), [0.01, 0.5, 0.99])
    print(f"  CHECK {n}: meta==expr {list(mm['sample']) == list(x.index)}, dup samples {x.index.duplicated().sum()}, clock genes {len(B.CLOCK_GENES) - len(miss)}/14 missing {miss}, "
          f"quantiles 1/50/99% {np.round(q, 2).tolist()} ({kind}), persons {mm.groupby('arm').person.nunique().to_dict()}, platform {info.get('notes','')[:0]}")


def counts(name, acc):
    return B.ncbi_counts(name, acc)


def arm_from(m, case_mask, ctrl_mask):
    return np.where(case_mask, "case", np.where(ctrl_mask, "control", ""))


# ------------------------------------------------------------------ skin
@reg
def b_skin_gse54456():
    n, acc = "c97_skin_gse54456", "GSE54456"
    m, _ = single(n, acc)
    t = ch(m, "tissue type")
    m["person"] = m.index  # one biopsy per person; ids are sample codes
    m["arm"] = arm_from(m, t.str.contains("psoriatic"), t.eq("normal skin"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis (lesional)", "normal skin")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Psoriasis: lesional skin (92) against normal skin (82), RNA-seq", cls="psoriasis", gtex=SKIN,
           design="groups", source="same", tissue="skin", notes="Punch biopsies, lesional psoriatic vs healthy normal skin (different persons). 42 samples were also run on arrays in GSE13355 (list in the "
           "series file MAoverlappedsamples.txt, not checked): partial re-use of GSE13355 samples (already in the project as skin_pso_gse13355). One biopsy per person assumed (GEO gives no patient id).")


@reg
def b_skin_gse14905():
    n, acc = "c97_skin_gse14905", "GSE14905"
    m, x = arr(n, acc)
    s = m.source_name_ch1
    num = m.title.str.extract(r"(\d+)$")[0]
    m["person"] = "P" + num
    m["arm"] = arm_from(m, s.str.contains("lesional") & ~s.str.contains("non"), s.str.contains("non-lesional"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis lesional", "psoriasis non-lesional")
    finish(n, acc, x, m, kind="log2", title="Psoriasis lesional and paired non-lesional skin, GPL570", cls="psoriasis", gtex=SKIN, design="pairs", source="same", tissue="skin",
           notes="Persons from the numbers in the titles (NS-n/LS-n); 28 patients with both samples (5 lesional-only dropped; 21 normal donors not used). Normals could give a groups contrast but are not used.")


@reg
def b_skin_gse41662():
    n, acc = "c97_skin_gse41662", "GSE41662"
    m, x = arr(n, acc)
    t = ch(m, "tissue type")
    m["person"] = m.title.str.split().str[0]
    m["arm"] = arm_from(m, t.eq("Lesional skin"), t.eq("Non-lesional skin"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis lesional", "psoriasis non-lesional")
    finish(n, acc, x, m, kind="log2", title="Psoriasis lesional vs non-lesional skin, set 2 (24 patients)", cls="psoriasis", gtex=SKIN, design="pairs", source="same", tissue="skin",
           notes="Set 2 of the series group GSE41664 (which also contains GSE30999, already in the project, and GSE13355?). Sample overlap with GSE30999 not verified (different patient numbering, 24 patients vs 85).")


@reg
def b_skin_gse106992():
    n, acc = "c97_skin_gse106992", "GSE106992"
    m, x = arr(n, acc)
    st, wk = ch(m, "skin type"), ch(m, "time")
    m["person"] = ch(m, "subject id")
    base = wk.eq("Week 0")
    m["arm"] = arm_from(m, base & st.str.startswith("LS"), base & st.str.startswith("NL"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis lesional (week 0)", "psoriasis non-lesional (week 0)")
    m["treatment"] = ch(m, "treatment")
    finish(n, acc, x, m, kind="log2", title="Psoriasis lesional vs non-lesional skin at baseline, ustekinumab/etanercept trial (ACCEPT)", cls="psoriasis", gtex=SKIN, design="pairs",
           source="same", tissue="skin", notes="Week-0 (before treatment) samples only; persons with both an LS and an NL week-0 biopsy. Treatment arm in column 'treatment'.")


@reg
def b_skin_gse67785():
    n, acc = "c97_skin_gse67785", "GSE67785"
    m, _ = single(n, acc)
    g = ch(m, "group")
    m["person"] = "P" + ch(m, "patient")
    m["arm"] = arm_from(m, g.eq("PP"), g.eq("PN"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis lesional (PP)", "psoriasis uninvolved (PN)")
    m["sex"] = ch(m, "gender")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Psoriasis lesional vs uninvolved skin, 14 patients, RNA-seq", cls="psoriasis", gtex=SKIN, design="pairs", source="same",
           tissue="skin", notes="Proteogenomic study; pairs of lesional (PP) and uninvolved (PN) biopsies; sex in title.")


@reg
def b_skin_gse74697():
    n, acc = "c97_skin_gse74697", "GSE74697"
    m, _ = single(n, acc)
    s = m.source_name_ch1
    m["person"] = m.title  # C-numbers for normals; patients get an id per pre/post pair below
    m["arm"] = arm_from(m, s.eq("Pre-Treated Psoriasis"), s.eq("Normal Skin"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis lesional (pre-treatment)", "healthy surgical-discard skin")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Psoriasis lesional skin before adalimumab (18) vs healthy skin (16), RNA-seq", cls="psoriasis", gtex=SKIN, design="groups",
           source="differs", tissue="skin", notes="Cases: 5 mm punch of plaque edge before treatment; controls: healthy surgical-discard specimens (different source). Post-treatment samples dropped. "
           "Person ids are the sample titles (patient id not in GEO).")


@reg
def b_skin_gse114286():
    n, acc = "c97_skin_gse114286", "GSE114286"
    m, _ = single(n, acc)
    c = ch(m, "participant condition")
    m["person"] = m.title
    m["arm"] = arm_from(m, c.str.contains("psoriasis"), c.str.contains("healthy"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis vulgaris", "healthy volunteer")
    m["age"], m["sex"] = pd.to_numeric(ch(m, "age"), errors="coerce"), ch(m, "gender")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Psoriasis vulgaris (18) vs healthy volunteers (9), Han Chinese, RNA-seq", cls="psoriasis", gtex=SKIN, design="groups", source="same",
           tissue="skin", notes="Lesional skin of patients vs skin of healthy volunteers; sampling location (limb/trunk) in the record; sex unbalanced (patients male).")


@reg
def b_skin_gse171012():
    n, acc = "c97_skin_gse171012", "GSE171012"
    m, _ = single(n, acc)
    ct, st = ch(m, "cell type"), ch(m, "clinical status")
    m["person"] = ch(m, "subject id")
    m["arm"] = arm_from(m, ct.eq("bulk") & st.eq("Psoriasis_PreTreatment"), ct.eq("bulk") & st.eq("Healthy"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriasis lesional pre-secukinumab", "healthy")
    m["batch"] = ch(m, "sequencing batch")
    m["used"] = ch(m, "used for analysis")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Psoriasis lesional skin before secukinumab vs healthy skin, bulk RNA-seq", cls="psoriasis", gtex=SKIN, design="groups", source="same", tissue="skin",
           notes="Only the whole-tissue 'bulk' libraries (sorted T-cell libraries excluded); baseline (pre-treatment) vs healthy; sequencing batch in 'batch', 'used' = authors' flag.")


@reg
def b_skin_gse205748():
    n, acc = "c97_skin_gse205748", "GSE205748"
    m, _ = single(n, acc)
    t = ch(m, "tissue type")
    m["person"] = m.title
    m["arm"] = arm_from(m, t.str.contains("lesion"), t.str.contains("Healthy"))
    m["condition"] = np.where(m.arm.eq("case"), "psoriatic arthritis skin lesion", "healthy control skin")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Psoriatic arthritis skin lesions (9) vs healthy skin (9), RNA-seq", cls="psoriatic arthritis (skin)", gtex=SKIN, design="groups", source="same",
           tissue="skin", notes="Lesional PsA skin vs healthy; the uninvolved PsA biopsies of the same patients are not used (9 pairs < 10). Persons by title ids.")


@reg
def b_skin_gse32924():
    n, acc = "c97_skin_gse32924", "GSE32924"
    m, x = arr(n, acc)
    c = ch(m, "condition")
    m["person"] = ch(m, "individual")
    m["arm"] = arm_from(m, c.eq("AL"), c.eq("ANL"))
    m["condition"] = np.where(m.arm.eq("case"), "atopic dermatitis lesional", "atopic dermatitis non-lesional")
    m["severity"] = pd.to_numeric(ch(m, "severity").str.extract(r"(\d+)$")[0], errors="coerce")
    finish(n, acc, x, m, kind="log2", title="Atopic dermatitis lesional vs non-lesional skin (paired), GPL570", cls="atopic dermatitis", gtex=SKIN, design="pairs", source="same", tissue="skin",
           notes="Persons with both AL and ANL; the 8 normal skins are not used.")


@reg
def b_skin_gse193309():
    n, acc = "c97_skin_gse193309", "GSE193309"
    m, _ = single(n, acc)
    st, vis = ch(m, "skin type"), ch(m, "visit_id")
    m["person"] = ch(m, "subject_id")
    m["_st"], m["_v"] = st, vis
    m["_ord"] = m.title.str.extract(r"_(\d+)$")[0].astype(int)
    keep = []
    for (p, s), g in m[m._st.isin(["LS", "NL"])].groupby(["person", "_st"]):
        keep.append(g.sort_values(["_v", "_ord"]).index[0])
    m = m.loc[keep]
    m["arm"] = arm_from(m, m._st.eq("LS"), m._st.eq("NL"))
    m["condition"] = np.where(m.arm.eq("case"), "atopic dermatitis lesional", "atopic dermatitis non-lesional")
    m["sex"] = ch(m, "gender").reindex(m.index)
    m["severity"] = pd.to_numeric(ch(m, "easi").reindex(m.index), errors="coerce")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Atopic dermatitis RNA-seq cohort: lesional vs non-lesional skin (first visit)", cls="atopic dermatitis", gtex=SKIN, design="pairs", source="same",
           tissue="skin", notes="Longitudinal cohort with several visits and up to two lesional/non-lesional biopsies per visit; the earliest LS and the earliest NL sample per person are used (visit id, then the "
           "numeric suffix of the title). Healthy controls not used. Severity = EASI. Whether the earliest visit is untreated is not stated in GEO.")


@reg
def b_skin_gse224783():
    n, acc = "c97_skin_gse224783", "GSE224783"
    m, _ = single(n, acc)
    t = ch(m, "skin type")
    m["person"] = ch(m, "patient id")
    m["arm"] = arm_from(m, t.eq("chronic lesion"), t.eq("non-lesional"))
    m["condition"] = np.where(m.arm.eq("case"), "atopic dermatitis chronic lesion", "atopic dermatitis non-lesional")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Atopic dermatitis chronic lesion vs non-lesional skin (11 patients)", cls="atopic dermatitis", gtex=SKIN, design="pairs", source="same",
           tissue="skin", notes="Chronic lesion chosen as case (acute lesions of the same patients not used). Disease of these patients taken from the series title (AD); GEO samples carry no diagnosis field.")


# ------------------------------------------------------------------ muscle
@reg
def b_muscle_gse25462():
    n, acc = "c97_muscle_gse25462", "GSE25462"
    m, x = arr(n, acc)
    f = ch(m, "family history")
    m["person"] = m.title
    m["arm"] = arm_from(m, f.eq("DM"), f.eq("Family history negative"))
    m["condition"] = np.where(m.arm.eq("case"), "type 2 diabetes", "no family history")
    m["age"], m["sex"], m["bmi"] = pd.to_numeric(ch(m, "age"), errors="coerce"), ch(m, "gender"), pd.to_numeric(ch(m, "body mass"), errors="coerce")
    finish(n, acc, x, m, kind="log2", title="Skeletal muscle in type 2 diabetes (10) vs no family history (15), basal", cls="type 2 diabetes", gtex=MUS, design="groups", source="same", tissue="skeletal muscle",
           notes="Vastus lateralis; 25 persons with a family history but no diabetes are not used. Diagnosis from the 'family history: DM' field. BMI given.")


@reg
def b_muscle_gse22309():
    n, acc = "c97_muscle_gse22309", "GSE22309"
    m, x = arr(n, acc)
    s, ag = ch(m, "status"), ch(m, "agent")
    m["person"] = m.title
    m["arm"] = arm_from(m, ag.eq("untreated") & s.eq("diabetic"), ag.eq("untreated") & s.eq("insulin sensitive"))
    m["condition"] = np.where(m.arm.eq("case"), "type 2 diabetes (before insulin)", "insulin sensitive (before insulin)")
    finish(n, acc, x, m, kind="log2", title="Skeletal muscle, type 2 diabetes vs insulin-sensitive, before insulin (GPL91)", cls="type 2 diabetes", gtex=MUS, design="groups", source="same",
           tissue="skeletal muscle", notes="Only the basal (untreated) biopsy of each person; 'insulin resistant' non-diabetics not used. Person id = the CEL name of the basal sample (unique; insulin-stimulated samples carry the next number and are dropped). "
           "HG-U95A arrays (GPL91): older, fewer genes.")


@reg
def b_muscle_gse19420():
    n, acc = "c97_muscle_gse19420", "GSE19420"
    m, x = arr(n, acc)
    g = ch(m, "group")
    m["person"] = m.title.str.split("_").str[0]
    m["arm"] = arm_from(m, g.eq("T2DM T0"), g.eq("NGT"))
    m["condition"] = np.where(m.arm.eq("case"), "type 2 diabetes (before training)", "normal glucose tolerance")
    m["age"] = pd.to_numeric(ch(m, "age"), errors="coerce")
    m["bmi"] = pd.to_numeric(ch(m, "bmi"), errors="coerce")
    finish(n, acc, x, m, kind="log2", title="Skeletal muscle, type 2 diabetes (10) vs normal glucose tolerance (12), before exercise training", cls="type 2 diabetes", gtex=MUS, design="groups",
           source="same", tissue="skeletal muscle", notes="Men, vastus lateralis; T2DM at week 0 only (week 52 dropped); IGT group not used.")


@reg
def b_muscle_gse202295():
    n, acc = "c97_muscle_gse202295", "GSE202295"
    m, _ = single(n, acc)
    d, tp = ch(m, "diagnosis"), ch(m, "timepoint")
    m["person"] = m.title.str.extract(r"^(\w+_\d+)")[0]
    b = tp.eq("Basal")
    m["arm"] = arm_from(m, b & d.eq("T2D"), b & d.eq("NGT"))
    m["condition"] = np.where(m.arm.eq("case"), "type 2 diabetes (basal)", "normal glucose tolerance (basal)")
    m["age"], m["bmi"] = pd.to_numeric(ch(m, "age"), errors="coerce"), pd.to_numeric(ch(m, "bmi"), errors="coerce")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Skeletal muscle, type 2 diabetes vs normal glucose tolerance, basal biopsy before exercise", cls="type 2 diabetes", gtex=MUS, design="groups",
           source="same", tissue="skeletal muscle", notes="Men; basal (rest) biopsy only; post-exercise and recovery biopsies of the same persons dropped.")


@reg
def b_muscle_gse36398():
    n, acc = "c97_muscle_gse36398", "GSE36398"
    m, x = arr(n, acc)
    t, d = ch(m, "tissue"), ch(m, "disease state")
    m["person"] = ch(m, "subject")
    b = t.eq("Biceps")
    m["arm"] = arm_from(m, b & d.eq("FSHD"), b & d.eq("control"))
    m["condition"] = np.where(m.arm.eq("case"), "facioscapulohumeral dystrophy", "unaffected relative")
    m["age"], m["sex"], m["batch"] = pd.to_numeric(ch(m, "age"), errors="coerce"), ch(m, "sex"), ch(m, "batch")
    finish(n, acc, x, m, kind="log2", title="FSHD biceps vs first-degree unaffected relatives' biceps", cls="muscular dystrophy (FSHD)", gtex=MUS, design="groups", source="same", tissue="skeletal muscle (biceps)",
           notes="Biceps only (deltoid of the same persons not used). Controls are unaffected first-degree relatives. Sex unbalanced (mostly women). Array batch in 'batch'.")


@reg
def b_muscle_gse115650():
    n, acc = "c97_muscle_gse115650", "GSE115650"
    m, _ = single(n, acc)
    s = ch(m, "subject status")
    m["person"] = m.title
    m["arm"] = arm_from(m, s.str.contains("FSHD"), s.eq("Control"))
    m["condition"] = np.where(m.arm.eq("case"), "FSHD", "control")
    m["age"], m["sex"], m["batch"] = pd.to_numeric(ch(m, "age"), errors="coerce"), ch(m, "gender"), ch(m, "batch")
    finish(n, acc, counts(n, acc), m, kind="counts", title="FSHD (34) vs control (9) quadriceps/muscle biopsies, RNA-seq (MRI-informed)", cls="muscular dystrophy (FSHD)", gtex=MUS, design="groups", source="same",
           tissue="skeletal muscle", notes="MRI-informed biopsies of FSHD patients vs control quadriceps; control details (site, sex) not in sample fields. Batch field only for patients.")


@reg
def b_muscle_gse56787():
    n, acc = "c97_muscle_gse56787", "GSE56787"
    m, _ = single(n, acc)
    t = ch(m, "tissue")
    bio = t.str.contains("biopsy")
    m["person"] = m.title
    m["arm"] = arm_from(m, bio & t.str.startswith("FSHD"), bio & t.str.startswith("Control"))
    m["condition"] = np.where(m.arm.eq("case"), t.str.replace(" Muscle biopsy", ""), "control")
    m["sex"] = ch(m, "gender")
    finish(n, acc, counts(n, acc), m, kind="counts", title="FSHD1 + FSHD2 (15) vs control (9) muscle biopsies, RNA-seq", cls="muscular dystrophy (FSHD)", gtex=MUS, design="groups", source="same",
           tissue="skeletal muscle", notes="Biopsies only (myoblasts and myotubes dropped); FSHD1 and FSHD2 pooled (condition column keeps the type). Muscle site not given.")


@reg
def b_muscle_gse143323():
    n, acc = "c97_muscle_gse143323", "GSE143323"
    m, _ = single(n, acc)
    d = ch(m, "patient diagnosis")
    m["person"] = m.title
    m["arm"] = arm_from(m, d.eq("dermatomyositis"), d.eq("normal"))
    m["condition"] = np.where(m.arm.eq("case"), "dermatomyositis", "normal muscle")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Dermatomyositis (39) vs normal (20) muscle biopsies, RNA-seq", cls="myositis (dermatomyositis)", gtex=MUS, design="groups", source="same", tissue="skeletal muscle",
           notes="Cross-sectional biopsies; muscle site not given. Not the same accession as myositis_gse220915; overlap of persons not checked.")


@reg
def b_muscle_gse128470():
    n, acc = "c97_muscle_gse128470", "GSE128470"
    m, x = arr(n, acc)
    d = ch(m, "disease state")
    m["person"] = m.title
    m["arm"] = arm_from(m, ~d.eq("Normal"), d.eq("Normal"))
    m["condition"] = d
    m["site"] = m.source_name_ch1
    finish(n, acc, x, m, kind="log2", title="Idiopathic inflammatory myopathies (65) vs normal (12) muscle, GPL96", cls="myositis", gtex=MUS, design="groups", source="same", tissue="skeletal muscle",
           notes="Cases pooled across DM, PM, IBM, necrotizing and non-specific myositis (type in 'condition'); one sample per person assumed from the titles. Possible overlap with GSE3307 / GSE39454 not checked.")


@reg
def b_muscle_gse100281():
    n, acc = "c97_muscle_gse100281", "GSE100281"
    m, x = arr(n, acc)
    d = ch(m, "disease state")
    m["person"] = m.title
    m["arm"] = arm_from(m, d.eq("COPD"), d.eq("Healthy"))
    m["condition"] = np.where(m.arm.eq("case"), "COPD", "healthy")
    finish(n, acc, x, m, kind="log2", title="COPD (79) vs healthy (16) quadriceps biopsies (HuGene 1.1 ST)", cls="COPD (muscle)", gtex=MUS, design="groups", source="same", tissue="skeletal muscle (quadriceps)",
           notes="Platform GPL11532. No age/sex fields in the sample records.")


@reg
def b_muscle_gse27536():
    n, acc = "c97_muscle_gse27536", "GSE27536"
    m, x = arr(n, acc)
    d, ex = ch(m, "disease state"), ch(m, "exercise state")
    m["person"] = m.source_name_ch1.str.replace(r"^(Sedentary|Trained) ", "", regex=True) + "_" + ch(m, "individual")
    s = ex.eq("sedentary")
    m["arm"] = arm_from(m, s & d.str.contains("COPD"), s & d.eq("healthy"))
    m["condition"] = np.where(m.arm.eq("case"), "COPD (sedentary, before training)", "healthy (sedentary)")
    m["severity"] = ch(m, "bmi")
    finish(n, acc, x, m, kind="log2", title="COPD (15) vs healthy (12) vastus lateralis before exercise training", cls="COPD (muscle)", gtex=MUS, design="groups", source="same", tissue="skeletal muscle",
           notes="Sedentary (pre-training) samples only; trained samples of the same persons dropped. 'severity' column holds BMI class (normal / low BMI COPD). The person id is the group plus the individual "
           "number, and uniqueness is asserted.")


@reg
def b_muscle_gse130563():
    n, acc = "c97_muscle_gse130563", "GSE130563"
    import build_common as C
    (m, probes), = B.series_matrix(n, acc).values()
    e = C.entrez_symbols(n)
    pm = pd.Series({p: str(p).split("_")[0] for p in probes.index})
    x = C.array_with_probe_map(n, m.platform_id.iloc[0], probes, e.reindex(pm.values).set_axis(pm.index).fillna(""))
    d = ch(m, "diagnosis")
    t = m.title.str.lower()
    ctrl = t.str.contains("non-cancer")
    case = t.str.contains("pdac|cachectic|cancer") & ~ctrl & ~t.str.contains("pancreatitis")
    m["person"] = m.title
    m["arm"] = arm_from(m, case, ctrl)
    m["condition"] = np.where(m.arm.eq("case"), "pancreatic cancer", "non-cancer surgical control")
    m["age"], m["sex"] = pd.to_numeric(ch(m, "age"), errors="coerce"), ch(m, "sex")
    m["severity"] = t.where(case, "")
    finish(n, acc, x, m, kind="log2", title="Rectus abdominis muscle, pancreatic cancer (cachectic/non-cachectic) vs non-cancer controls", cls="cancer cachexia (pancreatic)", gtex=MUS, design="groups",
           source="differs", tissue="skeletal muscle (rectus abdominis)", notes="Controls are patients operated for benign lesions; chronic pancreatitis group not used. Cases pooled; cachexia status in 'severity' (title).")


def pdac_pair(acc, tissue_key, gtex, tissue):
    n = f"c97_{tissue_key}_{acc.lower()}"
    m, _ = single(n, acc)
    t = ch(m, "tissue")
    sel = t.str.contains("Rectus") if tissue_key == "muscle" else t.str.contains("Subcutaneous")
    dg = ch(m, "diagnosis")
    m["person"] = m.title.str.extract(r"^([A-Z]\d+)")[0]
    m["arm"] = arm_from(m, sel & dg.str.contains("Pancreatic"), sel & dg.eq("None"))
    m["condition"] = np.where(m.arm.eq("case"), "pancreatic ductal adenocarcinoma", "no cancer")
    m["sex"] = ch(m, "sex")
    return n, acc, m


@reg
def b_muscle_gse133979():
    n, acc, m = pdac_pair("GSE133979", "muscle", MUS, "")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Rectus abdominis muscle, PDAC (23) vs non-cancer (11), Ion AmpliSeq transcriptome", cls="cancer cachexia (pancreatic)", gtex=MUS, design="groups", source="same",
           tissue="skeletal muscle (rectus abdominis)", notes="Muscle and adipose of the same persons (adipose bundle separate). Ion AmpliSeq targeted transcriptome: ~20k genes but clock-gene coverage must be checked. Controls: non-cancer surgical patients.")


# ------------------------------------------------------------------ fat
@reg
def b_fat_gse133979():
    n, acc, m = pdac_pair("GSE133979", "fat", SC, "")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Subcutaneous adipose, PDAC (24) vs non-cancer (10), Ion AmpliSeq transcriptome", cls="cancer cachexia (pancreatic)", gtex=SC, design="groups", source="same",
           tissue="subcutaneous adipose", notes="Same persons as the muscle bundle. Ion AmpliSeq coverage of clock genes to check.")


@reg
def b_fat_gse27951():
    n, acc = "c97_fat_gse27951", "GSE27951"
    m, x = arr(n, acc, "GPL570")
    c = ch(m, "clinical status")
    m["person"] = m.title.str.extract(r"\((\d+)\)")[0]
    m["arm"] = arm_from(m, c.eq("DM"), c.eq("NGT"))
    m["condition"] = np.where(m.arm.eq("case"), "type 2 diabetes (obese)", "normal glucose tolerance (obese)")
    m["age"], m["bmi"] = pd.to_numeric(ch(m, "age"), errors="coerce"), pd.to_numeric(ch(m, "bmi"), errors="coerce")
    finish(n, acc, x, m, kind="log2", title="Subcutaneous adipose of obese persons: type 2 diabetes (12) vs normal glucose tolerance (11)", cls="type 2 diabetes", gtex=SC, design="groups", source="same",
           tissue="subcutaneous adipose", notes="Obese cohort (BMI ~30-42); IGT group not used. Mouse adipocyte samples of the series are on another platform and ignored.")


@reg
def b_fat_gse20950_sc():
    return _gse20950("subcutaneous", SC, "c97_fat_gse20950")


@reg
def b_fat_gse20950_om():
    return _gse20950("omental", OM, "c97_fat_gse20950om")


def _gse20950(depot, gtex, n):
    acc = "GSE20950"
    m, x = arr(n, acc)
    t, ms = ch(m, "tissue"), ch(m, "metabolic status")
    m["person"] = m.title.str.lower().str.extract(r"(insulin (?:resistant|sensitive) patient \d+)")[0]
    d = t.str.contains(depot)
    m["arm"] = arm_from(m, d & ms.eq("insulin resistant"), d & ms.eq("insulin sensitive"))
    m["condition"] = ms
    m["sex"] = ch(m, "gender")
    finish(n, acc, x, m, kind="log2", title=f"Obese {depot} adipose: insulin resistant vs insulin sensitive (gastric bypass)", cls="insulin resistance (obese)", gtex=gtex, design="groups",
           source="same", tissue=f"{depot} adipose", notes="Obese patients at gastric bypass, classified by insulin sensitivity; subcutaneous and omental samples of the same persons are in separate bundles. "
           "GSE15773 (pilot, same lab and design, 'patient 1-6') is not used because it may be part of this series (not verified).")


@reg
def b_fat_gse141432():
    n, acc = "c97_fat_gse141432", "GSE141432"
    m, _ = single(n, acc)
    c = ch(m, "condition")
    m["person"] = m.title.str.split(", ").str[-1]
    m["arm"] = arm_from(m, c.str.startswith("Obese"), c.eq("Lean"))
    m["condition"] = c
    m["sex"] = ch(m, "sex")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Subcutaneous white adipose, obese NGT/T2D (16) vs lean (9), RNA-seq", cls="obesity", gtex=SC, design="groups", source="same", tissue="subcutaneous adipose",
           notes="Cases pooled across obese NGT and obese T2D (kept in 'condition'). Depot not stated in the sample record (WAT, probably subcutaneous, from the study title context): unverified.")


@reg
def b_fat_gse94752():
    n, acc = "c97_fat_gse94752", "GSE94752"
    m, x = arr(n, acc)
    d = ch(m, "disease status")
    m["person"] = m.title
    m["arm"] = arm_from(m, d.eq("obese"), d.eq("lean"))
    m["condition"] = np.where(m.arm.eq("case"), "obese women (" + m.source_name_ch1.str.replace("WAT, ", "") + ")", "lean women")
    finish(n, acc, x, m, kind="log2", title="Abdominal subcutaneous WAT, obese (39) vs lean (9) women (HuGene 1.1 ST)", cls="obesity", gtex=SC, design="groups", source="same", tissue="subcutaneous adipose",
           notes="Obese insulin sensitive (OIS 21) and resistant (OIR 18) pooled. GSE94753 is the superseries that also holds cultured-adipocyte samples, not used. Titles are anonymous ids (unique).")


@reg
def b_fat_gse156906():
    n, acc = "c97_fat_gse156906", "GSE156906"
    m, _ = single(n, acc)
    c = ch(m, "condition")
    m["person"] = m.title
    m["arm"] = arm_from(m, c.isin(["MHO", "MUO"]), c.eq("MHL"))
    m["condition"] = c
    finish(n, acc, counts(n, acc), m, kind="counts", title="Subcutaneous adipose, obese (MHO 25 + MUO 27) vs metabolically healthy lean (14), RNA-seq", cls="obesity", gtex=SC, design="groups", source="same",
           tissue="subcutaneous adipose", notes="Baseline samples; metabolic health class in 'condition'.")


@reg
def b_fat_gse162653():
    n, acc = "c97_fat_gse162653", "GSE162653"
    m, _ = single(n, acc)
    b, tp = ch(m, "bmi group"), ch(m, "time point")
    m["person"] = m.title.str.extract(r"WAT, (\d+)_")[0]
    w0 = tp.eq("Week-0")
    m["arm"] = arm_from(m, w0 & b.eq("Obese"), w0 & b.eq("Normal weight"))
    m["condition"] = np.where(m.arm.eq("case"), "obese (week 0)", "normal weight (week 0)")
    finish(n, acc, counts(n, acc), m, kind="counts", title="White adipose, obese (10) vs normal weight (10) before fish-oil/corn-oil, RNA-seq", cls="obesity", gtex=SC, design="groups", source="same",
           tissue="white adipose", notes="Week-0 samples only. Depot not stated in the sample record (presumably subcutaneous); the person id is parsed from the title ('WAT, 001_V2'): the "
           "V2 suffix is the visit and may not be week 0, check the person-uniqueness assert.")


@reg
def b_fat_gse110729():
    n, acc = "c97_fat_gse110729", "GSE110729"
    m, _ = single(n, acc)
    d = ch(m, "disease state")
    m["person"] = m.title
    m["arm"] = arm_from(m, d.eq("Obese"), d.eq("lean"))
    m["condition"] = d
    m["age"], m["bmi"] = pd.to_numeric(ch(m, "age"), errors="coerce"), pd.to_numeric(ch(m, "bmi"), errors="coerce")
    finish(n, acc, counts(n, acc), m, kind="counts", title="Subcutaneous white adipose, obese (13) vs lean (15) women, RNA-seq", cls="obesity", gtex=SC, design="groups", source="same",
           tissue="subcutaneous adipose", notes="Women only; BMI and age in the record.")


if __name__ == "__main__":
    for k in sys.argv[1:] or list(BUILD):
        print("==", k, flush=True)
        try:
            BUILD[k]()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            print(f"!! {k} FAILED: {e}")
