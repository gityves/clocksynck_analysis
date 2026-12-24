"""Bundles: skin, lesional against uninvolved or healthy skin (GSE121212, GSE157194, GSE30999, GSE13355; local files)."""
import sys
import numpy as np, pandas as pd
import bundle as B, build_common as C

S = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/skin_lesional/"
which = sys.argv[1:] or ["GSE121212", "GSE157194", "GSE30999", "GSE13355"]

if "GSE121212" in which:
    n = "skin_gse121212"
    C.use_local(n, [S + "GSE121212/GSE121212_series_matrix.txt.gz", S + "GSE121212/GSE121212_readcount.txt.gz"])
    (m, _), = B.series_matrix(n, "GSE121212").values()
    x = pd.read_csv(S + "GSE121212/GSE121212_readcount.txt.gz", sep="\t", index_col=0).T.astype(np.float32)
    x.columns = B._symbols(x.columns)
    x = B._collapse(x, "sum")
    x.index = x.index.map(dict(zip(m.title, m.index)))
    x = x[x.index.notna()]
    dz = m["patient's condition"].map({"AD": "atopic dermatitis", "PSO": "psoriasis", "CTRL": "healthy"})
    st = m["skin type"]
    lesion = st.isin(["lesional", "chronic_lesion"])
    m = m.assign(person=m.title.str.extract(r"^([A-Z]+_\d+)")[0], tissue="skin", arm=np.where(lesion, "case", "control"),
                 condition=np.where(st == "healthy", "healthy", np.where(lesion, dz, dz + " non-lesional")), skin_type=st, disease=dz)
    B.save(n, x, m, acc="GSE121212", disease_class="skin", kind="counts", title="Psoriasis, atopic dermatitis and healthy skin biopsies",
           notes="Paired: lesional (case) and non-lesional (control) biopsy of the same AD or PSO person (person id from title); healthy people are control with condition "
                 "'healthy' (one biopsy). Chronic AD lesions (6) are case. Authors' read counts by gene symbol (local). No age/sex/batch in GEO. "
                 "A few persons have one skin type only.")

if "GSE157194" in which:
    n = "skin_ad_gse157194"
    C.use_local(n, [S + "GSE157194/GSE157194_series_matrix.txt.gz", S + "GSE157194/GSE157194_Raw_gene_counts_matrix.txt.gz"])
    (m, _), = B.series_matrix(n, "GSE157194").values()
    x = pd.read_csv(S + "GSE157194/GSE157194_Raw_gene_counts_matrix.txt.gz", sep="\t", index_col=0).T.astype(np.float32)
    x = C.ensembl_to_symbol(x)
    x.index = x.index.map(dict(zip(m.title, m.index)))
    x = x[x.index.notna()]
    les = m.title.str.contains("_AL_")
    m = m.assign(person=m["patient id"], tissue="skin", arm=np.where(les, "case", "control"),
                 condition=np.where(les, "atopic dermatitis lesional", "atopic dermatitis non-lesional"),
                 timepoint=m.timepoint.str.extract(r"\((m\d)\)")[0], response=np.nan, therapy=m.therapy.replace("", "none (baseline)"))
    B.save(n, x, m, acc="GSE157194", disease_class="skin", kind="counts", title="Atopic dermatitis lesional and non-lesional skin before and after dupilumab or cyclosporine",
           notes="Paired: lesional (AL, case) and non-lesional (AN, control) biopsy per patient; timepoint m0 (baseline) or m3 (on therapy, dupilumab / cyclosporine in `therapy`). "
                 "Use m0 only for untreated comparisons. No healthy controls, no age/sex/batch, no response column in GEO.")

if "GSE30999" in which:
    n = "skin_pso_gse30999"
    C.use_local(n, [S + "GSE30999/GSE30999_series_matrix.txt.gz"])
    (m, x), = B.series_matrix(n, "GSE30999").values()
    ls = m["biopsy type"].str.contains("LS")
    m = m.assign(person=m["subject"], tissue="skin", arm=np.where(ls, "case", "control"), condition=np.where(ls, "psoriasis lesion", "psoriasis non-lesional"))
    B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE30999", disease_class="skin", kind="log2", title="Moderate-to-severe psoriasis, 85 lesional / non-lesional pairs",
           notes="85 NL and 85 LS biopsies; 81 persons have both (same subject id), 8 have one. No healthy controls, no age/sex/batch in GEO.")

if "GSE13355" in which:
    n = "skin_pso_gse13355"
    C.use_local(n, [S + "GSE13355/GSE13355_series_matrix.txt.gz"])
    (m, x), = B.series_matrix(n, "GSE13355").values()
    code = m.title.str.extract(r"Individual_(\d+)_(NN|PN|PP)")
    m = m.assign(person="ind_" + code[0], tissue="skin", arm=np.where(code[1] == "PP", "case", "control"),
                 condition=code[1].map({"NN": "healthy", "PN": "psoriasis non-lesional", "PP": "psoriasis lesion"}), skin_code=code[1])
    B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE13355", disease_class="skin", kind="log2", title="Psoriasis lesional, uninvolved and healthy skin",
           notes="Codes from titles: NN healthy (control, condition 'healthy'), PN uninvolved psoriatic skin (control), PP lesion (case); pairing PN/PP by shared Individual id "
                 "(verify count of paired persons in meta). No age/sex/batch in GEO.")
