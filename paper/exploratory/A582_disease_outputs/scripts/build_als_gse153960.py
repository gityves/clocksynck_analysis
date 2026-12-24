"""Bundle: NYGC / Target ALS post-mortem CNS regions, ALS against non-neurological controls (GSE153960; RSEM counts, local files)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "als_nygc_gse153960"
A = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/als_nygc_gse153960/"
fc = A + "GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt.gz"
C.use_local(n, [A + "GSE153960-GPL16791_series_matrix.txt.gz", A + "GSE153960-GPL24676_series_matrix.txt.gz", fc])
m = pd.concat([mm for mm, _ in B.series_matrix(n, "GSE153960").values()])
x = pd.read_csv(fc, sep="\t").set_index("EnsemblID").T if False else pd.read_csv(fc, sep="\t")
x = x.set_index("EnsemblID").T.astype(np.float32)
x = C.ensembl_to_symbol(x)
alt = dict(zip(m["sample id alt"], m.index))
x = x[~x.index.duplicated()]
x.index = x.index.map(alt)
x = x[x.index.notna()]
grp = m.group.str.replace("DIsorders", "Disorders")
arm = pd.Series(np.where(grp == "ALS Spectrum MND", "case", np.where(grp == "Non-Neurological Control", "control", None)), index=m.index)
m = m.assign(person=m["subject id"], tissue=m.tissue, arm=arm, condition=grp,
             batch=m.platform_id.map({"GPL16791": "HiSeq2500_GPL16791", "GPL24676": "NovaSeq6000_GPL24676"}), cohort=m.project)
B.save(n, x, m, acc="GSE153960", disease_class="neurodegeneration", kind="counts",
       title="ALS spectrum and controls: cortex, cerebellum, spinal cord regions",
       notes="RSEM expected counts (authors, local), Ensembl ids mapped to symbols. Person = subject id, several CNS regions each. arm: case = 'ALS Spectrum MND' only, "
             "control = 'Non-Neurological Control'; ALS with other neurological disorders, other neurological disorders and pre-fALS keep arm NaN (condition kept). "
             "batch = sequencing platform (HiSeq 2500 vs NovaSeq), cohort (NYGC vs Target ALS) in column cohort; platform/cohort not balanced against arm (not checked). "
             "No age, sex, PMI, RIN in GEO. Region-specific cohort composition differs.")
