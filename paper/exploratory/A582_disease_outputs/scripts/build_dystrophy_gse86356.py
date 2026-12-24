"""Bundle: myotonic dystrophy type 1 muscle and heart against non-DM tissue (GSE86356; RNA-seq)."""
import numpy as np, pandas as pd
import bundle as B

n = "dystrophy_dm1_gse86356"
(m, _), = B.series_matrix(n, "GSE86356").values()
dc = m["disease classification"]
m = m.assign(person=m["anonymized center identifier"] + "_" + m["anonymized patient identifier"], tissue=m.tissue,
             arm=np.where(dc == "None", "control", np.where(dc == "myotonic dystrophy type 1", "case", None)),
             condition=dc.replace({"None": "non-DM control"}), batch=m["anonymized center identifier"], tissue_source=m.source)
x = B.ncbi_counts(n, "GSE86356")
B.save(n, x, m, acc="GSE86356", disease_class="muscle", kind="counts",
       title="Myotonic dystrophy type 1 muscle and heart, controls",
       notes="Person = centre + anonymised patient id; several tissues for a few persons (muscles, heart). case = DM1; DMD (1) and DM2 (1) keep arm NaN. "
             "batch = centre (A-D). tissue_source (biopsy vs autopsy) differs between samples; autopsy: cases 28 of 94, controls 4 of 27 (mild confound); "
             "muscle group differs between arms (controls mostly quadriceps and tibialis anterior). No age/sex in GEO.")
