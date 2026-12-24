"""Bundle: left and right atrium of mitral-regurgitation patients in sinus rhythm or atrial fibrillation (GSE115574; U133 Plus 2)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "heart_af_gse115574"
(m, x), = B.series_matrix(n, "GSE115574").values()
af = m["disease state"].str.startswith("atrial")
m = m.assign(person=m.title.str.replace(r"[LR]$", "", regex=True), tissue=np.where(m.title.str.endswith("L"), "left atrium", "right atrium"),
             arm=np.where(af, "case", "control"), condition=np.where(af, "atrial fibrillation", "sinus rhythm"))
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE115574", disease_class="cardiac_arrhythmia", kind="log2",
       title="Left and right atrial tissue, atrial fibrillation vs sinus rhythm, severe mitral regurgitation",
       notes="Small: 16 sinus-rhythm and 15 AF persons (below 20). All patients have severe degenerative mitral regurgitation, so controls are cardiac patients in "
             "one surgical series (one collection). Paired left and right atrium per person (id from title, with L/R stripped); some persons may lack one side. "
             "No age/sex/batch in GEO (age and sex absent).")
