"""Bundle: paediatric duodenal biopsies, coeliac disease and controls (GSE131705; 3'-end RNA-seq)."""
import numpy as np, pandas as pd
import bundle as B

n = "gut_celiac_gse131705"
(m, _), = B.series_matrix(n, "GSE131705").values()
cel = m.diagosis == "celiac"
m = m.assign(person=m.title, tissue="duodenum", arm=np.where(cel, "case", "control"), condition=np.where(cel, "coeliac disease", "control"),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.gender.map({"F": "female", "M": "male"}), batch=m.group,
             ttg_abnormal=m.ttg_abnormal, ttg_over100=m.ttg_over100, abdominal_pain=m.abdominal_pain)
B.save(n, B.ncbi_counts(n, "GSE131705"), m, acc="GSE131705", disease_class="gut", kind="counts",
       title="Paediatric duodenal biopsies: coeliac disease (33) and controls (21)",
       notes="BELOW the size rule: 21 controls. Children; one biopsy per person (id from title); 3'-end Lexogen counts. batch = authors' training/validation "
             "set. Controls are children biopsied for symptoms without coeliac disease. No severity grade (ttg_over100 binary kept).")
