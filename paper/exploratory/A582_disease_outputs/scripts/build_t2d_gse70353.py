"""Bundle: subcutaneous adipose tissue of a population cohort, BMI as severity (GSE70353)."""
import numpy as np, pandas as pd
import bundle as B

n = "t2d_fat_gse70353"
(m, x), = B.series_matrix(n, "GSE70353").values()
g = lambda c: pd.to_numeric(m[c], errors="coerce")
bmi = g("bmi")
extra = {c: g(c) for c in ("whr", "p_crp", "matsuda", "p_adipon", "s_hdlc", "s_tottg") if c in m}
m = m.assign(person="fat_" + m.title.astype(str), tissue="subcutaneous adipose tissue",
             arm=pd.Series(np.where(bmi >= 30, "case", np.where(bmi < 25, "control", None)), index=m.index),
             condition=np.where(bmi >= 30, "obese (BMI>=30)", np.where(bmi < 25, "BMI<25", "overweight (25-30), outside arms")),
             severity=bmi, bmi=bmi, age=g("age"), sex=m.gender.str.lower(), **extra)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE70353", disease_class="obesity", kind="log2",
       title="Subcutaneous adipose tissue in a population cohort (METSIM), BMI",
       notes="Men, population cohort, one sample per person (running id from title). severity = BMI; arm case BMI>=30, control BMI<25, BMI 25-30 kept "
             "with arm NaN. Single centre, no batch in GEO. Non-diabetic and diabetic participants mixed (matsuda and other traits kept where given).")
