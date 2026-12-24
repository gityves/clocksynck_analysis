"""Bundle: kidney transplant biopsies, rejection against non-rejection (GSE98320; Affymetrix PrimeView)."""
import numpy as np, pandas as pd
import bundle as B

n = "tx_kidney_gse98320"
(m, x), = B.series_matrix(n, "GSE98320").values()
d = m["d96"]
cond = d.map({"TCMR": "T-cell-mediated rejection", "ABMR": "antibody-mediated rejection", "Mixed": "mixed rejection", "NOMOA": "no major abnormalities",
              "IFTA": "IFTA", "AKI": "acute kidney injury", "GN": "glomerulonephritis", "TG": "transplant glomerulopathy", "BK": "BK nephropathy",
              "DiabNeph": "diabetic nephropathy", "Other": "other", "Bord.": "borderline", "ABMRsusp": "suspicious for ABMR"})
arm = np.where(d.isin(["TCMR", "ABMR", "Mixed"]), "case", np.where(d.isin(["Bord.", "ABMRsusp"]), None, "control"))
banff = {k: pd.to_numeric(m[k], errors="coerce") for k in ["g", "cg", "i", "ci", "t", "ct", "v", "cv", "ptc", "c4d"]}
m = m.assign(person=m.title, tissue="kidney allograft biopsy", arm=pd.Series(arm, index=m.index), condition=cond, archetype_cluster=m["archetype cluster"], **banff)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE98320", disease_class="transplant", kind="log2",
       title="Kidney transplant biopsies (1208): TCMR, ABMR, mixed against non-rejection diagnoses",
       notes="Each sample its own person (no patient id; repeat biopsies of one patient cannot be excluded). case = TCMR, ABMR, mixed; control = every non-rejection "
             "diagnosis (no major abnormalities, IFTA, AKI, GN, BK, TG, diabetic nephropathy, other: choose by `condition`); borderline and suspicious-ABMR kept with arm NaN. "
             "Banff lesion scores kept as columns (no single severity). Control group is diseased allografts, not healthy kidneys. No age/sex/batch in GEO.")
