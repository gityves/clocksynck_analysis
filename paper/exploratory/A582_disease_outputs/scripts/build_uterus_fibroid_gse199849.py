"""Bundle: uterine fibroid, myometrium, pseudocapsule and endometrium of fibroid and non-fibroid patients (GSE199849; RNA-seq)."""
import numpy as np, pandas as pd
import bundle as B

n = "uterus_fibroid_gse199849"
(m, _), = B.series_matrix(n, "GSE199849").values()
uf = m.patient.str.startswith("Uterine")
pid = m.title.str.extract(r"^(D?\d+)_")[0]
tis = m.tissue
arm = pd.Series(np.where(tis == "Fibroid", "case", np.where(tis == "Myometrium", "control", np.where(tis == "Endometrium", np.where(uf, "case", "control"), None))), index=m.index)
cond = tis.str.lower() + np.where(uf, " (fibroid patient)", " (non-fibroid patient)")
m = m.assign(person=pid, tissue=tis, arm=arm, condition=cond, batch=m.batch, cycle_phase=m.cycle_phase.replace("Unknown", np.nan), hmb_status=m.hmb_status.replace("Unknown", np.nan),
             med12_genotype=m.med12_uf_genotype, fibroid_patient=uf.astype(int))
B.save(n, B.ncbi_counts(n, "GSE199849"), m, acc="GSE199849", disease_class="gynaecological", kind="counts",
       title="Uterine fibroids with own myometrium, pseudocapsule and endometrium; non-fibroid patients",
       notes="Person = patient id from title (70 persons, 1-4 tissues each; fibroid paired with own myometrium for 27 persons have both). Define the contrast by `tissue`: fibroid (case) vs "
             "myometrium (control, from fibroid or from non-fibroid patients: see `fibroid_patient`); endometrium case/control = fibroid vs non-fibroid patient; pseudocapsule arm NaN. "
             "batch = sequencing batch 1-3 (given); cycle phase (secretory / proliferative / inactive) kept in `cycle_phase`, also HMB status and MED12 genotype of the fibroid. "
             "No age/sex/race in GEO. Arm vs batch balance not checked here.")
