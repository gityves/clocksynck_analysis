"""Bundle: prostate (transition zone) tissue of men with BPH in the MTOPS trial, one or two matched non-progressors per case (cont1, cont2) and non-progressors, baseline and follow-up (GSE262946)."""
import numpy as np, pandas as pd
import bundle as B

n = "prostate_bph_gse262946"
(m, _), = B.series_matrix(n, "GSE262946").values()
t = m.title.str.extract(r"pair(\d+)(case|cont\d?)-(\w+)-(\w+)\s")
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person="pair" + t[0] + t[1], tissue="prostate transition zone", arm=np.where(t[1] == "case", "case", "control"),
             condition=np.where(t[1] == "case", "BPH clinical progression", "BPH non-progression (matched)"),
             timepoint=t[3].map({"BL": "baseline", "FU": "follow-up"}), age=g("baseline age"), severity=g("baseline auass"), auass=g("baseline auass"),
             tz_volume=g("baseline tzvol"), side=m.side, race=m.race, therapy=m.treatment, sample_code=t[2])
B.save(n, B.ncbi_counts(n, "GSE262946"), m, acc="GSE262946", disease_class="prostate", kind="counts",
       title="MTOPS BPH prostate tissue: progression cases and matched controls, baseline and follow-up, four treatment arms",
       notes="NOT normal prostate: every man has BPH. arm = MTOPS nested case-control status (case = clinical progression, control = matched non-progressor); person = pair + status "
             "(baseline and follow-up of the same man, timepoint column; title code P, F, D, C = placebo, finasteride, doxazosin, combination, kept as sample_code). Follow-up samples are on placebo, "
             "doxazosin, finasteride or combination (`therapy`): use baseline for untreated comparisons. severity = baseline AUA symptom score (also tz_volume, age, race, side). "
             "Men only; no batch in GEO. Only 77 of the 216 GEO samples are in NCBI's uniform counts (65 persons, 12 with both timepoints), so the bundle holds that subset.")
