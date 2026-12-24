"""Bundle: four brain regions, cognitively intact people of all ages and Alzheimer's cases (GSE48350)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "brain_ad_gse48350"
(m, x), = B.series_matrix(n, "GSE48350").values()
ad = m.description == "post-mortem tissue"
intact = m.individual.str.extract(r"^([\w-]+),\s*(\w+)")
adid = m.title.str.extract(r"_AD_(\d+)$")[0]
person = np.where(ad, "AD_" + adid.fillna(""), "ctl_" + intact[0].fillna("") + "_" + intact[1].fillna(""))
person = pd.Series(person, index=m.index)
person[(~ad) & intact[0].isna()] = "own_" + m.index[(~ad) & intact[0].isna()]
reg = m["brain region"].str.replace("post-central", "postcentral")
g = lambda c: pd.to_numeric(m[c], errors="coerce")
braak = m["braak stage"].map({"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "V-VI": 5.5})
chk = pd.DataFrame({"p": person[ad], "age": g("age (yrs)")[ad], "sex": m.gender[ad]}).groupby("p").nunique()
print("AD ids with inconsistent age/sex across rows:", int(((chk.age > 1) | (chk.sex > 1)).sum()), "of", len(chk))
m = m.assign(person=person, tissue=reg, arm=np.where(ad, "case", "control"), condition=np.where(ad, "Alzheimer's disease", "cognitively intact"),
             age=g("age (yrs)"), sex=m.gender, severity=braak, braak=m["braak stage"], apoe=m["apoe genotype"].replace("", np.nan), mmse=g("mmse"),
             batch=np.where(ad, "AD set (2014, scanner GCS3000)", "intact set (2008)"))
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE48350", disease_class="neurodegeneration", kind="log2",
       title="Entorhinal cortex, hippocampus, postcentral and superior frontal gyrus: cognitively intact (ages 20-99) and Alzheimer's",
       notes="Controls are 171 samples of cognitively intact people aged 20-99 (age kept, use it); AD cases (80 samples, 4 regions, Braak, ApoE, MMSE) were added later, "
             "so arm is completely confounded with submission batch and scan date (column batch). Donor ids from the 'individual' field (intact) and from the trailing number "
             "of the AD titles (AD_n): the AD key is an inference from titles (consistency check printed at build time). Controls are much younger than AD cases on average. "
             "No PMI, pH or RIN in GEO. Probe-sharing fix applied (clock gene first).")
