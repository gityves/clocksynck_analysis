"""A569 code check: the package (`clocksync._core.arms`) against the prototype on GTEx solid tissues, 08-18 h. output/check_package.csv"""
import numpy as np
import pandas as pd
import rival as R
from clocksync._core.arms import arms_test, sample_offset
from common import gtex

real, rows = pd.read_csv(R.OUT / "real_c.csv").set_index(["unit", "group"]), []
for tissue in ("Adrenal Gland", "Lung", "Liver", "Heart - Left Ventricle", "Skin - Sun Exposed (Lower leg)", "Esophagus - Mucosa", "Colon - Transverse"):
    pb, don = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
    tod = pb.donor.map(don.tod).to_numpy(float)
    t = pb[(tod >= 8) & (tod <= 18)].reset_index(drop=True).drop(columns=["stratum"], errors="ignore")
    offset = sample_offset(t, R.A.WF, [c for c in t.columns if c not in R.A.META])
    r, old = arms_test(t, R.A.WF, offset, 499, np.random.default_rng(1)), real.loc[(tissue, "GTEx, 08-18 h")]
    rows.append(dict(tissue=tissue, T=r["T"], T_prototype=old["T"], p_rival=r["p_rival"], p_clock=r["p_clock"], arms=r["arms"], prototype=old.call))
t = pd.DataFrame(rows)
t.to_csv(R.OUT / "check_package.csv", index=False)
print(t.round(3).to_string())
