"""A505 post hoc (E): heart-kidney gate with each shared fetus left out in turn."""
import sys, warnings
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a505
warnings.filterwarnings("ignore")
t, wf = a505.a502.capture("e2b_fetal")
hk = t[t.compartment.isin(["heart", "kidney"])]
both = sorted(set(hk.resection[hk.compartment == "heart"]) & set(hk.resection[hk.compartment == "kidney"]))
rows = []
for d in [None] + both:
    sub = t if d is None else t[t.resection != d]
    g = a505.dataset(sub, ["heart", "kidney"], wf).gate(n_perm=1000, seed=0)
    rows.append(dict(left_out=d or "none", stratum=None if d is None else hk.stratum[hk.resection == d].iloc[0],
                     p_pairing=g.p_pairing, p_acrophase=g.p_acrophase, pairing_z=g.pairing_z, passes=g.passes))
d = pd.DataFrame(rows)
d.to_csv(HERE.parent / "output" / "loo_heart_kidney.csv", index=False)
print(d.round(4).to_string(index=False))
