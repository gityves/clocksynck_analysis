"""POST HOC (2026-12-23, after A571): systematic shapes with no delay (A521's measured profiles; one arm weaker; A521 with NR1D1 4 h late),
the joint 14-gene and core rate, and the amplitude departures of GTEx tissues for scale."""
import json
import numpy as np
import pandas as pd
import a571 as Z
from joblib import Parallel, delayed

Z.limit_threads(1)
P, setup = Z.prepare("psoriasis"), json.loads((Z.OUT / "setup.json").read_text())
obs = pd.read_csv(Z.OUT / "observed.csv", index_col=0).iloc[:, 0]
p = pd.read_csv(Z.M.EXP / "A521_lesion_profile/output/score/profiles.csv")
p = p[(p.disease == "psoriasis") & (p.readout.astype(str) == "14")].set_index("gene").loc[Z.GENES]
les, non = p.lesion_rel_amp.to_numpy(), p.reverse_rel_amp.to_numpy()
morning = np.mod(Z.PSI * Z.HRS, 24) < 13
late = Z.PSI.copy(); late[Z.NR] += 4 / Z.HRS
arm = lambda f: Z.AMP * np.where(morning, 1, f)
C = {"A521 profiles": ((les, Z.PSI), (non, Z.PSI)), "A521 profiles, NR1D1 4 h late": ((les, late), (non, Z.PSI)),
     **{f"BMAL1 arm x {f}": ((arm(f), Z.PSI), (Z.AMP, Z.PSI)) for f in (.75, .5, .25)}}

def one(shapes, seed):
    rng = np.random.default_rng(seed)
    y = Z.plant(P, shapes, setup["reference"]["share"], 0., rng)
    r = Z.delays(y)
    for s, t in enumerate("LN"):
        r |= {f"{k}_{t}": v for k, v in Z.filters(y, s, rng).items()}
    return r

rows = []
for j, (k, sh) in enumerate(C.items()):
    x = pd.DataFrame(Parallel(12, max_nbytes="1M")(delayed(one)(sh, [571, 9, j, i]) for i in range(200)))
    ok = Z.passes(x, True); a, b = x.d14 >= obs.d14, x.dcore >= obs.dcore
    rows.append(dict(shape=k, passed=ok.mean(), d14=x.d14.median(), dcore=x.dcore.median(), d14_q95=x.d14[ok].quantile(.95), dcore_q95=x.dcore[ok].quantile(.95),
                     late14=(ok & a).mean(), latecore=(ok & b).mean(), both=(ok & a & b).mean()))
    print({c: round(v, 3) if not isinstance(v, str) else v for c, v in rows[-1].items()}, flush=True)
pd.DataFrame(rows).to_csv(Z.OUT / "posthoc_systematic.csv", index=False)
g = pd.read_csv(Z.OUT / "grid.csv")
g["both"] = g.pass_ & (g.d14 >= obs.d14) & (g.dcore >= obs.dcore)
print("joint 14 and core, max over cells", g.groupby(["base", "kind", "amp_sd", "peak_h"]).both.mean().max())
sd = np.array([np.std(np.log(np.asarray(w.amp, float) / Z.AMP)) for w in Z.tissue_shapes()])
print("amplitude log SD of 28 GTEx tissues vs reference: median, q90, max", np.quantile(sd, [.5, .9, 1]).round(2))
print("A521 log SD lesion vs uninvolved", np.std(np.log(les / non)).round(2))
