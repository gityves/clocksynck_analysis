"""A515 power note: permutation SD of the paired fibroblast volume trend with an exposure (A514 pairs, host, swap
seed 515). The null permutes the exposure across patients within stratum, so its SD depends on the patients and strata,
not on which value each patient carries: a random continuous exposure over the A514 fibroblast patients gives it (an
upper bound on the patients with a deficit, who are a subset). No deficit is read. -> output/a515/power.csv"""
import numpy as np
import pandas as pd

import a514 as A
from clocksync.config import limit_threads
from clocksync.moments import paired_contrast
from clocksync.waveform import gtex

limit_threads()
t = A.load()
wf = gtex()
host = A.hosts(t, wf)
case, ref, _ = A.PAIRS["fibroblast"]
both = sorted(set(t.donor[t.compartment == case]) & set(t.donor[t.compartment == ref]) & set(host[case].index))
ex = pd.Series(np.random.default_rng(515).normal(size=len(both)), index=both)
m = paired_contrast(t, {"clock": wf}, {case: ref}, host, n_perm=2000, seed=515, style="fit4", exposure=ex)
v = m[m.axis == "volume"].iloc[0]
out = pd.DataFrame([dict(compartment=case, n=int(v.n), null_sd=float(v.sd), mde=A.MDE_K * float(v.sd),
                         needed=abs(A.EXPECTED), decidable=A.MDE_K * float(v.sd) <= abs(A.EXPECTED))])
(A.OUT / "a515").mkdir(exist_ok=True)
out.to_csv(A.OUT / "a515" / "power.csv", index=False)
print(out.to_string(index=False))
