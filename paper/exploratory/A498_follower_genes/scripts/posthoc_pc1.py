"""A498 post hoc E (2026-12-15, after the score): what is the first principal component of non-clock expression that the
follower screen picked up?  Per cancer: its share of patient-level variance, |r| with log depth, log cells and log
median UMI, and |complex correlation| with the 14-gene clock state (halves summed).  -> output/posthoc/pc1.csv"""
import warnings

import numpy as np
import pandas as pd

import a498 as A

warnings.filterwarnings("ignore")
halves, _ = A.M.load_halves()
rows = []
for c, h in sorted(halves.items()):
    cA, cB = h.counts(A.universe(h))
    yS = h.R @ np.log((cA + cB + 0.5) / (h.dA + h.dB)[:, None])
    yS = (yS - yS.mean(0)) / (yS.std(0) + 1e-9)
    U, s, _ = np.linalg.svd(yS, full_matrices=False)
    z = U[:, 0]
    kA, kB = A.zstate_counts(h, *h.counts(A.BASE.genes), A.BASE)
    k = kA + kB - (kA + kB).mean()
    r = lambda x: abs(np.corrcoef(z, h.R @ x)[0, 1])  # noqa: E731
    rows.append(dict(cancer=c, patients=h.n, var_pc1=s[0] ** 2 / np.sum(s ** 2), r_depth=r(np.log(h.dA + h.dB)),
                     r_cells=r(np.log(h.nA + h.nB)), r_median_umi=r(np.log(h.a.median_umi.to_numpy(float) + 1)),
                     rho_clock_state=abs(np.sum((z - z.mean()) * np.conj(k)) / np.sqrt(np.sum((z - z.mean()) ** 2) * np.sum(abs(k) ** 2)))))
out = A.OUT / "posthoc"
out.mkdir(exist_ok=True)
pd.DataFrame(rows).to_csv(out / "pc1.csv", index=False)
print(pd.DataFrame(rows).round(3).to_string(index=False))
