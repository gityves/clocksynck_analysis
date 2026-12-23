"""A567 post hoc model calculation (E, user's remark): lines synchronised by handling and harvested at one phase.

Each line is a synchronised culture: residual synchrony A (lognormal, SD 0.5 of log A), phase = harvest phase + N(0, spread).
Gene = A * amplitude * cos(phase - acrophase) (GTEx reference) + noise. r_B (as A567) against the harvest phase.
    python harvest_phase.py     # output/harvest_phase.csv
"""
import a567 as A
import numpy as np
import pandas as pd

rng = np.random.default_rng(5672)
psi, amp = np.asarray(A.WF.psi), np.asarray(A.WF.amp)
N = 20000
rows = []
for spread in (0.5, 1.0, 2.0, 3.0):
    for noise in (0.0, 0.2):
        for h in np.arange(0, 24, 1.0):
            a = np.exp(0.5 * rng.standard_normal(N))
            phase = (h + spread * rng.standard_normal(N)) * 2 * np.pi / 24
            y = a[:, None] * amp * np.cos(phase[:, None] - psi) + noise * rng.standard_normal((N, len(psi)))
            rows.append(dict(spread_h=spread, noise=noise, harvest_phase_h=h, r_B=A.r_b(y)))
t = pd.DataFrame(rows)
t.to_csv(A.OUT / "harvest_phase.csv", index=False)
print(pd.DataFrame({"gene": A.GENES, "peak_h": A.PEAK.round(1), "amplitude": amp.round(2)}).T.to_string())
print(t.pivot_table(index="harvest_phase_h", columns=["noise", "spread_h"], values="r_B").round(2).to_string())

# observed: axis of the lines' state in the clock plane (offset on other genes), and each gene's correlation with ARNTL
from time_of_day import adjusted, references  # noqa: E402

folder, obs = A.PAPER / "exploratory/A529_cell_lines/output/units", []
sets = {"fibroblast lines": [folder / "Fibroblast.parquet"],
        "cancer lines": [f for f in sorted(folder.glob("*.parquet")) if f.stem not in ("Fibroblast", "Lymphoid", "Myeloid")]}
for name, files in sets.items():
    parts = []
    for f in files:
        u = pd.read_parquet(f)
        u = u.assign(stratum=f.stem + "|" + u.stratum.astype(str))
        u = u[u.groupby("stratum").donor.transform("size") >= 5].reset_index(drop=True)
        if len(u) >= 20 or name.startswith("fib"):
            parts.append(pd.DataFrame(adjusted(u[A.GENES], u[references(u)], u.depth, u.stratum)[0], columns=A.GENES))
    y = pd.concat(parts).to_numpy()
    X = np.c_[amp * np.cos(psi), amp * np.sin(psi)]

    def axis(v):
        z = v @ X @ np.linalg.inv(X.T @ X)
        w, V = np.linalg.eigh(np.cov(z.T))
        return np.mod(np.arctan2(V[1, 1], V[0, 1]) * 24 / (2 * np.pi), 12), w[0] / w[1]

    est, ratio = axis(y)
    draws = np.array([axis(y[rng.integers(len(y), size=len(y))])[0] for _ in range(1000)])
    dev = (draws - est + 6) % 12 - 6
    print(name, "n", len(y), f"axis {est:.1f} h or {est + 12:.1f} h (90 % {est + np.quantile(dev, .05):.1f} to {est + np.quantile(dev, .95):.1f}); minor/major {ratio:.2f}; r_B {A.r_b(y):.2f}")
    c = np.corrcoef(y.T)[A.GENES.index("ARNTL")]
    obs.append(pd.DataFrame(dict(set=name, gene=A.GENES, peak_h=A.PEAK, r_with_ARNTL=c, sd=y.std(0), axis_h=est, axis_lo=est + np.quantile(dev, .05),
                                 axis_hi=est + np.quantile(dev, .95), minor_over_major=ratio)))
obs = pd.concat(obs)
obs.to_csv(A.OUT / "lines_axis.csv", index=False)
print(obs.pivot(index="gene", columns="set", values=["r_with_ARNTL", "sd"]).round(2).to_string())
