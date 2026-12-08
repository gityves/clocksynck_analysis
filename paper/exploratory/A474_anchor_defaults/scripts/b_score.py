"""A474 Part B scoring (H474.1) from b1_anchors.csv, b2_healthy.csv, b3_contrasts.csv and b4_e2a.csv.

- B2: Spearman of coupling c, new vs learned host, over the changed healthy targets' compartments that are anchors in
  neither host (pooled; per target reported); A17 family order of median c (stromal-vascular above lymphocyte) in
  both hosts, over all compartments of these targets; circular offset agreement reported.
- B3: per (contrast, compartment): same sign of d* or |delta d*| <= pooled SE (hypot of se_d); share >= 0.90.
- B4: A470 E2a criterion (<= 2 of 9 pair lymphocytes clock-shaped above gene sets; bounds printed); C3 anchors identical.

    python b_score.py
Output: output/b_score.csv, printed verdicts.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

OUT = Path(__file__).resolve().parent.parent / "output"
SV = ("fibroblast_stromal", "endothelial", "mural")


def main():
    from clocksync.anchors import family_of
    rows = []
    b1 = pd.read_csv(OUT / "b1_anchors.csv")
    for kind, g in b1.groupby("kind"):
        rows.append(dict(part="B1", readout=f"{kind}: targets / identical before checks / identical after checks / "
                         "no anchor under the new default", value=f"{len(g)} / {int(g.same_before_checks.sum())} / "
                         f"{int(g.same_after_checks.fillna(False).astype(bool).sum())} / "
                         f"{int(g.rule.str.startswith('no anchor').sum())}"))
    h = pd.read_csv(OUT / "b2_healthy.csv").dropna(subset=["coupling"])
    w = h.pivot_table(index=["target", "compartment"], columns="host", values=["coupling", "offset_h"], aggfunc="first")
    anc = h.pivot_table(index=["target", "compartment"], columns="host", values="anchor", aggfunc="first")
    neither = ~(anc["new"].astype(bool) | anc["learned"].astype(bool))
    x = w.loc[neither.index[neither]].dropna()
    rho = spearmanr(x[("coupling", "new")], x[("coupling", "learned")]).statistic
    rows.append(dict(part="B2", readout="Spearman c new vs learned, non-host compartments", value=rho, n=len(x)))
    for t, g in x.groupby(level=0):
        if len(g) >= 3:
            rows.append(dict(part="B2", readout=f"  {t}: Spearman c", value=spearmanr(g[("coupling", "new")],
                                                                                    g[("coupling", "learned")]).statistic,
                             n=len(g)))
    d = np.angle(np.exp(1j * 2 * np.pi * (x[("offset_h", "new")] - x[("offset_h", "learned")]) / 24)) * 24 / (2 * np.pi)
    rows.append(dict(part="B2", readout="median |offset new - learned| (h), non-host compartments",
                     value=float(np.median(np.abs(d))), n=len(d)))
    fam = h.assign(family=h.compartment.map(family_of))
    order = {}
    for host, g in fam.groupby("host"):
        sv, ly = g[g.family.isin(SV)].coupling.median(), g[g.family == "lymphocyte"].coupling.median()
        order[host] = sv > ly
        rows.append(dict(part="B2", readout=f"median c stromal-vascular / lymphocyte, {host} host",
                         value=f"{sv:.3f} / {ly:.3f}"))
    b2_ok = rho >= 0.90 and all(order.values())
    c = pd.read_csv(OUT / "b3_contrasts.csv").dropna(subset=["d_star"])
    p = c.pivot_table(index=["target", "compartment"], columns="host", values=["d_star", "se_d"], aggfunc="first").dropna()
    se = np.hypot(p[("se_d", "new")], p[("se_d", "learned")])
    same = np.sign(p[("d_star", "new")]) == np.sign(p[("d_star", "learned")])
    within = (p[("d_star", "new")] - p[("d_star", "learned")]).abs() <= se
    ok = same | within
    rows.append(dict(part="B3", readout="share with same sign of d* or |delta d*| <= pooled SE", value=ok.mean(),
                     n=len(ok)))
    rows.append(dict(part="B3", readout="share with sign change and |delta d*| > pooled SE (listed below)",
                     value=1 - ok.mean(), n=int((~ok).sum())))
    for (t, k) in p.index[~ok]:
        r = p.loc[(t, k)]
        rows.append(dict(part="B3", readout=f"  {t} {k}: d* learned -> new",
                         value=f"{r[('d_star', 'learned')]:+.3f} -> {r[('d_star', 'new')]:+.3f} (SE {se[(t, k)]:.3f})"))
    b3_ok = ok.mean() >= 0.90
    e = pd.read_csv(OUT / "b4_e2a.csv")
    bounds = all(isinstance(b, str) and b for b, pt in zip(e.bound_text, e.pattern) if pt != "clock-shaped")
    e_ok = len(e) == 9 and e.above_gene_sets.sum() <= 2 and bounds
    c3 = pd.read_csv(OUT / "b1_c3.csv")
    rows.append(dict(part="B4", readout="E2a lymphocytes clock-shaped above gene sets (of 9)",
                     value=int(e.above_gene_sets.sum()), n=len(e)))
    rows.append(dict(part="B4", readout="C3 organ anchors identical to A473", value=bool(c3.same.iloc[0])))
    verdict = b2_ok and b3_ok and e_ok and bool(c3.same.iloc[0])
    rows.append(dict(part="H474.1", readout="B2 / B3 / B4", value=f"{b2_ok} / {b3_ok} / {e_ok and c3.same.iloc[0]}"))
    rows.append(dict(part="H474.1", readout="verdict", value="PASS" if verdict else "FAIL"))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "b_score.csv", index=False)
    pd.set_option("display.width", 200, "display.max_colwidth", 120)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()
