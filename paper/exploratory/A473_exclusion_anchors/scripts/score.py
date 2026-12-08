"""A473 scoring of B1-B3 from the output tables (b1_sim, b1_null, b2_contrasts, b3_summary; WP0 item 8 for the
learned -> all-LOO reference). Calls: p* < 0.05 and |d*| >= 0.2.

H473.1: null false-call rate <= 0.05; detection (exclusion - learned) contrast-cluster bootstrap lower bound > -0.10;
false calls among undamped compartments <= learned + 0.02.
H473.2: WP0 primary targets keep the sign of d* and |delta d*| <= pooled se_d; share of sign changes of d learned ->
exclusion <= the WP0 share learned -> all-LOO on the same contrasts (WP0 measured d).
H473.3: median |error| <= free + 0.15 h, slope 0.8-1.25, in each arm.

    python score.py
Output: output/score.csv (one row per readout) and printed verdicts.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "output"
WP0 = Path(__file__).resolve().parents[2] / "WP0_integrity/output/anchor_robustness/anchor_robustness.csv"


def call(t):
    return (t.p_star < 0.05) & (t.d_star.abs() >= 0.2)


def main():
    import argparse
    import sys
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None, help="folder of the tables (default output/)")
    a = ap.parse_args(sys.argv[1:])
    OUT = Path(a.out) if a.out else OUT
    rows = []
    null = pd.read_csv(OUT / "b1_null.csv").dropna(subset=["d_star"])
    for h, g in null.groupby("host"):
        rows.append(dict(readout="B1 (iii) null false-call rate", host=h, value=call(g).mean(), n=len(g)))
    sim = pd.read_csv(OUT / "b1_sim.csv").dropna(subset=["d_star"])
    tgt = sim[sim.target == sim.damped].assign(det=lambda x: (x.p_star < 0.05) & (x.d_star <= -0.2))
    det = tgt.groupby(["host", "contrast"]).det.mean().unstack(0)
    for h in det.columns:
        rows.append(dict(readout="B1 (i) detection of the damped compartment", host=h, value=tgt[tgt.host == h].det.mean(),
                         n=int((tgt.host == h).sum())))
    both = det[["learned", "exclusion"]].dropna()
    rng = np.random.default_rng(0)
    boot = [(both.exclusion - both.learned).iloc[rng.integers(0, len(both), len(both))].mean() for _ in range(2000)]
    diff = float((both.exclusion - both.learned).mean())
    rows.append(dict(readout="B1 (i) detection exclusion - learned (contrast clusters)", host="exclusion", value=diff,
                     lo=float(np.quantile(boot, 0.05)), n=len(both)))
    oth = sim[sim.target != sim.damped]
    for h, g in oth.groupby("host"):
        rows.append(dict(readout="B1 (ii) false calls, undamped compartments", host=h, value=call(g).mean(), n=len(g)))
    b2 = pd.read_csv(OUT / "b2_contrasts.csv").dropna(subset=["d_star"])
    w = b2.pivot_table(index=["contrast", "target"], columns="host", values=["d", "se_d", "d_star"])
    pair = w.dropna(subset=[("d", "learned"), ("d", "exclusion")])
    sc_d = float((np.sign(pair[("d", "learned")]) != np.sign(pair[("d", "exclusion")])).mean())
    sc_ds = float((np.sign(pair[("d_star", "learned")]) != np.sign(pair[("d_star", "exclusion")])).mean())
    wp = pd.read_csv(WP0)
    wp = wp[wp.contrast.isin(b2.contrast.unique())]
    ref = float(wp.sign_change_recomputed.astype(bool).mean())
    rows += [dict(readout="B2 sign changes of d, learned -> exclusion", host="exclusion", value=sc_d, n=len(pair)),
             dict(readout="B2 sign changes of d*, learned -> exclusion", host="exclusion", value=sc_ds, n=len(pair)),
             dict(readout="B2 WP0 sign changes of d, learned -> all-LOO (same contrasts)", host="all-LOO", value=ref,
                  n=len(wp))]
    prim = wp[wp.target_is_primary.astype(bool)][["contrast", "target"]].drop_duplicates()
    prim_rows = []
    for c, t in prim.itertuples(index=False):
        if (c, t) not in pair.index:
            prim_rows.append(dict(contrast=c, target=t, ok=np.nan))
            continue
        r = pair.loc[(c, t)]
        dl, de = r[("d_star", "learned")], r[("d_star", "exclusion")]
        se = float(np.hypot(r[("se_d", "learned")], r[("se_d", "exclusion")]))
        prim_rows.append(dict(contrast=c, target=t, d_star_learned=dl, d_star_exclusion=de, pooled_se=se,
                              same_sign=bool(np.sign(dl) == np.sign(de)), within_se=bool(abs(de - dl) <= se),
                              ok=bool(np.sign(dl) == np.sign(de) and abs(de - dl) <= se)))
    P = pd.DataFrame(prim_rows)
    P.to_csv(OUT / "b2_primaries.csv", index=False)
    b3 = pd.read_csv(OUT / "b3_summary.csv")
    s = pd.DataFrame(rows)
    v = {}
    g = s.set_index(["readout", "host"]).value
    v["H473.1"] = (g[("B1 (iii) null false-call rate", "exclusion")] <= 0.05 and
                   s.loc[s.readout.str.contains("exclusion - learned"), "lo"].iloc[0] > -0.10 and
                   g[("B1 (ii) false calls, undamped compartments", "exclusion")] <=
                   g[("B1 (ii) false calls, undamped compartments", "learned")] + 0.02)
    v["H473.2"] = bool(P.ok.dropna().all() and sc_d <= ref)
    f = b3.set_index(["arm", "host"])
    v["H473.3"] = all(f.loc[(a, "exclusion"), "median_abs_error_h"] <= f.loc[(a, "free"), "median_abs_error_h"] + 0.15
                      and 0.8 <= f.loc[(a, "exclusion"), "slope"] <= 1.25 for a in b3.arm.unique())
    for k, x in v.items():
        s = pd.concat([s, pd.DataFrame([dict(readout=k, host="verdict", value=float(x))])], ignore_index=True)
    s.to_csv(OUT / "score.csv", index=False)
    pd.set_option("display.width", 200)
    print(s.round(4).to_string(index=False))
    print(P.round(3).to_string(index=False))
    print({k: "PASS" if x else "FAIL" for k, x in v.items()})


if __name__ == "__main__":
    main()
