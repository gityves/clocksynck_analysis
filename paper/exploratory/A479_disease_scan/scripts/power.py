"""A479 power note: compile the compass power notes (output_power/<design>/) into output/power.csv. Blind: these
runs hold design quantities only (power_only=True; no estimate was computed).

Each detection limit (`mde_<axis>`, 80 % power) is printed by compass at its own level `alpha_<axis>` (exploratory:
BH-level over compartments x axes). It is rescaled to the scan's Holm level alpha' = 0.05 / K (K primaries, the
worst Holm step) by (z_{1-alpha'/2} + z_0.8) / (z_{1-alpha/2} + z_0.8), the normal approximation behind compass's
analytic limits. Yardsticks (the project's positive controls): coupling |d*| <= 0.32 (C1), volume log variance
ratio <= 0.63 (E1), offset <= 1.0 h (psoriatic core-loop delay).

    python power.py [--k 8]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
PW = HERE.parent / "output_power"
OUT = HERE.parent / "output"
YARD = {"coupling": 0.32, "volume": 0.63, "offset": 1.0}
AXES = ("coupling", "volume", "noise", "offset")


def rescale(mde, alpha, alpha_new):
    z = norm.isf(np.asarray(alpha, float) / 2) + norm.isf(0.2)
    return mde * (norm.isf(alpha_new / 2) + norm.isf(0.2)) / z


def gates(s):
    g = s.get("arm_gates") or {}
    return "; ".join(f"{k}: {'pass' if v.get('passes') else 'FAIL'} (p {v.get('p_pairing'):.3g}, share "
                     f"{v.get('clock_share', np.nan):.2f}, n {v.get('n_donors')})" for k, v in g.items())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=8, help="number of scan primaries (Holm worst step)")
    a = ap.parse_args()
    alpha_new = 0.05 / a.k
    rows = []
    for d in sorted(p for p in PW.iterdir() if p.is_dir()):
        s = json.loads((d / "settings.json").read_text()) if (d / "settings.json").exists() else {}
        base = dict(design=d.name, arm_gates=gates(s), balance=json.dumps(s.get("balance", {})),
                    anchors=", ".join(x.split(":")[-1] for x in s.get("anchors", [])) if s.get("anchors") else "")
        f = d / "comparison.csv"
        if f.exists():
            c = pd.read_csv(f, index_col=0)
            for k, r in c.iterrows():
                dn = [c for c in c.columns if c.startswith("donors_")]
                row = dict(base, route="groups", compartment=k,
                           n="/".join(str(r[x]) for x in dn))
                for ax in AXES:
                    m = pd.to_numeric(r.get(f"mde_{ax}", np.nan), errors="coerce")
                    al = pd.to_numeric(r.get(f"alpha_{ax}", np.nan), errors="coerce")
                    row[f"mde_{ax}"] = m
                    row[f"mde_{ax}_scan"] = rescale(m, al, alpha_new) if np.isfinite(m) else np.nan
                    if ax in YARD:
                        row[f"meets_{ax}"] = bool(row[f"mde_{ax}_scan"] <= YARD[ax])
                rows.append(row)
        f = d / "body.csv"
        if f.exists():
            b = pd.read_csv(f, index_col=0)
            for k, r in b.iterrows():
                rows.append(dict(base, route="body", compartment=k, mde_body=r.get("mde")))
        f = d / "exposure.csv"
        if f.exists():
            e = pd.read_csv(f, index_col=0)
            for k, r in e.iterrows():
                rows.append(dict(base, route="exposure", compartment=k,
                                 **{f"mde_{ax}": r.get(f"mde_{ax}") for ax in AXES}))
        f = d / "pairs.csv"
        if f.exists():
            p = pd.read_csv(f)
            for _, r in p.iterrows():
                rows.append(dict(base, route="pairs", compartment=f"{r.get('case')} vs {r.get('reference')}",
                                 n=r.get("n_pairs"), gate_p=r.get("gate_p"), mde_offset=r.get("offset_mde_h"),
                                 meets_offset=bool(r.get("offset_mde_h", np.inf) <= YARD["offset"])))
    out = pd.DataFrame(rows)
    out.insert(1, "holm_k", a.k)
    out.to_csv(OUT / "power.csv", index=False)
    cols = ["design", "route", "compartment", "n", "mde_coupling_scan", "mde_volume_scan", "mde_offset_scan",
            "meets_coupling", "meets_volume", "meets_offset"]
    with pd.option_context("display.width", 250, "display.max_rows", 500):
        print(out[[c for c in cols if c in out]].round(3).to_string())


if __name__ == "__main__":
    main()
