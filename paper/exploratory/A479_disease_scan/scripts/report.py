"""A479 report: output/report.csv from the scored compass runs (output/<design>/), with the registered rules.

One row per design x target x axis (group designs: every compartment read; body rows; exposure trends; paired rows).
Primaries P1-P6 (`scan.PRIMARIES`): Holm over the six raw p values; called when Holm p < 0.05 and the call beats its
gene-set companion, else "not clock-specific" (significant) or the compass word; equivalence when the 95 % interval
lies inside +-yardstick ("excludes a knockout-sized change"). P6 = inverse-variance pool of the core-loop paired offset
over the gut series whose gate passed (A478 row 4.6 form), with the 14-gene pool beside it and its specificity check
(pooled |z| > weighted mean of the series' 14-gene gene-set z95). Labels: C (blind primary), R (primary on partly
seen data), E (other rows of a primary design, and the registered secondary designs), D (descriptive designs).

    python report.py
"""

from __future__ import annotations

import json
import os
import warnings
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ["A479_OUT"]) if "A479_OUT" in os.environ else HERE.parent / "output"  # A511: A479_OUT=output_a511
sys.path.insert(0, str(HERE))
from scan import PRIMARIES  # noqa: E402

YARD = {"coupling": 0.32, "volume": 0.63, "offset": 1.0, "offset_core": 1.0}
EST = {"coupling": ("d_star", "p_star"), "volume": ("log_z2_ratio", "p_log_z2"), "noise": ("log_psi_ratio", "p_log_psi"),
       "offset": ("offset_diff_h", "p_offset")}
LABEL_PRIMARY = {("crohn_inflamed", "ileum:stem", "coupling"): "C", ("taurus_groups", "gut:endothelial", "coupling"): "R",
                 ("taurus_groups", "gut:mural", "coupling"): "R", ("taurus_groups", "gut:mural", "offset"): "C",
                 ("taurus_groups", "gut:fibroblast", "offset"): "C",
                 ("gut_pooled", "lesional vs nonlesional", "offset_core"): "C"}
PRIMARY_DESIGNS = {"crohn_inflamed", "taurus_groups"}
SECONDARY_DESIGNS = {"crohn_uninflamed", "taurus_exposure"}
GUT = ("GSE107499", "GSE179285", "GSE193677", "GSE208303", "GSE66407", "GSE95095")


def label(design, comp, axis):
    if (design, comp, axis) in LABEL_PRIMARY:
        return LABEL_PRIMARY[(design, comp, axis)]
    base = design.replace("_cal02", "")
    if base in PRIMARY_DESIGNS or base in SECONDARY_DESIGNS or base.startswith("gut_GSE") and base.count("_") == 1:
        return "E"
    return "D"


def settings(d):
    f = OUT / d / "settings.json"
    return json.loads(f.read_text()) if f.exists() else {}


def group_rows(d):
    f = OUT / d / "comparison.csv"
    if not f.exists():
        return []
    c = pd.read_csv(f, index_col=0)
    s = settings(d)
    rows = []
    for k, r in c.iterrows():
        status = str(r.get("status", "ok"))
        for ax, (e, p) in EST.items():
            if e not in c:
                continue
            rows.append(dict(
                design=d, route="groups", target=k, axis=ax, status=status, tier=r.get("tier"),
                n="/".join(str(r[x]) for x in c.columns if x.startswith("donors_")), estimate=r.get(e), lo=r.get(f"{e}_lo"), hi=r.get(f"{e}_hi"),
                p=r.get(p), p_adj_compass=r.get(f"p_{ax}_adj"), mde=r.get(f"mde_{ax}"),
                z=r.get(f"z_{ax}"), gene_sets_z95=r.get(f"{ax}_gene_sets_z95"),
                beats_gene_sets=r.get(f"beats_gene_sets_{ax}"), equivalent=r.get(f"equivalent_{ax}"),
                call=r.get(f"call_{ax}"), manifestation=r.get("manifestation"),
                estimate_pooled=r.get({"coupling": "d_star_pooled", "offset": "offset_diff_h_pooled"}.get(ax, ""), np.nan),
                core=r.get(f"{e}_core") if f"{e}_core" in c else np.nan,
                p_core=r.get(f"{p}_core") if f"{p}_core" in c else np.nan,
                unbalanced=", ".join(s.get("unbalanced", []) or []), label=label(d, k, ax)))
    f = OUT / d / "body.csv"
    if f.exists():
        b = pd.read_csv(f, index_col=0)
        for k, r in b.iterrows():
            rows.append(dict(design=d, route="body", target=k, axis="body", estimate=r.get("estimate"), lo=r.get("lo"),
                             hi=r.get("hi"), p=r.get("p"), p_adj_compass=r.get("p_holm"), mde=r.get("mde"),
                             z=r.get("z"), gene_sets_z95=np.nanmax([r.get("matched_z95", np.nan),
                                                                    r.get("responsive_z95", np.nan)]),
                             call=r.get("verdict"), label=label(d, k, "body")))
    return rows


def exposure_rows(d):
    f = OUT / d / "exposure.csv"
    if not f.exists():
        return []
    e = pd.read_csv(f, index_col=0)
    col = {"coupling": "coupling_slope", "volume": "locked_amp", "noise": "gamma", "offset": "drift_h"}  # per unit
    rows = []
    for k, r in e.iterrows():
        for ax, c in col.items():
            if c not in e:
                continue
            est, sd = r.get(c), r.get(f"{c}_sd")
            z95 = np.nanmax([r.get(f"{ax}_off_z95", np.nan), r.get(f"{ax}_responsive_z95", np.nan)])
            mz = r.get(f"{ax}_moment_z", np.nan)
            rows.append(dict(design=d, route="exposure", target=k, axis=ax, n=r.get("n"), estimate=est,
                             sd=sd, p=r.get(f"{c}_p"),  # the slope sd is not a calibrated interval (TAURUS:
                             # +-1.96 sd excludes 0 at permutation p 0.6): no interval, the permutation p is the test
                             p_adj_compass=r.get(f"p_{ax}_adj"), mde=r.get(f"mde_{ax}"), z=mz, gene_sets_z95=z95,
                             beats_gene_sets=bool(abs(mz) > z95) if np.isfinite(mz) and np.isfinite(z95) else np.nan,
                             call=r.get(f"call_{ax}"), tier=r.get("tier"), label=label(d, k, ax)))
    return rows


def pair_rows(d):
    f = OUT / d / "pairs.csv"
    if not f.exists():
        return []
    rows = []
    for _, r in pd.read_csv(f).iterrows():
        tgt = f"{r.get('case')} vs {r.get('reference')}"
        base = dict(design=d, route="pairs", target=tgt, n=r.get("n_pairs"), status=r.get("route"),
                    label=label(d, tgt, "offset"))
        rows.append(dict(base, axis="offset", estimate=r.get("offset_h"), lo=r.get("offset_lo"), hi=r.get("offset_hi"),
                         p=r.get("p_offset"), mde=r.get("offset_mde_h"), z=r.get("offset_z"),
                         gene_sets_z95=np.nanmax([r.get("offset_matched_z95", np.nan),
                                                  r.get("offset_responsive_z95", np.nan)]),
                         beats_gene_sets=r.get("offset_beats_gene_sets"), call=r.get("offset_verdict")))
        rows.append(dict(base, axis="offset_core", estimate=r.get("offset_core_h"), lo=r.get("offset_core_lo"),
                         hi=r.get("offset_core_hi"), p=r.get("p_offset_core")))
        rows.append(dict(base, axis="log_var_ratio", estimate=r.get("log_var_ratio"),
                         lo=r.get("log_var_ratio") - 1.96 * r.get("se", np.nan),
                         hi=r.get("log_var_ratio") + 1.96 * r.get("se", np.nan),
                         p=r.get("p_log_var_ratio_greater"), beats_gene_sets=r.get("log_var_ratio_beats_gene_sets")))
    return rows


def gut_pool():
    """P6: inverse-variance pool over the series with a paired row (gate passed); 14-gene pool and specificity."""
    rows, per = [], []
    for g in GUT:
        f = OUT / f"gut_{g}" / "pairs.csv"
        if not f.exists():
            continue
        r = pd.read_csv(f).iloc[0]
        if not np.isfinite(r.get("offset_core_h", np.nan)):
            continue
        per.append(dict(series=g, n=r.n_pairs, core=r.offset_core_h, core_se=(r.offset_core_hi - r.offset_core_lo) / 3.92,
                        off=r.offset_h, off_se=(r.offset_hi - r.offset_lo) / 3.92,
                        z95=np.nanmax([r.get("offset_matched_z95", np.nan), r.get("offset_responsive_z95", np.nan)])))
    if not per:
        return [], None
    t = pd.DataFrame(per)
    for col, se in (("core", "core_se"), ("off", "off_se")):
        w = 1 / t[se] ** 2
        est, s = float((w * t[col]).sum() / w.sum()), float(1 / np.sqrt(w.sum()))
        q = float((w * (t[col] - est) ** 2).sum())
        z = est / s
        z95 = float((w * t.z95).sum() / w.sum()) if col == "off" else np.nan
        rows.append(dict(design="gut_pooled", route="pairs (pooled)", target="lesional vs nonlesional",
                         axis="offset_core" if col == "core" else "offset", n=int(t.n.sum()), estimate=est,
                         lo=est - 1.96 * s, hi=est + 1.96 * s, p=float(2 * norm.sf(abs(z))), z=z,
                         gene_sets_z95=z95, beats_gene_sets=(abs(z) > z95) if col == "off" else np.nan,
                         status=f"{len(t)} series ({', '.join(t.series)}); Cochran Q {q:.2f} on {len(t) - 1} df",
                         label="C" if col == "core" else "E"))
    t.to_csv(OUT / "gut_pool_series.csv", index=False)
    return rows, t


def primaries(rep):
    rep["primary"] = ""
    idx = []
    for i, (d, k, ax) in enumerate(PRIMARIES, 1):
        m = (rep.design == d) & (rep.target == k) & (rep.axis == ax)
        if m.sum() == 1:
            rep.loc[m, "primary"] = f"P{i}"
            idx.append(rep.index[m][0])
    p = rep.loc[idx, "p"].astype(float)
    order = np.argsort(p.to_numpy())
    holm, run = np.empty(len(p)), 0.0
    for r, j in enumerate(order):
        run = max(run, min(1.0, (len(p) - r) * p.iloc[j]))
        holm[j] = run
    rep.loc[idx, "p_holm_scan"] = holm
    off_core_beats = rep.loc[(rep.design == "gut_pooled") & (rep.axis == "offset"), "beats_gene_sets"]
    for i in idx:
        r = rep.loc[i]
        ax = r.axis
        spec = bool(off_core_beats.iloc[0]) if ax == "offset_core" and len(off_core_beats) else bool(r.beats_gene_sets)
        inside = np.isfinite(r.lo) and np.isfinite(r.hi) and -YARD[ax] < r.lo and r.hi < YARD[ax]
        if r.p_holm_scan < 0.05:
            v = "called" if spec else "not clock-specific"
        elif inside:
            v = "excludes a knockout-sized change"
        else:
            v = "undecided"
        rep.loc[i, "verdict_scan"] = v
    return rep


def main():
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    rows = []
    for d in sorted(p.name for p in OUT.iterdir() if p.is_dir()):
        rows += group_rows(d) + exposure_rows(d) + pair_rows(d)
    pooled, _ = gut_pool()
    rep = pd.DataFrame(rows + pooled)
    rep = primaries(rep)
    rep.to_csv(OUT / "report.csv", index=False)
    cols = ["primary", "design", "target", "axis", "n", "estimate", "lo", "hi", "p", "p_holm_scan", "mde",
            "beats_gene_sets", "verdict_scan", "label"]
    with pd.option_context("display.width", 250):
        print(rep[rep.primary != ""][cols].round(4).to_string())


if __name__ == "__main__":
    main()
