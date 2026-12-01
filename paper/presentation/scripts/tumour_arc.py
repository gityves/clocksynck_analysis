"""Slide figure (results, tumours, entry slide): tumours keep their patient's time on average; inside them the stroma
carries it in every cancer type, the cancer cells do not.

A427 meta-analysis (registered 2026-11-28; BLIND for every pooled, heterogeneity and cross-cancer statistic, per-cancer
inputs seen): random effects with the Hartung-Knapp-Sidik-Jonkman interval (black diamond: pooled, 95 %; grey bar:
95 % prediction interval for a new cancer type). Per cancer: estimate and 95 % interval.
A. Bulk (TCGA tumour-normal pairs, A138 design, 10 cancers): pairing of the tumour's clock state with the same patient's
   normal tissue, beyond expression-matched genes (correlation minus the matched sets' median).
B. Inside the tumour (single cells, 14 cancers): stroma, its clock state shared within the tumour (z against 200
   matched gene sets; the tumour's own stromal host, P401).
C. Inside the tumour: purified cancer cells (copy-number "high" half, A423), coupling to the same host (z against
   matched sets). B and C share the z scale and the cancer order; lung cancers (LUAD, LUSC) in grey italic,
   provisional until the duplicated-patient rerun (gap 12).

Status: A427 P1 / P2 pooled beyond 0 (C); P3 bounded absent pan-cancer (pooled 0.34, I^2 0); lung adenocarcinoma the
exception (z 2.33; class E). H427.1 / H427.2 FAIL: type differences not inherited from the tissue of origin.
Data: exploratory/A427_cancer_meta/output/{forest_long,per_readout}.csv.
Output: presentation/figures/tumour_arc/tumour_arc.{svg,png} (wide).

    python scripts/tumour_arc.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A427_cancer_meta/output"
OUT = PAPER / "presentation" / "figures" / "tumour_arc"
TAB = sns.color_palette().as_hex()
INK, GREY, BAND = "#222222", "#6E6E6E", "#D9D9D9"
LUNG = {"LUAD", "LUSC"}
PANELS = [("A", "P1_bulk_pairing", "bulk tumour", INK, "pairing with the patient's\nnormal tissue, beyond random genes"),
          ("B", "P2_stroma_P401", "stroma", TAB[5], "shared clock state,\nz against random genes"),
          ("C", "P3_cancer_cells_cHIGH", "cancer cells", TAB[4], "follows the stroma's time,\nz against random genes")]


def forest(ax, f, order, col, xlabel, title):
    c = f[f.row_type == "cancer"].set_index("label").reindex(order)
    p = f[f.row_type == "pooled_HKSJ"].iloc[0]
    pi = f[f.row_type == "prediction"].iloc[0]
    ys = np.arange(len(order))[::-1] + 2
    for y, (lab, r) in zip(ys, c.iterrows()):
        if np.isnan(r.effect):
            continue
        ax.plot([r.lo95, r.hi95], [y, y], color=col, lw=1.2, alpha=0.7)
        ax.scatter([r.effect], [y], s=28, color=col, zorder=3)
    ax.plot([pi.lo95, pi.hi95], [0.6, 0.6], color=BAND, lw=6, solid_capstyle="butt", zorder=1)
    ax.fill([p.lo95, p.effect, p.hi95, p.effect], [0.6, 0.85, 0.6, 0.35], color=INK, zorder=3)
    ax.axvline(0, color=pf.GREY, lw=0.8, zorder=0)
    ax.set_yticks(list(ys) + [0.6], list(order) + ["pooled"])
    for lab in ax.get_yticklabels():
        if lab.get_text() in LUNG:
            lab.set_color(GREY)
            lab.set_style("italic")
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.2, ys[0] + 0.8)
    ax.set_xlabel(xlabel)
    ax.set_title(title, fontsize=10, color=col)


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    f = pd.read_csv(SRC / "forest_long.csv")
    s = pd.read_csv(SRC / "per_readout.csv").set_index("readout")
    lay = pf.Layout.slide("ABC", kind="wide", height=105, col_ratios=[1, 1, 1])
    p1 = f[(f.readout == PANELS[0][1]) & (f.row_type == "cancer")].sort_values("effect", ascending=False).label
    inner = sorted(f[(f.readout == PANELS[1][1]) & (f.row_type == "cancer")].label, key=lambda c: (c in LUNG, c))
    for (k, rd, title, col, xl), order in zip(PANELS, (list(p1), inner, inner)):
        forest(lay.axes[k], f[f.readout == rd], order, col, xl, title)
        r = s.loc[rd]
        print(f"{title}: pooled {r.pooled:.3f} ({r.ci_lo:.3f} to {r.ci_hi:.3f}), I2 {r.I2:.2f}, prediction "
              f"{r.pi_lo:.3f} to {r.pi_hi:.3f}, k {int(r.k)}")
    lo = min(lay.axes[k].get_xlim()[0] for k in "BC")
    hi = max(lay.axes[k].get_xlim()[1] for k in "BC")
    for k in "BC":
        lay.axes[k].set_xlim(lo, hi)
    lay.axes["C"].set_yticklabels([])  # same cancers and order as B
    fig = lay.finalize()
    print(pf.collisions(fig))
    pf.save(fig, OUT / "tumour_arc")


if __name__ == "__main__":
    main()
