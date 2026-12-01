"""Slide figure (results, tumours): inside tumours the same organisation holds in every cancer type: stromal-vascular
cells carry a coherent clock pattern, myeloid cells partly, cancer cells in about half the cancers, lymphocytes none.

A447 (16 cancer types, single-cell tumour atlases; registered: endothelium H447.1 PASS and T/NK FAIL with power 0.98
are confirmatory, the other compartments descriptive; fibroblasts and cancer cells are the A441 units). Coherence C
between patients of the 14 clock genes within each compartment (the gate's statistic: is there a clock pattern to read?
not coupling, not alignment to the host).
A. Pooled C per compartment, filled when beyond both companion families (expression-matched and stress-responsive 95th
   percentiles, ticks: light and dark grey), open when not. Patients in the label.
B. Per cancer type: C as colour (Blues, light = 0 or below, dark = 1), ring when clock-specific in that cancer;
   blank: compartment not present / not fitted. Lung columns (LUAD, LUSC, lung, mixed) provisional until the
   duplicated-patient rerun (gap 12).
Cell-family colours in A (paper-figures skill): stromal-vascular brown, myeloid orange, cancer cells purple (parenchyma),
lymphocytes cyan. Lymphocytes appear here as what they are in health too: no clock pattern to read (unpatterned); no
coupling of theirs is drawn anywhere.

Status: A447 registered (C for endothelium and T/NK; D for the rest). Core loop: endothelium 0.771, mural 0.812.
"Keeps the patient's time" is not this figure (coupling to the tumour-stroma host, A447; to normal stroma, A387).
Data: exploratory/A401_cancer_timekeeping/output/a447/score/{tests,matrix}.csv.
Output: presentation/figures/tumour_compartments/tumour_compartments.{svg,png} (wide).

    python scripts/tumour_compartments.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib
from matplotlib import cm, colors

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A401_cancer_timekeeping/output/a447/score"
OUT = PAPER / "presentation" / "figures" / "tumour_compartments"
TAB = sns.color_palette().as_hex()
UNITS = [("fibroblast", "fibroblasts", TAB[5]), ("endothelial", "endothelium", TAB[5]), ("mural", "mural cells", TAB[5]),
         ("myeloid", "myeloid", TAB[1]), ("cancer_cells", "cancer cells", TAB[4]), ("T_NK", "T / NK cells", TAB[9]),
         ("B_plasma", "B / plasma cells", TAB[9])]
LUNG = {"LUAD", "LUSC", "lung_mixed"}
NAME = {"lung_mixed": "lung,\nmixed"}
INK, LIGHT, DARK = "#222222", "#BBBBBB", "#6E6E6E"


def pooled(ax, t):
    ys = np.arange(len(UNITS))[::-1]
    for y, (u, lab, col) in zip(ys, UNITS):
        r = t.loc[u]
        ax.barh(y, r.C, height=0.6, color=col if r.clock_specific else "white", edgecolor=col, lw=1.5)
        for q, c in ((r.matched_q95, LIGHT), (r.responsive_q95, DARK)):
            ax.plot([q, q], [y - 0.38, y + 0.38], color=c, lw=2.5, solid_capstyle="butt")
    ax.set_yticks(ys, [f"{lab} ({int(t.loc[u].patients)})" for u, lab, _ in UNITS])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 1)
    ax.set_xlabel("clock-gene coherence\nbetween patients, C")
    return ys


def matrix(ax, m, ys):
    cancers = sorted(m.cancer.unique(), key=lambda c: (c in LUNG, c))
    cmap, norm = matplotlib.colormaps["Blues"], colors.Normalize(-0.1, 1.0)
    v = m.set_index(["unit", "cancer"])
    for y, (u, _, _) in zip(ys, UNITS):
        for x, c in enumerate(cancers):
            if (u, c) not in v.index or np.isnan(v.loc[(u, c), "C"]):
                continue
            r = v.loc[(u, c)]
            ax.scatter([x], [y], s=95, color=cmap(norm(max(r.C, -0.1))), edgecolor="none", zorder=2)
            if r.clock_specific:
                ax.scatter([x], [y], s=150, facecolor="none", edgecolor=INK, lw=1.2, zorder=3)
    ax.set_xticks(range(len(cancers)), [NAME.get(c, c) for c in cancers], rotation=90, fontsize=8)
    for lab, c in zip(ax.get_xticklabels(), cancers):
        if c in LUNG:
            lab.set_color(DARK)
            lab.set_style("italic")
    ax.set_yticks(ys, [""] * len(ys))
    ax.tick_params(axis="both", length=0)
    ax.set_xlim(-0.6, len(cancers) - 0.4)
    for s in ax.spines.values():
        s.set_visible(False)
    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    return sm


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(SRC / "tests.csv").query("readout == '14'").set_index("unit")
    m = pd.read_csv(SRC / "matrix.csv").query("readout == '14'")
    lay = pf.Layout.slide("ABK", kind="wide", height=95, col_ratios=[0.8, 1.4, 0.05])
    ys = pooled(lay.axes["A"], t)
    sm = matrix(lay.axes["B"], m, ys)
    for a in "AB":
        lay.axes[a].set_ylim(ys[-1] - 0.6, ys[0] + 0.6)
    cb = lay.axes["K"].figure.colorbar(sm, cax=lay.axes["K"])
    cb.set_label("C", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    fig = lay.finalize()
    for u, lab, _ in UNITS:
        r = t.loc[u]
        mu = m.query("unit == @u").dropna(subset=["C"])
        print(f"{lab}: C {r.C:.3f} (matched q95 {r.matched_q95:.3f}, responsive q95 {r.responsive_q95:.3f}), "
              f"clock-specific {bool(r.clock_specific)}; per cancer {int(mu.clock_specific.sum())} / {len(mu)}")
    print(pf.collisions(fig))
    pf.save(fig, OUT / "tumour_compartments")


if __name__ == "__main__":
    main()
