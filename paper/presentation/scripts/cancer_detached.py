"""Slide figure (results, tumours): cancer cells keep a coherent clock pattern between patients but barely follow the
patient's time: detached.

One panel, one point per cancer type (A447 matrix, 14 genes): x, coherence C of the cancer cells' clock genes between
patients (the gate's statistic: is there a clock pattern to read?); y, coupling c of the cancer cells to the tumour's
stromal host (fibroblasts, endothelium, mural cells; how much of their clock state follows the patient's time).
Filled: C beyond both companion families in that cancer; open: not. Grey dotted line: median coupling of the
stromal-vascular compartments to the same host (0.57-0.62; an upper reference, since these compartments make the host).
Lung cancers (LUAD, LUSC, lung mixed) labelled in grey italic: provisional until the duplicated-patient rerun (gap 12).
Coupling scales with host spread and each cancer has its own host: compare a cancer's point with the line, not
cancers with one another.

Status: pooled cancer-cell C 0.432 (A441, R; matched q95 0.039), median coupling 0.162 (A447, descriptive). Lung
adenocarcinoma, where cancer cells track the host best (c 0.29 here; A423 0.56), is the exception (class E). Head and neck
and cervical cancer carry shared rhythm above matched genes (T32), so "z2 near 0" does not hold for every cancer.
Data: exploratory/A401_cancer_timekeeping/output/a447/score/{matrix,tests}.csv.
Output: presentation/figures/cancer_detached/cancer_detached.{svg,png} (half).

    python scripts/cancer_detached.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A401_cancer_timekeeping/output/a447/score"
OUT = PAPER / "presentation" / "figures" / "cancer_detached"
PURPLE = sns.color_palette().as_hex()[4]
INK, GREY = "#222222", "#6E6E6E"
LUNG = {"LUAD", "LUSC", "lung_mixed"}
NAME = {"lung_mixed": "lung, mixed"}
NUDGE = {"LUAD": (5, 4), "lung_mixed": (5, -10), "CESC": (5, 4), "LIHC": (5, -10), "ESCA": (-6, 4),
         "KIRC": (5, 4), "THCA": (5, 4), "HNSC": (5, 4), "STAD": (-6, -12), "LUSC": (5, 2), "PRAD": (5, 4),
         "PAAD": (5, 2), "BRCA": (5, 4), "OV": (5, -10), "COAD": (5, 4), "BLCA": (5, 4)}


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    m = pd.read_csv(SRC / "matrix.csv").query("readout == '14'")
    t = pd.read_csv(SRC / "tests.csv").query("readout == '14'").set_index("unit")
    cc = m.query("unit == 'cancer_cells'")
    stroma = m.query("unit in ['fibroblast', 'endothelial', 'mural']").groupby("unit").coupling.median()
    lay = pf.Layout.slide("A", kind="half", height=110)
    ax = lay.axes["A"]
    ref = float(stroma.median())
    ax.axhline(ref, color=GREY, lw=1.0, ls=":")
    ax.text(-0.13, ref + 0.015, "stroma (median)", fontsize=8, color=GREY, va="bottom")
    for r in cc.itertuples():
        ax.scatter([r.C], [r.coupling], s=55, color=PURPLE if r.clock_specific else "white", edgecolor=PURPLE,
                   lw=1.4, zorder=3)
        dx, dy = NUDGE.get(r.cancer, (5, 4))
        lung = r.cancer in LUNG
        ax.annotate(NAME.get(r.cancer, r.cancer), (r.C, r.coupling), xytext=(dx, dy), textcoords="offset points",
                    fontsize=8, color=GREY if lung else INK, style="italic" if lung else "normal",
                    ha="right" if dx < 0 else "left")
    ax.set_xlim(-0.15, 0.95)
    ax.set_ylim(-0.03, 0.75)
    ax.set_xlabel("clock pattern: coherence of the cancer\ncells' clock genes between patients, C")
    ax.set_ylabel("follows the patient's time:\ncoupling to the stromal host, c")
    fig = lay.finalize()
    r = t.loc["cancer_cells"]
    print(f"cancer cells pooled C {r.C:.3f} (matched q95 {r.matched_q95:.3f}); median coupling {cc.coupling.median():.3f}; "
          f"stroma medians {stroma.round(3).to_dict()} -> line {ref:.3f}; clock-specific in {int(cc.clock_specific.sum())} "
          f"/ {len(cc)} cancers")
    print(pf.collisions(fig))
    pf.save(fig, OUT / "cancer_detached")


if __name__ == "__main__":
    main()
