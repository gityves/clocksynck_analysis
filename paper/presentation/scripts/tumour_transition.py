"""Slide figure (results, tumours): from healthy organ to tumour, cancer cells lose most of their share of the host's
state, but random genes lose as much: a general disengagement, not a clock-specific one.

A453 (registered, class R: a deterministic function of seen couplings, never computed before; intervals and companions
blind). Coupling at a common host spread, c* (each fit's stromal-vascular family set to c0 0.65, so stroma is the
reference and sits at 0.65 by construction), 14 genes. Healthy organs: A429 / A442 cell-type atlases; tumours: A447
(16 cancers; four organ pairs have a tumour stromal family: breast BRCA, colon COAD, lung LUAD / LUSC / mixed, pancreas
PAAD).
A-C. Per family, c* in the healthy organ (left) and the tumour (right), one line per organ -> cancer pair; dotted line:
     the stromal reference (0.65). Lung pairs dashed: provisional until the duplicated-patient rerun (gap 12).
     A parenchyma -> cancer cells; B myeloid; C lymphocytes (missing where a fit has no such family).
D. Family change, tumour minus healthy (Delta, pooled over pairs; 90 % bootstrap interval), and the registered contrast
   M = Delta_par - (Delta_mye + Delta_lym) / 3, with the expression-matched companion sets' median (dark grey tick) and
   5th percentile (light grey tick): M sits at the companions' median, so H453.1 FAILS (with power 1.00).
Families coloured as cell families (paper-figures skill: parenchyma purple, myeloid orange, lymphocyte cyan).

Status: A453 H453.1 FAIL with power; H453.2 not scored (myeloid and lymphocyte stability not decidable). Descriptive
reading: cancer cells share less of the tumour's state on any gene set. LUAD the exception (parenchyma 0.38 -> 0.50;
class E). Lung numbers provisional (gap 12).
Data: exploratory/A401_cancer_timekeeping/output/a453/score/{descriptive,families,tests}.csv.
Output: presentation/figures/tumour_transition/tumour_transition.{svg,png} (wide).

    python scripts/tumour_transition.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A401_cancer_timekeeping/output/a453/score"
OUT = PAPER / "presentation" / "figures" / "tumour_transition"
TAB = sns.color_palette().as_hex()
FAM = {"par": ("parenchyma →\ncancer cells", TAB[4]), "mye": ("myeloid", TAB[1]), "lym": ("lymphocytes", TAB[9])}
PAIRS = [("breast", "BRCA"), ("colon", "COAD"), ("pancreas", "PAAD"), ("lung", "LUAD"), ("lung", "LUSC"),
         ("lung", "lung_mixed")]
NAME = {"lung_mixed": "lung, mixed"}
NUDGE = {"PAAD": 0.025, "LUSC": -0.02}  # label offsets where two cancers end close
INK, GREY = "#222222", "#6E6E6E"
C0 = 0.65


def slope(ax, d, fam, label):
    title, col = FAM[fam]
    v = d.set_index(["fit", "family"]).cstar
    for organ, cancer in PAIRS:
        if (organ, fam) not in v.index or (cancer, fam) not in v.index or np.isnan(v[(cancer, fam)]):
            continue
        h, t = v[(organ, fam)], v[(cancer, fam)]
        lung = organ == "lung"
        ax.plot([0, 1], [h, t], color=col, lw=1.6, ls="--" if lung else "-", marker="o", ms=5, alpha=0.9)
        if label:
            ax.text(1.06, t + NUDGE.get(cancer, 0), NAME.get(cancer, cancer), fontsize=8, va="center", color=INK)
    ax.axhline(C0, color=GREY, lw=0.8, ls=":")
    ax.set_xticks([0, 1], ["healthy", "tumour"])
    ax.set_xlim(-0.2, 1.55 if label else 1.2)
    ax.set_ylim(-0.03, 1.0)
    ax.set_title(title, fontsize=10, color=col)


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(SRC / "descriptive.csv")
    f = pd.read_csv(SRC / "families.csv").query("family != 'SV'").set_index("family")
    t = pd.read_csv(SRC / "tests.csv").query("hypothesis == 'H453.1'").iloc[0]
    lay = pf.Layout.slide("ABCD", kind="wide", height=95, col_ratios=[1.1, 0.8, 0.8, 1.3])
    for k, fam in zip("ABC", FAM):
        slope(lay.axes[k], d, fam, label=(k == "A"))
    lay.axes["A"].set_ylabel("coupling to the host\nat a common spread")
    lay.axes["A"].text(-0.15, C0 + 0.02, "stroma", fontsize=8, color=GREY, va="bottom")
    ax = lay.axes["D"]
    short = {"par": "cancer cells", "mye": "myeloid", "lym": "lymphocytes"}
    rows = [(f.loc[k, "Delta"], f.loc[k, "lo90"], f.loc[k, "hi90"], FAM[k][1], short[k]) for k in FAM]
    rows.append((t.value, t.lo90, t.hi90, INK, "contrast M"))
    ys = np.arange(len(rows))[::-1]
    for y, (v, lo, hi, col, _) in zip(ys, rows):
        ax.plot([lo, hi], [y, y], color=col, lw=1.8)
        ax.scatter([v], [y], s=50, color=col, zorder=3, marker="D" if col == INK else "o")
    ym = ys[-1]
    ax.plot([t.companion_q05] * 2, [ym - 0.25, ym + 0.25], color="#BBBBBB", lw=3, solid_capstyle="butt", zorder=1)
    ax.plot([t.companion_median] * 2, [ym - 0.35, ym + 0.35], color=GREY, lw=3, solid_capstyle="butt", zorder=1)
    ax.text(t.companion_median, ym - 0.45, "random genes", fontsize=8, color=GREY, ha="center", va="top")
    ax.axvline(0, color=pf.GREY, lw=0.8)
    ax.set_yticks(ys, [r[4] for r in rows])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-0.7, 0.25)
    ax.set_ylim(ym - 1.0, ys[0] + 0.6)
    ax.set_xlabel("change, tumour minus healthy")
    fig = lay.finalize()
    print(f"Delta par {f.loc['par', 'Delta']:.3f}, mye {f.loc['mye', 'Delta']:.3f}, lym {f.loc['lym', 'Delta']:.3f}; "
          f"M {t.value:.3f} ({t.lo90:.3f} to {t.hi90:.3f}); companions median {t.companion_median:.3f}, q05 "
          f"{t.companion_q05:.3f}")
    print(pf.collisions(fig))
    pf.save(fig, OUT / "tumour_transition")


if __name__ == "__main__":
    main()
