"""Slide figure (results, where clocks break locally): chronic lesions keep the time of the person's own tissue; their
clock variance falls, at the line.

A254 (registered before any lesion-vs-own-tissue value; C), paired lesion and adjacent / unaffected tissue of the same
person, 14 clock genes.
A. Lesion offset against the person's own tissue [h], drawn as peak time (+ = lesion later; clocksync offsets negated),
   90 % interval, one row per disease (persons in the label); pooled over the five datasets (black diamond, 184 persons)
   with its minimal detectable effect (grey band, +-MDE 0.69 h). Dashed: the psoriatic delay on the same 14 genes (A347
   pooled, 1.51 h), for scale. Open marker: uterine fibroid, not scored on its own (MDE 2.56 h), pooled only.
   Hidradenitis is a skin lesion (leans late, p 0.085, Holm 0.34; descriptive).
B. Clock-plane variance of the lesion against the person's own tissue [log ratio], estimate +- 1.645 SE per disease and
   pooled; ticks on the pooled row: 5th percentile of the expression-matched (light grey) and stress-responsive (dark
   grey) companion sets. Pooled -0.417 (ratio 0.66), beyond matched q05 -0.404 only narrowly, not beyond responsive:
   "at the line" (H254.3).

Status: A254 registered, C. Core loop pooled +0.31 h (-0.14 to 0.75), holds (A336).
Data: exploratory/A254_paired_lesions/output/{score_datasets,score_pooled}.csv;
exploratory/A347_inflamed_skin/output/score/families.csv (psoriasis, 14 genes).
Output: presentation/figures/lesions_steady/lesions_steady.{svg,png} (wide).

    python scripts/lesions_steady.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
EXP = PAPER / "exploratory"
OUT = PAPER / "presentation" / "figures" / "lesions_steady"
INK, PSO, LIGHT, DARK, BAND = "#222222", "#1F77B4", "#BBBBBB", "#6E6E6E", "#E6E6E6"
Z90 = 1.645


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(EXP / "A254_paired_lesions/output/score_datasets.csv")
    p = pd.read_csv(EXP / "A254_paired_lesions/output/score_pooled.csv").iloc[0]
    pso = pd.read_csv(EXP / "A347_inflamed_skin/output/score/families.csv").query(
        "disease == 'psoriasis' and readout == '14' and family == 'matched'").clock_offset_h.iloc[0]
    d = d.sort_values("pairs", ascending=False)
    labels = [f"{r.disease}{' (skin)' if r.disease == 'hidradenitis' else ''}\n{r.pairs} persons" for r in d.itertuples()]
    labels.append(f"pooled\n{int(p.pairs)} persons")
    ys = np.arange(len(labels))[::-1]

    lay = pf.Layout.slide("AB", kind="wide", height=105, col_ratios=[1.25, 1])
    a, b = lay.axes["A"], lay.axes["B"]
    # A: offsets (later +)
    a.fill_betweenx([ys[-1] - 0.35, ys[-1] + 0.35], -p.mde_h, p.mde_h, color=BAND, lw=0, zorder=0)
    for y, r in zip(ys, d.itertuples()):
        a.plot([-r.hi90, -r.lo90], [y, y], color=INK, lw=1.6, zorder=2)
        a.scatter([-r.offset_h], [y], s=45, zorder=3, color="white" if not r.own_test_scored else INK, edgecolor=INK,
                  lw=1.4)
    a.scatter([-p.pooled_offset_h], [ys[-1]], marker="D", s=70, color=INK, zorder=3)
    a.axvline(0, color=pf.GREY, lw=0.8, zorder=1)
    a.axvline(-pso, color=PSO, lw=1.2, ls="--", zorder=1)
    a.text(-pso, ys[0] + 0.55, "psoriasis", color=PSO, fontsize=9, ha="center", va="bottom")
    a.set_yticks(ys, labels)
    a.tick_params(axis="y", length=0)
    a.set_ylim(ys[-1] - 0.6, ys[0] + 1.0)
    a.set_xlabel("lesion peaks later than the\nperson's own tissue [h]")
    # B: clock-plane variance, log ratio
    for y, r in zip(ys, d.itertuples()):
        b.plot([r.r - Z90 * r.r_se, r.r + Z90 * r.r_se], [y, y], color=INK, lw=1.6, zorder=2)
        b.scatter([r.r], [y], s=45, zorder=3, color="white" if not r.own_test_scored else INK, edgecolor=INK, lw=1.4)
    yp = ys[-1]
    b.plot([p.pooled_r - Z90 * p.pooled_r_se, p.pooled_r + Z90 * p.pooled_r_se], [yp, yp], color=INK, lw=1.6)
    b.scatter([p.pooled_r], [yp], marker="D", s=70, color=INK, zorder=3)
    for q, col in ((p.matched_r_q05, LIGHT), (p.responsive_r_q05, DARK)):
        b.plot([q, q], [yp - 0.35, yp + 0.35], color=col, lw=3, zorder=1, solid_capstyle="butt")
    b.axvline(0, color=pf.GREY, lw=0.8, zorder=1)
    b.set_yticks(ys, [""] * len(ys))
    b.tick_params(axis="y", length=0)
    b.set_ylim(a.get_ylim())
    b.set_xlabel("clock variance, lesion against\nown tissue [log ratio]")
    fig = lay.finalize()
    print(f"pooled offset {-p.pooled_offset_h:+.3f} h later, MDE {p.mde_h:.2f} h; psoriasis 14 genes {-pso:.2f} h later; "
          f"pooled log variance ratio {p.pooled_r:.3f} (ratio {np.exp(p.pooled_r):.2f}), matched q05 "
          f"{p.matched_r_q05:.3f}, responsive q05 {p.responsive_r_q05:.3f}")
    print(pf.collisions(fig))
    pf.save(fig, OUT / "lesions_steady")


if __name__ == "__main__":
    main()
