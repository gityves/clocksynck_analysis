"""Slide figure (systemic states, intensive care): each organ's clock moves left on the fingerprint plane, its shared
rhythm falls while its own noise stays: a lost drive (noise units, as the health slide `oscillator_frame.py`).

S. The frame, as on the health slide (`oscillator_frame.frame`; user, 2026-12-01: keep the small scheme here).
A. Per tissue (11 GTEx body tissues: the registered 12 without whole blood, whose clock is not readable in health,
   slide 3.1b; user, 2026-12-01; organ-system colours), the move from fast deaths (origin, grey) to ventilated
   donors with a living brain, matched design, 14 genes: x = change in log shared rhythm S = z2 V (ventilated minus
   fast), y = change in log own noise psi beyond the expression-matched companions (clock minus the median of 200
   A263 sets; ventilated minus fast). Grey lines: the move each cause predicts (drive 0, damping 0.5, readout scale 1).
   Black diamond: medians over the 11 tissues (not labelled; say it). Their ratio, -0.07, is a post hoc point value;
   the registered kappa (12 tissues, blood included, medians barely move) is panel B's.
B. The same fingerprint as a slope with its 90 % interval (500 donor bootstraps): intensive care within organs (kappa)
   beside the across-organ slope of the healthy baboon organs and the rhythmic output genes (as on the health slide).

Status: A412 registered, NOT BLIND for A349 part 2 (host spreads, coupling), BLIND for every psi contrast; H412.1 PASS
(kappa interval below 0.5). Core loop kappa 0.236 (0.054 to 0.468), not decided. Post-mortem; aggregates per tissue
only (GTEx controlled access).
Data: exploratory/A412_icu_own_noise/output/{score_tissues,score_kappa}.csv; A395 / A407 outputs via oscillator_frame.
Output: presentation/figures/icu_moves/icu_moves.{svg,png} (wide).

    python scripts/icu_moves.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import paperfig as pf

sys.path.insert(0, str(Path(__file__).resolve().parent))
import oscillator_frame as osc  # noqa: E402
from _systems import COLOR, gtex_system  # noqa: E402

PAPER = Path(__file__).resolve().parents[2]
ICU = PAPER / "exploratory/A412_icu_own_noise/output"
OUT = PAPER / "presentation" / "figures" / "icu_moves"
SHORT = {"Muscle - Skeletal": "muscle", "Thyroid": "thyroid", "Artery - Tibial": "artery",
         "Heart - Atrial Appendage": "heart", "Adipose - Visceral (Omentum)": "visceral fat",
         "Esophagus - Mucosa": "oesophagus", "Nerve - Tibial": "nerve", "Skin - Not Sun Exposed (Suprapubic)": "skin",
         "Skin - Sun Exposed (Lower leg)": "skin, sun", "Adipose - Subcutaneous": "subcut. fat", "Lung": "lung"}


OFFSET = {"subcut. fat": (-6, -12, "right"), "skin, sun": (6, 2, "left"), "skin": (6, 2, "left"),
          "lung": (-6, -3, "right"), "nerve": (0, 8, "center"), "artery": (0, -14, "center")}  # label nudges [pt]


def moves(ax, t):
    x, y = -t.dS.to_numpy(), -t.dpsi_star.to_numpy()
    xl = 1.1 * np.abs(x).max()
    yl = 1.35 * np.abs(y).max()
    xr = 0.5 * xl  # every tissue left of 0.25: keep a short right margin for the line labels
    for sl, lab in osc.LADDER:  # predicted moves through the origin, labelled where they leave the panel
        lo = -xl if sl * xl <= yl else -yl / sl
        hi = xr if sl * xr <= yl else yl / sl
        ax.plot([lo, hi], [sl * lo, sl * hi], color=osc.MUTED, lw=1.0, ls="--", zorder=1)
        ax.text(hi, sl * hi, lab.replace("\n", " "), ha="right", va="bottom", fontsize=9, color=osc.MUTED)
    ax.axvline(0, color=osc.MUTED, lw=0.5, zorder=0)
    ax.scatter([0], [0], s=60, color="#6E6E6E", zorder=3)
    ax.text(0.06, -0.08, "fast deaths", ha="left", va="top", fontsize=9, color="#6E6E6E")
    ax.scatter(x, y, s=40, c=[COLOR[gtex_system(k)] for k in t.tissue], edgecolor="white", lw=0.4, zorder=3)
    for xi, yi, k in zip(x, y, t.tissue):
        name = SHORT.get(k, k)
        dx, dy, ha = OFFSET.get(name, (4, 3, "left"))
        ax.annotate(name, (xi, yi), xytext=(dx, dy), textcoords="offset points", fontsize=8, color=osc.INK, ha=ha)
    mx, my = np.median(x), np.median(y)
    ax.scatter([mx], [my], marker="D", s=70, color=osc.INK, zorder=4)
    ax.set_xlim(-xl, xr)
    ax.set_ylim(-yl, yl)
    ax.set_xlabel("change in shared rhythm [log]\n(ventilated minus fast)")
    ax.set_ylabel("change in own noise [log]")
    return mx, my


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(ICU / "score_tissues.csv").query("gene_set == '14 genes' and design == 'matched'")
    t = t[t.tissue != "Whole Blood"]  # no readable clock in health (slide 3.1b); user, 2026-12-01
    k = pd.read_csv(ICU / "score_kappa.csv").query("gene_set == '14 genes' and design == 'matched'").iloc[0]
    o = pd.read_csv(osc.SRC / "organs_14_genes.csv", index_col="organ")
    comp = pd.read_csv(osc.SRC / "a407/companions_unread.csv").query("used >= 15").b_t
    clock = pd.read_csv(osc.SRC / "a407/tests_clock.csv").query(
        "readout == '14 genes' and waveform == 'baboon-fitted' and slope == 'b_t corrected'").iloc[0]
    icu = pd.Series({"value": k.kappa, "lo90": k.lo90, "hi90": k.hi90})
    lay = pf.Layout.slide("SAB", kind="wide", col_ratios=[0.75, 1.3, 1])
    osc.frame(lay.axes["S"])
    mx, my = moves(lay.axes["A"], t)
    osc.slopes(lay.axes["B"], comp, clock, icu)
    fig = lay.finalize()
    print(f"tissues {len(t)} (no blood); kappa without blood {my / mx:.3f} (post hoc); median change shared rhythm {mx:.3f} log (fold {np.exp(-mx):.2f} lower), own noise {my:.3f}; "
          f"kappa {k.kappa:.3f} ({k.lo90:.3f} to {k.hi90:.3f}); baboon organs {len(o)}")
    print(pf.collisions(fig))
    pf.save(fig, OUT / "icu_moves")


if __name__ == "__main__":
    main()
