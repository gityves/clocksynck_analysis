"""Slide figure (results, organisation in health, person volume): persons differ in a clock volume shared by their
organs, in human deaths and in two other mammals; each dataset read against its own random genes.

Leverage: correlation of the clock-plane radii of two halves of a person's (animal's) tissues after the phase harmonics
are removed (`clocksync.elasticity.radius_covariance`). One pair of bars per dataset (user, 2026-12-01): dark blue,
14 clock genes; light blue, core loop (11 genes, without PER1, PER2, NR1D1); ticks: 95th percentiles of the expression-matched (light grey) and
stress-responsive (dark grey) gene sets of that dataset and readout. Datasets:
- human, fast deaths (GTEx, 244 donors; A336 part 2, registered, core loop blind);
- human, violent instantaneous deaths (GTEx Hardy 1, 34 donors; A367, registered; core loop only scored against
  companions);
- sheep (A385b, registered as a deviation: core loop not decidable, power 0.70; 14 genes beyond both, 0.558);
- mouse (Deota 2023, 48 mice, 16 tissues, within ZT x feeding-arm cells, external Wolff waveform; A406: core passes
  at the matched line, 0.263 against 0.260, but the simulated null reaches it in 4 of 20 replicates: not separated
  from individual phase departures; 14 genes descriptive).

Not drawn (slide text): living women (MuTHER fat and skin, A368): a GTEx-size shared clock volume is excluded; sheep and
mouse leverage partly carried by PER1 / PER2 / NR1D1 (A449, gene-drop null: sheep paired 14 - core 0.222, 0.124 to
0.337; mouse trio drop at the 0.3rd percentile of random drops).
Data: exploratory/A336_two_readouts/output/person_gtex.csv; exploratory/A367_hardy_agonal/output/tests.csv;
exploratory/A385_sheep_person/output/b_tests_deviation.csv; exploratory/A400_mouse_person/output/d406_scores.csv.
Output: presentation/figures/person_species/person_species.{svg,png} (half).

    python scripts/person_species.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
EXP = PAPER / "exploratory"
OUT = PAPER / "presentation" / "figures" / "person_species"
BLUE, PALE, INK, LIGHT, DARK = "#1F77B4", "#9ECAE1", "#222222", "#BBBBBB", "#6E6E6E"  # 14 genes, core loop


def rows():
    """(label, {readout: (leverage, matched q95, responsive q95) or None})."""
    g = pd.read_csv(EXP / "A336_two_readouts/output/person_gtex.csv").set_index("gene_set")
    v = pd.read_csv(EXP / "A367_hardy_agonal/output/tests.csv").set_index("gene_set")
    s = pd.read_csv(EXP / "A385_sheep_person/output/b_tests_deviation.csv")  # registered A385b companions
    s.index = ["core", "14 genes"]
    m = pd.read_csv(EXP / "A400_mouse_person/output/d406_scores.csv").query(
        "read == 'E' and variant == 'V2 ZT x arm cells'").set_index("readout")
    trip = lambda d, k, a, b, c: (d.loc[k, a], d.loc[k, b], d.loc[k, c])  # noqa: E731
    return [
        (f"human, fast deaths\n({int(g.loc['core', 'donors'])} donors)",
         {"14 genes": trip(g, "14 genes", "leverage", "matched_q95", "responsive_q95"),
          "core": trip(g, "core", "leverage", "matched_q95", "responsive_q95")}),
        ("human, violent deaths\n(34 donors)",
         {"14 genes": None, "core": trip(v, "core", "lev_h1", "matched_q95_h1", "responsive_q95_h1")}),
        ("sheep", {"14 genes": trip(s, "14 genes", "leverage", "sheep_matched_q95", "sheep_responsive_q95"),
                   "core": trip(s, "core", "leverage", "sheep_matched_q95", "sheep_responsive_q95")}),
        ("mouse (48)", {"14 genes": trip(m, "14 genes", "leverage", "matched_q95", "responsive_q95"),
                        "core": trip(m, "core", "leverage", "matched_q95", "responsive_q95")}),
    ]


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    rs = rows()
    lay = pf.Layout.slide("A", kind="half", height=105)
    ax = lay.axes["A"]
    ys = np.arange(len(rs))[::-1] * 1.0
    for y, (lab, d) in zip(ys, rs):
        for dy, rd, col in ((0.19, "14 genes", BLUE), (-0.19, "core", PALE)):
            if d[rd] is None:
                continue
            lev, mq, rq = d[rd]
            ax.barh(y + dy, lev, height=0.36, color=col, zorder=2)
            for q, c in ((mq, LIGHT), (rq, DARK)):
                ax.plot([q, q], [y + dy - 0.2, y + dy + 0.2], color=c, lw=2.5, solid_capstyle="butt", zorder=3)
            print(f"{lab.splitlines()[0]}, {rd}: {lev:.3f} (matched q95 {mq:.3f}, responsive q95 {rq:.3f})")
    ax.axvline(0, color=pf.GREY, lw=0.8, zorder=0)
    ax.set_yticks(ys, [r[0] for r in rs])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 1.0)
    ax.set_ylim(ys[-1] - 0.55, ys[0] + 0.55)
    ax.set_xlabel("leverage: how reliably a person's organs\nshare their clock volume [r]")
    ax.legend(handles=[Line2D([], [], ls="", marker="s", ms=8, color=BLUE, label="14 clock genes"),
                       Line2D([], [], ls="", marker="s", ms=8, color=PALE, label="core loop"),
                       Line2D([], [], color=LIGHT, lw=2.5, label="matched genes, 95th pct"),
                       Line2D([], [], color=DARK, lw=2.5, label="stress-responsive, 95th pct")],
              loc="lower right", frameon=False, fontsize=8)
    fig = lay.finalize()
    print(pf.collisions(fig))
    pf.save(fig, OUT / "person_species")


if __name__ == "__main__":
    main()
