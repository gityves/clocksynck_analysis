"""Slide figure (results, before birth, 2.1b): inside the fetal adrenal, the clock-shaped state is detected in the cortex,
not in the medulla; the stroma is not resolved.

Clock-gene covariation between individuals (C, signed coherence of the 14 clock genes against the adult waveform) per
adrenal cell class, from per-fetus single-cell pseudobulks (A244 classifier, >= 200 cells per class and fetus; Kameneva,
Wang, Cheng, Dong and other open cohorts; 34 / 33 / 30 fetuses). Bars: measured C, filled when significant and above
the 95th percentile of 200 expression-matched and 200 stress-responsive gene sets (A244 H244.1), open when not. Lines
across each bar: matched (light grey) and stress-responsive (dark grey) 95th percentiles. Open markers: median C of the
adult adrenal clock subsampled to the same design (fetuses, depths) at full, three-quarter and half size (A244 power
stage, 200 subsamples each): what the design reads for a clock of that size.

Status: A244 registered, data partly seen (same fetuses as A242; ledger class R); stroma descriptive (not in H244.1).
Aggregates only.
Data: exploratory/A244_fetal_adrenal_classes/output/{l1,verdicts_a244,feasibility_passrates}.csv.
Output: presentation/figures/fetal_adrenal_regions/fetal_adrenal_regions.{svg,png} (half).

    python scripts/fetal_adrenal_regions.py
"""
from pathlib import Path

import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A244_fetal_adrenal_classes/output"
OUT = PAPER / "presentation" / "figures" / "fetal_adrenal_regions"
HUMAN = sns.color_palette().as_hex()[0]
INK, MATCHED, RESPONSIVE = "#222222", "#BBBBBB", "#6E6E6E"
CLASSES = {"cortex": "cortex", "stroma": "stroma", "medulla": "medulla"}
SIZES = {"a1": ("D", "adult size"), "a0.75": ("s", "three quarters"), "a0.5": ("o", "half")}
BAR = 0.5


def table() -> pd.DataFrame:
    l1 = pd.read_csv(SRC / "l1.csv").set_index("test")
    pr = pd.read_csv(SRC / "feasibility_passrates.csv").set_index(["test", "setting"])
    d = l1.loc[list(CLASSES), ["n", "C", "p", "matched_q95", "responsive_q95", "clock_specific"]].copy()
    for s in SIZES:
        d[f"C_{s}"] = [pr.loc[(c, s), "median_stat"] for c in CLASSES]
        d[f"pass_{s}"] = [pr.loc[(c, s), "pass_rate"] for c in CLASSES]
    v = pd.read_csv(SRC / "verdicts_a244.csv").set_index("test").verdict.str.upper()
    d["ok"] = [v.get(c) == "PASS" for c in CLASSES]
    return d


def panel(ax, d):
    for i, (c, r) in enumerate(d.iterrows()):
        ax.bar([i], [r.C], width=BAR, color=HUMAN if r.ok else "white", edgecolor=HUMAN, lw=1.6, zorder=2)
        for q, col in ((r.matched_q95, MATCHED), (r.responsive_q95, RESPONSIVE)):
            ax.plot([i - BAR / 2, i + BAR / 2], [q] * 2, color=col, lw=2.2, solid_capstyle="butt", zorder=3)
        for s, (m, _) in SIZES.items():
            ax.scatter([i + 0.38], [r[f"C_{s}"]], s=38, marker=m, facecolor="white", edgecolor=HUMAN, lw=1.2, zorder=4)
    ax.axhline(0, color=pf.GREY, lw=0.6, zorder=1)
    ax.set_xticks(range(len(d)), [CLASSES[c] for c in d.index])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, len(d) - 0.35)
    ax.set_ylim(-0.2, 1.0)
    ax.set_ylabel("clock-gene covariation\nbetween individuals, C")


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    lay = pf.Layout.slide("A", kind="half", height=110)
    d = table()
    panel(lay.axes["A"], d)
    h = [Patch(facecolor=HUMAN, edgecolor=HUMAN, label="fetal adrenal, clock-specific"),
         Patch(facecolor="white", edgecolor=HUMAN, label="not clock-specific"),
         Line2D([], [], color=MATCHED, lw=2.2, label="matched genes, 95th pct"),
         Line2D([], [], color=RESPONSIVE, lw=2.2, label="stress-responsive genes, 95th pct")]
    h += [Line2D([], [], ls="", marker=m, ms=7, mfc="white", mec=HUMAN, label=f"expected, clock at {lab}")
          for m, lab in SIZES.values()]
    lay.shared_legend("A", h, [x.get_label() for x in h], side="bottom", ncol=2, fontsize=10, handletextpad=0.3,
                      columnspacing=1.0)
    fig = lay.finalize()
    pd.set_option("display.width", 200)
    print(d.round(3).to_string())
    print(pf.collisions(fig))
    pf.save(fig, OUT / "fetal_adrenal_regions")


if __name__ == "__main__":
    main()
