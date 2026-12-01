"""Slide figure (results, where clocks break locally): psoriatic lesions run about 1 h behind the same person's
uninvolved skin on the core loop, in discovery, held-out and blind series; atopic lesions barely move.

One panel, core loop (11 clock genes, without PER1, PER2, NR1D1). x: how much later the lesion's clock peaks than the
same person's uninvolved skin [h] (clocksync offsets, > 0 = advanced, are negated: + = later). Rows:
- discovery: nine psoriasis series (A347, pooled over paired persons; core loop registered and blind);
- held out: six psoriasis series never scored on the core loop before (A451, H451.1 PASS, p 0.002, q matched 0.005;
  14-gene values of these series known from A54, hence R);
- blind cohort: GSE154200, 81 persons (A183; core-loop re-read A335 part 1b / A336: -1.00 h, at the line, q 0.049);
- atopic lesions: eight series (A347).
Dots: one per series, area proportional to the paired persons; black diamond: pooled offset (inverse-variance weights
of the script that scored it). Grey band: 90 % of the label-swap null around 0 (+-1.645 placebo SD; not available for
the blind cohort). Psoriasis blue, atopic orange.
Not on the figure (slide text): psoriasis minus atopic, core loop, 0.75 h (90 % 0.37 to 1.17 h; H347.3 PASS).

Status: A347 R (core), A451 R (H451.1 PASS), A183 R (core re-read at the line); the A308 calibration rule is E.
Composition not addressed (keratinocytes not resolved, A160).
Data: exploratory/A347_inflamed_skin/output/score/{per_series,families,difference}.csv;
exploratory/A347_inflamed_skin/output/a451/score/{per_series,families}.csv; exploratory/A336_two_readouts/output/part1/a183.csv.
Output: presentation/figures/psoriasis_shift/psoriasis_shift.{svg,png} (half).

    python scripts/psoriasis_shift.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
EXP = PAPER / "exploratory"
OUT = PAPER / "presentation" / "figures" / "psoriasis_shift"
PSO, AD, INK, BAND = "#1F77B4", "#FF7F0E", "#222222", "#E6E6E6"


def rows():
    """(label, colour, per-series offsets [h, later +], persons per series, pooled [h, later +], null SD [h] or None)."""
    a347 = EXP / "A347_inflamed_skin/output/score"
    a451 = EXP / "A347_inflamed_skin/output/a451/score"
    s = pd.read_csv(a347 / "per_series.csv").query("readout == 'core'")
    f = pd.read_csv(a347 / "families.csv").query("readout == 'core' and family == 'matched'").set_index("disease")
    h = pd.read_csv(a451 / "per_series.csv").query("readout == 'core'")
    hf = pd.read_csv(a451 / "families.csv").query("readout == 'core' and family == 'matched'").iloc[0]
    b = pd.read_csv(EXP / "A336_two_readouts/output/part1/a183.csv").set_index("id").loc["A183_H183.1"]
    n_blind = int(pd.read_csv(EXP / "A183_skin_gse154200/output/h183_1_paired_pooled.csv", index_col=0)
                  .loc["n_pairs", "value"])
    pso, ad = s.query("disease == 'psoriasis'"), s.query("disease == 'atopic_dermatitis'")
    return [
        (f"discovery\n{len(pso)} series", PSO, -pso.offset_h, pso.n_pairs, -f.loc["psoriasis", "clock_offset_h"],
         f.loc["psoriasis", "clock_placebo_sd_h"]),
        (f"held out\n{len(h)} series", PSO, -h.offset_h, h.n_pairs, -hf.clock_offset_h, hf.clock_placebo_sd_h),
        (f"blind cohort\n{n_blind} persons", PSO, pd.Series([], dtype=float), pd.Series([], dtype=float),
         -float(b.value_core), None),
        (f"atopic lesions\n{len(ad)} series", AD, -ad.offset_h, ad.n_pairs,
         -f.loc["atopic_dermatitis", "clock_offset_h"], f.loc["atopic_dermatitis", "clock_placebo_sd_h"]),
    ]


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    rs = rows()
    d = pd.read_csv(EXP / "A347_inflamed_skin/output/score/difference.csv").set_index("readout").loc["core"]
    lay = pf.Layout.slide("A", kind="half", height=110)
    ax = lay.axes["A"]
    rng = np.random.default_rng(1)
    for i, (lab, col, off, n, pooled, sd) in enumerate(rs):
        y = len(rs) - 1 - i
        if sd is not None:
            ax.fill_betweenx([y - 0.32, y + 0.32], -1.645 * sd, 1.645 * sd, color=BAND, lw=0, zorder=0)
        ax.scatter(off, y + rng.uniform(-0.18, 0.18, len(off)), s=3 * np.asarray(n, float), color=col, alpha=0.55,
                   edgecolor="white", lw=0.4, zorder=2)
        ax.scatter([pooled], [y], marker="D", s=70, color=INK, zorder=3)
        print(f"{lab.replace(chr(10), ' ')}: pooled {pooled:+.3f} h later; series {len(off)}"
              + (f", null 90 % +-{1.645 * sd:.2f} h" if sd is not None else ""))
    print(f"psoriasis minus atopic (core): {-d.D_h:.3f} h later (90 % {-d.D_hi90:.3f} to {-d.D_lo90:.3f})")
    ax.axvline(0, color=pf.GREY, lw=0.8, zorder=1)
    ax.set_yticks(range(len(rs)), [r[0] for r in rs][::-1])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.6, len(rs) - 0.4)
    ax.set_xlabel("lesion peaks later than the\nperson's uninvolved skin [h]")
    fig = lay.finalize()
    print(pf.collisions(fig))
    pf.save(fig, OUT / "psoriasis_shift")


if __name__ == "__main__":
    main()
