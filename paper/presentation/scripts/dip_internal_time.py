"""Slide figure (method, GTEx): internal time read by CHIRAL (DIP) and by clocksync (host), each against the time of death.

2D histograms (3 h x 3 h cells, share of the group's donors; cells with < 5 donors are blank, GTEx controlled access).
Columns: CHIRAL's donor internal phase (DIP, its clock hours) and clocksync's host phase (15 GTEx tissues, rotated onto the
time of death by one constant per group); x: time of death. Rows: fast deaths (Hardy 1-2), ventilator cases (Hardy 0).
Grey lines: identity, wrapped around the day.
Status: post hoc, descriptive (`compute_dip_histogram.py`; agreement as A27 part 2 D5b). Numbers go in the slide text:
paper/results/figure_3/output/gtex_cues/dip_agreement_boot.csv.
Data: paper/results/figure_3/output/gtex_cues/dip_hist2d.csv.
Output: presentation/figures/dip_internal_time/dip_internal_time.{svg,png} (half).

    python scripts/dip_internal_time.py
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "results/figure_3/output/gtex_cues"
OUT = PAPER / "presentation" / "figures" / "dip_internal_time"
ROWS = (("fast deaths", "fast deaths"), ("ventilator", "ventilator cases"))
COLS = (("dip", "CHIRAL DIP [h]"), ("host", "clocksync host phase [h]"))
VMAX = 0.08


def panel(ax, h):
    e = np.arange(0, 27, 3)
    share = (h.n / h.n_total).to_numpy().reshape(8, 8).T  # rows: y bins
    m = ax.pcolormesh(e, e, np.ma.masked_invalid(share), cmap=matplotlib.colormaps["Blues"], vmin=0, vmax=VMAX)
    for k in (-24, 0, 24):
        ax.plot([0 + k, 24 + k], [0, 24], color=pf.GREY, lw=0.8)
    ax.set_xlim(0, 24)
    ax.set_ylim(0, 24)
    ax.set_xticks([0, 6, 12, 18, 24])
    ax.set_yticks([0, 6, 12, 18, 24])
    ax.set_aspect("equal")
    return m


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    h = pd.read_csv(SRC / "dip_hist2d.csv")
    lay = pf.Layout.slide("ABK\nCDK", kind="half", height=150, col_ratios=[1, 1, 0.05])
    for r, (g, glab) in enumerate(ROWS):
        for c, (p, plab) in enumerate(COLS):
            ax = lay.axes["ABCD"[2 * r + c]]
            m = panel(ax, h[(h.group == g) & (h.panel == p)])
            if r == 0:
                ax.set_title(plab.replace(" [h]", ""), fontsize=10)
            ax.set_xlabel("time of death [h]" if r == 1 else "")
            if r == 0:
                ax.set_xticklabels([])
            ax.set_ylabel(f"{glab}\ninternal time [h]" if c == 0 else "")
            if c == 1:
                ax.set_yticklabels([])
    cb = lay.axes["K"].figure.colorbar(m, cax=lay.axes["K"])
    cb.set_label("share of donors", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    fig = lay.finalize()
    print(pd.read_csv(SRC / "dip_agreement_boot.csv").round(3).to_string(index=False))
    print(pf.collisions(fig))
    pf.save(fig, OUT / "dip_internal_time")


if __name__ == "__main__":
    main()
