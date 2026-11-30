"""Slide figure (results, organisation in health, 3.3b): organ loudness is in part a conserved organ property.

Organ clock gain (relative amplitude on each species' own host, A383 fits) compared across species, organs matched by
the A384 organ map (human GTEx fast deaths; baboon, Mure 2018, euthanised; sheep, slaughter).
A. baboon against sheep (20 organs). B. human against baboon (17 organs). Dots coloured by organ system (baboon code);
dashed: identity. In B, testis (quietest in both, included in the
correlation) is drawn off scale at the lower-left corner so that it does not set the axis range. Gains relative to each species' geometric mean over its organs, log axes.
C. Spearman rank correlation of organ gains per species pair and their mean T (bars), with the 95th percentile of 200
expression-matched gene sets where computed (baboon-sheep and T; tick). H384.1 (T beyond matched genes) PASS; H384.2
(baboon-sheep) reported only (power 0.75 < 0.8).

Status: A384 registered, BLIND for every cross-species correlation and companion statistic; organ labels descriptive.
Data: exploratory/A383_species_organisation/output/{gains_a384,tests_a384}.csv.
Output: presentation/figures/species_gain/species_gain.{svg,png} (wide).

    python scripts/species_gain.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

import paperfig as pf
from _systems import COLOR, baboon_system, legend_in

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A383_species_organisation/output"
OUT = PAPER / "presentation" / "figures" / "species_gain"
INK, MATCHED = "#222222", "#BBBBBB"
NAME = {"STF": "stomach", "OMF": "visceral fat", "WAS": "subcut. fat", "ADC": "adrenal", "AOR": "aorta", "ASC": "colon",
        "HEA": "heart", "KIC": "kidney", "LIV": "liver", "LUN": "lung", "MUG": "muscle", "SKI": "skin", "THR": "thyroid",
        "OES": "oesophagus", "DEC": "sigmoid colon", "PRO": "prostate", "TES": "testis", "WAR": "perirenal fat",
        "DUO": "duodenum", "ILE": "ileum", "CEC": "caecum", "SPL": "spleen", "BOM": "bone marrow", "MEL": "lymph node"}


def scatter(ax, g, a, b, label_a, label_b, offscale=()):
    """Organ gains of species a (y) against b (x). Organs in `offscale` (baboon codes) stay in the statistic but are drawn
    as an open marker at the lower-left corner so that they do not set the axis range (user, 2026-11-30: testis)."""
    x = g.dropna(subset=[f"log_gain_{a}", f"log_gain_{b}"])
    on = ~x.baboon.isin(offscale)
    ga, gb = np.exp(x[f"log_gain_{a}"]), np.exp(x[f"log_gain_{b}"])
    lim = (0.8 * min(ga[on].min(), gb[on].min()), 1.25 * max(ga[on].max(), gb[on].max()))
    ax.plot(lim, lim, color=pf.GREY, lw=0.8, ls="--", zorder=1)
    ax.scatter(gb[on], ga[on], s=36, c=[COLOR[baboon_system(c)] for c in x.baboon[on]], edgecolor="white", lw=0.4,
               zorder=3)
    for r, ya, xb in zip(x[~on].itertuples(), ga[~on], gb[~on]):
        p = (lim[0] * 1.06, lim[0] * 1.06)
        ax.scatter(*p, s=40, marker="<", facecolor="white", edgecolor=COLOR[baboon_system(r.baboon)], lw=1.2,
                   zorder=3, clip_on=False)
        ax.annotate(f"{NAME[r.baboon]}, quietest in both, off scale\n({b} {xb:.2f}, {a} {ya:.2f})", p, xytext=(8, 0),
                    textcoords="offset points", va="center", fontsize=8.5, color=INK)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ticks = [t for t in (0.25, 0.5, 1, 2, 4) if lim[0] <= t <= lim[1]]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel(f"organ gain, {label_b} [fold]")
    ax.set_ylabel(f"organ gain, {label_a} [fold]")
    ax.set_aspect("equal")
    return np.asarray(gb[on]), np.asarray(ga[on]), [NAME[c] for c in x.baboon[on]]


def bars(ax, t):
    rows = [("baboon\nsheep", "rho_baboon_sheep", "organs_baboon_sheep", "matched_baboon_sheep_q95"),
            ("human\nbaboon", "rho_human_baboon", "organs_human_baboon", None),
            ("human\nsheep", "rho_human_sheep", "organs_human_sheep", None),
            ("mean", "T", None, "matched_T_q95")]
    for i, (lab, key, n, q) in enumerate(rows):
        ax.bar([i], [t[key]], width=0.6, color=INK if key == "T" else pf.GREY, zorder=2)
        if q:
            ax.plot([i - 0.3, i + 0.3], [t[q]] * 2, color=MATCHED, lw=2.4, solid_capstyle="butt", zorder=3)
        if n:
            ax.annotate(f"{int(t[n])}", (i, t[key]), xytext=(0, 3), textcoords="offset points", ha="center",
                        va="bottom", fontsize=9, color=pf.GREY)
    ax.axhline(0, color=pf.GREY, lw=0.6)
    ax.set_xticks(range(len(rows)), [r[0] for r in rows])
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 1)
    ax.set_ylabel("rank agreement of\norgan gains (Spearman)")


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    g = pd.read_csv(SRC / "gains_a384.csv")
    for sp in ("human", "baboon", "sheep"):  # centre each species on its geometric mean over its mapped organs
        g[f"log_gain_{sp}"] -= g[f"log_gain_{sp}"].mean()
    t = pd.read_csv(SRC / "tests_a384.csv", index_col=0)["value"]
    t = pd.to_numeric(t, errors="coerce")
    lay = pf.Layout.slide("ABC", kind="wide", col_ratios=[1, 1, 0.8])
    pa = scatter(lay.axes["A"], g, "baboon", "sheep", "baboon", "sheep")
    pb = scatter(lay.axes["B"], g, "human", "baboon", "human", "baboon", offscale=("TES",))
    bars(lay.axes["C"], t)
    legend_in(lay.axes["A"], fontsize=8.5, loc="upper left")
    fig = lay.finalize()
    for k, (x, y, lab) in zip("AB", (pa, pb)):  # labels placed on the final layout
        pf.place_labels(lay.axes[k], x, y, lab, fontsize=8.5, color=INK)
    print(f"baboon-sheep {len(pa[0])} organs, human-baboon {len(pb[0])} organs")
    print(t[["rho_baboon_sheep", "matched_baboon_sheep_q95", "rho_human_baboon", "rho_human_sheep", "T",
             "matched_T_q95", "p_perm"]].round(3).to_string())
    print(pf.collisions(fig))
    pf.save(fig, OUT / "species_gain")


if __name__ == "__main__":
    main()
