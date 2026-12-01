"""Slide figure (results, organisation in health, 3.4a): louder organs follow the body's time more closely, in four
mammals, beyond random gene sets.

A. Human, GTEx fast deaths, 27 peripheral tissues (as `organs_health.py` panel A): coupling against the amplitude shared
   with the body's clock state, sqrt(S); grey: c = S / (S + D) at the median departure D (the definition of c at a
   constant D, not a fit). Right axis: the phase SD a coupling implies.
B. Per species, Spearman rho between a peripheral organ's own clock amplitude and its coupling (A383: human 26 tissues,
   baboon 35, sheep 35; A394: mouse 16), against the 95th percentile of 200 expression-matched (light grey) and 200
   stress-responsive (dark grey) gene sets run through the same fits. Human A383 setup (0.745) differs slightly from
   panel A's A104 table (0.734).

Status: A383 registered, BLIND for every companion statistic (human, baboon and sheep rho known from A104 / A271:
ledger class R); A394 registered, BLIND for the mouse rho (class C). H383.1 pass in all three (baboon at the responsive
line, 0.503 vs 0.502); H394.1 pass.
Data: exploratory/A294_floor/output/tissues.csv; exploratory/A383_species_organisation/output/tests_a383.csv;
exploratory/A394_mouse_organisation/output/tests_a394.csv.
Output: presentation/figures/organs_species/organs_species.{svg,png} (half).

    python scripts/organs_species.py
"""
import sys
from pathlib import Path

import pandas as pd

import paperfig as pf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _systems import legend_in  # noqa: E402
from organs_health import coupling_curve, hours_axis  # noqa: E402

PAPER = Path(__file__).resolve().parents[2]
EXP = PAPER / "exploratory"
OUT = PAPER / "presentation" / "figures" / "organs_species"
INK, MATCHED, RESPONSIVE = "#222222", "#BBBBBB", "#6E6E6E"


def species_table() -> pd.DataFrame:
    a = pd.read_csv(EXP / "A383_species_organisation/output/tests_a383.csv")
    a = a.rename(columns={"tissues_part1": "tissues", "matched_rho_q95": "matched_q95",
                          "responsive_rho_q95": "responsive_q95"})[["species", "tissues", "rho", "p_perm",
                                                                  "matched_q95", "responsive_q95"]]
    m = pd.read_csv(EXP / "A394_mouse_organisation/output/tests_a394.csv").query("test == 'H394.1'").iloc[0]
    a.loc[len(a)] = dict(species="mouse", tissues=m.tissues, rho=m.stat, p_perm=m.p_perm, matched_q95=m.matched_q95,
                         responsive_q95=m.responsive_q95)
    return a


def panel_b(ax, d):
    for i, r in enumerate(d.itertuples()):
        y = len(d) - 1 - i
        for q, c in ((r.matched_q95, MATCHED), (r.responsive_q95, RESPONSIVE)):
            ax.plot([q, q], [y - 0.28, y + 0.28], color=c, lw=2.4, solid_capstyle="butt", zorder=2)
        ax.plot([0, r.rho], [y, y], color=INK, lw=1.2, zorder=1)
        ax.scatter([r.rho], [y], s=60, color=INK, zorder=3)
        ax.annotate(f"{int(r.tissues)} organs", (r.rho, y), xytext=(8, 0), textcoords="offset points", va="center",
                    fontsize=9, color=pf.GREY)
    ax.set_yticks(range(len(d)), list(d.species)[::-1])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, len(d) - 0.4)
    ax.set_xlabel("louder organs more coupled\n(Spearman rho)")
    ax.plot([], [], color=MATCHED, lw=2.4, label="random genes")
    ax.plot([], [], color=RESPONSIVE, lw=2.4, label="stress-responsive")
    ax.legend(loc="lower right", fontsize=8.5, frameon=False, handlelength=1.2)


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(EXP / "A294_floor/output/tissues.csv", index_col="tissue")
    d = species_table()
    lay = pf.Layout.slide("AxB", kind="half", width=260, height=105, col_ratios=[1, 0.13, 0.9], blank=("x",))  # user, 2026-12-01: wider, lower
    coupling_curve(lay.axes["A"], t)
    legend_in(lay.axes["A"], fontsize=7.5, loc="upper left")
    lay.axes["A"].set_title("human", fontsize=13, color=INK)
    hours_axis(lay.axes["A"])
    panel_b(lay.axes["B"], d)
    lay.axes["B"].set_title("four mammals", fontsize=13, color=INK)
    fig = lay.finalize()
    print(d.round(3).to_string(index=False))
    print(pf.collisions(fig))
    pf.save(fig, OUT / "organs_species")


if __name__ == "__main__":
    main()
