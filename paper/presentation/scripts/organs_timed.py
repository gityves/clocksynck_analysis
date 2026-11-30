"""Slide figure (results, organisation in health, 3.4b): with known times, an organ's own clock noise does not grow with
its volume, unlike rhythmic output genes of the same organs (baboon).

Baboon (Mure 2018), 12 animals, one per sampling time (ZT known); 33 peripheral organs passing the timed precondition,
14 clock genes, animal-corrected (each organ refitted at ZT plus the animal's mean departure over its other organs).
Per organ: gain |a| (timed amplitude, GTEx waveform), own noise psi (timed scatter of the clock state beyond counting
noise) and phase scatter around clock time [h].
A. Schematic to scale: two organs with the same own noise and different gain, kidney medulla and pancreas; dashed
   half circle: radius = gain; disc: own noise (1 SD, sqrt psi); wedge and label: measured phase scatter.
B. log own noise against log squared gain, one dot per organ (organ-system colours); black line: OLS slope b_t through
   the means (0.22); grey references: 0 (constant own term, scatter ~ 1 / gain) and 1 (own noise grows with the gain).
C. b_t of the clock (baboon-fitted waveform, 0.226, 90 % interval) against the b_t of 109 companion sets of rhythmic
   output genes of the same organs, matched to the clock genes on peak phase and expression, each read with its own
   waveform (dots; >= 15 passing organs); 0 of 109 as low.
D. phase scatter around clock time [h] against gain, log axes; line: OLS slope (-0.75); -1 expected for a constant
   own term.

Status: A395 registered, BLIND for every timed psi and slope (H395.1 pass: b_t interval excludes 1); A407 registered,
BLIND for every companion b_t (H407.1 pass: clock below the companion q05). Core loop: b_t 0.30 (A395) / 0.46 (A407,
baboon-fitted), not decided (no gene-drop null).
Data: exploratory/A395_baboon_timed_gain/output/{organs_14_genes,tests}.csv; .../a407/{tests,tests_clock,
companions_unread}.csv.
Output: presentation/figures/organs_timed/organs_timed.{svg,png} (wide).

    python scripts/organs_timed.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Arc, Circle, Wedge

import paperfig as pf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _systems import COLOR, baboon_system  # noqa: E402

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A395_baboon_timed_gain/output"
OUT = PAPER / "presentation" / "figures" / "organs_timed"
INK, MUTED, COMP = "#222222", pf.GREY, "#BBBBBB"
H = 24 / (2 * np.pi)
PAIR = {"KIM": ("kidney medulla", 140, (-3.0, -0.9)), "PAN": ("pancreas", 62, (3.4, 5.4))}


def schematic(ax, o):
    for code, (name, ang, pos) in PAIR.items():
        r = o.loc[code]
        c = COLOR[baboon_system(code)]
        th = np.deg2rad(ang)
        x, y = r.amp_corr * np.cos(th), r.amp_corr * np.sin(th)
        half = np.rad2deg(r.scatter_corr_h / H)
        ax.add_patch(Arc((0, 0), 2 * r.amp_corr, 2 * r.amp_corr, theta1=0, theta2=180, color=MUTED, lw=0.8, ls="--"))
        ax.add_patch(Wedge((0, 0), r.amp_corr + 1.0, ang - half, ang + half, color=c, alpha=0.12, lw=0))
        ax.add_patch(Circle((x, y), np.sqrt(r.psi_corr), color=c, alpha=0.35, lw=0))
        ax.plot([0, x], [0, y], color=c, lw=1.2)
        ax.scatter([x], [y], s=20, color=c, zorder=3)
        ax.text(*pos, f"{name}\ngain {r.amp_corr:.1f}, ±{r.scatter_corr_h:.1f} h", ha="center", va="center",
                fontsize=9, color=c)
    ax.scatter([0], [0], s=14, color=INK, zorder=3)
    ax.text(0, -0.2, "clock time", ha="center", va="top", fontsize=8, color=INK)
    ax.text(3.3, -0.75, "disc: own noise (1 SD)\nwedge: phase scatter", ha="center", va="center", fontsize=8,
            color=MUTED)
    ax.set_xlim(-4.6, 5.4)
    ax.set_ylim(-1.6, 6.3)
    ax.set_aspect("equal")
    ax.axis("off")


def own_noise(ax, o, b):
    x, y = np.log(o.amp_corr ** 2), np.log(o.psi_corr)
    ax.scatter(np.exp(x), np.exp(y), s=34, c=[COLOR[baboon_system(c)] for c in o.index], edgecolor="white", lw=0.4,
               zorder=3)
    xs = np.linspace(x.min(), x.max(), 50)
    for slope, ls, col, lab in ((0, "-", MUTED, "constant own noise (0)"), (1, "--", MUTED, "grows with gain (1)"),
                                (b, "-", INK, f"clock genes ({b:.2f})")):
        ax.plot(np.exp(xs), np.exp(y.mean() + slope * (xs - x.mean())), color=col, ls=ls, lw=1.8 if col == INK else 1.0,
                label=lab, zorder=2 if col == INK else 1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([1, 3, 10, 20], ["1", "3", "10", "20"])
    ax.set_yticks([0.3, 1, 3], ["0.3", "1", "3"])
    ax.minorticks_off()
    ax.set_xlabel("squared gain, |a|²")
    ax.set_ylabel("own clock noise, ψ")
    ax.legend(loc="lower right", fontsize=8.5, frameon=False, handlelength=1.6)


def companions(ax, comp, clock):
    rng = np.random.default_rng(0)
    ax.scatter(comp, rng.uniform(-0.25, 0.25, len(comp)), s=14, color=COMP, zorder=2)
    ax.plot([clock.lo90, clock.hi90], [1, 1], color=INK, lw=1.8, zorder=2)
    ax.scatter([clock.value], [1], s=60, color=INK, zorder=3)
    ax.axvline(1, color=MUTED, lw=0.8, ls="--")
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_yticks([1, 0], ["clock genes", "rhythmic\noutput genes"])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.7, 1.6)
    ax.set_xlim(-0.2, 1.3)
    ax.set_xlabel("growth of own noise\nwith gain (slope)")


def scatter_hours(ax, o, slope):
    ax.scatter(o.amp_corr, o.scatter_corr_h, s=34, c=[COLOR[baboon_system(c)] for c in o.index], edgecolor="white",
               lw=0.4, zorder=3)
    x, y = np.log(o.amp_corr), np.log(o.scatter_corr_h)
    xs = np.linspace(x.min(), x.max(), 50)
    ax.plot(np.exp(xs), np.exp(y.mean() + slope * (xs - x.mean())), color=INK, lw=1.8, label=f"clock genes ({slope:.2f})")
    ax.plot(np.exp(xs), np.exp(y.mean() - (xs - x.mean())), color=MUTED, lw=1.0, label="constant own noise (-1)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([1, 2, 4], ["1", "2", "4"])
    ax.set_yticks([1, 2, 4], ["1", "2", "4"])
    ax.minorticks_off()
    ax.set_xlabel("gain, |a|")
    ax.set_ylabel("phase scatter around\nclock time [h]")
    ax.legend(loc="lower left", fontsize=8.5, frameon=False, handlelength=1.6)


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    o = pd.read_csv(SRC / "organs_14_genes.csv", index_col="organ")
    t = pd.read_csv(SRC / "tests.csv").set_index(["readout", "slope"])
    b = float(np.polyfit(np.log(o.amp_corr ** 2), np.log(o.psi_corr), 1)[0])
    s = float(np.polyfit(np.log(o.amp_corr), np.log(o.scatter_corr_h), 1)[0])
    assert abs(b - t.loc[("14 genes", "b_t corrected"), "value"]) < 1e-6
    comp = pd.read_csv(SRC / "a407/companions_unread.csv").query("used >= 15").b_t
    clock = pd.read_csv(SRC / "a407/tests_clock.csv").query("readout == '14 genes' and slope == 'b_t corrected'").iloc[0]
    lay = pf.Layout.slide("ABCD", kind="wide", col_ratios=[1.1, 1, 0.9, 1])
    schematic(lay.axes["A"], o)
    own_noise(lay.axes["B"], o, b)
    companions(lay.axes["C"], comp, clock)
    scatter_hours(lay.axes["D"], o, s)
    fig = lay.finalize()
    print(f"organs {len(o)}; b_t {b:.3f}; scatter slope {s:.3f}; companions {len(comp)}, q05/med/q95 "
          f"{comp.quantile(0.05):.3f} / {comp.median():.3f} / {comp.quantile(0.95):.3f}; at or below clock "
          f"{(comp <= clock.value).mean():.3f}; clock (baboon waveform) {clock.value:.3f} ({clock.lo90:.3f}-{clock.hi90:.3f})")
    print(pf.collisions(fig))
    pf.save(fig, OUT / "organs_timed")


if __name__ == "__main__":
    main()
