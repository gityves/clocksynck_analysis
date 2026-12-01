"""Schematic (introduction / Figure 1 candidate): the compass of internal circadian order.

The compass has six panels, each drawn on the clock plane. On a clock face, angle = time (later peaks clockwise, as the
other faces) and radius = volume. The black ray is the body's time, which every compartment is read against.
- a. How to read the plane: organs share the body's time at different volumes.
- b. Pattern: across persons, the clock genes covary in the clock's phase relations. Genes sit at their peak phase and
  are joined in phase order. A clock-shaped pattern gives a ring; without one, a tangle.
- c. Coupling: how closely a compartment follows the body's time across persons. A tight cloud means high coupling; a
  wide cloud means low coupling (less drive or more own noise).
- d. Volume: the same time, quieter.
- e. Phase: the same volume, at another time. Only this axis is "internal desynchrony" in the PI's sense.
- f. Single cells: cells of one tissue spread in phase, so the tissue mean shortens. Not measured at the pseudobulk.

In every panel, grey is the healthy reference and blue is the changed state. The examples under each panel come from
the claims ledger (`docs/PAPER_BUILD_2026-11-30.md`) and are for discussion only.

Status: schematic, no data (2026-12-01; user framing "compass"). Positions are illustrative and the random clouds use
a fixed seed.
Output: presentation/figures/compass_scheme/compass_scheme.{svg,png} (wide slide).

    python scripts/compass_scheme.py
"""
from pathlib import Path

import numpy as np
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

import paperfig as pf

OUT = Path(__file__).resolve().parents[1] / "figures" / "compass_scheme"
REF, NEW, INK = "#6E6E6E", sns.color_palette().as_hex()[0], "#222222"
BODY = 2.0  # body's time on the face [h]
RNG = np.random.default_rng(3)

PANELS = [  # key, title, examples (discussion only)
    ("a", "clock plane", "organs share one time\nat different volumes"),
    ("b", "pattern", "absent in lymphocytes;\npresent before birth"),
    ("c", "coupling", "intensive care (drive);\ncancer cells; obesity?"),
    ("d", "volume", "intensive care,\ntumour stroma"),
    ("e", "phase", "psoriatic lesions;\nbrain death (order)"),
    ("f", "single cells", "not measured\n(bounded)"),
]


def xy(h, r):
    """Clock-face coordinates: hour h clockwise from the top, radius r."""
    a = 2 * np.pi * np.asarray(h) / 24
    return np.asarray(r) * np.sin(a), np.asarray(r) * np.cos(a)


def face(ax, body=True):
    """Faint unit circle, hour ticks at 0 / 6 / 12 / 18, and the body's time ray."""
    t = np.linspace(0, 24, 200)
    ax.plot(*xy(t, 1.0), color="#D0D0D0", lw=0.6, zorder=0)
    for h in (0, 6, 12, 18):
        ax.plot(*xy([h, h], [0.95, 1.05]), color="#B0B0B0", lw=0.6)
    if body:
        ax.annotate("", xy=xy(BODY, 1.0), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9, shrinkA=0, shrinkB=0))
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.25, 1.25)
    ax.set_aspect("equal")
    ax.axis("off")


def dot(ax, h, r, color, size=28, **kw):
    ax.scatter(*xy(h, r), s=size, color=color, zorder=3, linewidths=0, **kw)


def arc_arrow(ax, h0, h1, r, color):
    p = FancyArrowPatch(xy(h0, r), xy(h1, r), connectionstyle=f"arc3,rad={-0.25 * np.sign(h1 - h0)}",
                        arrowstyle="-|>", mutation_scale=7, color=color, lw=0.8)
    ax.add_patch(p)


def panel_plane(ax):
    face(ax)
    for h, r in [(1.7, 0.45), (2.2, 0.7), (1.9, 0.92)]:
        dot(ax, h, r, REF)
    ax.text(*xy(BODY + 0.4, 1.17), "body's time", ha="center", va="center", fontsize=6, color=INK)
    arc_arrow(ax, 6.5, 9.5, 1.0, "#9A9A9A")
    ax.text(*xy(8.0, 1.2), "time", ha="center", va="center", fontsize=6, color="#6E6E6E")
    ax.annotate("", xy=xy(18, 0.9), xytext=xy(18, 0.15),
                arrowprops=dict(arrowstyle="-|>", color="#9A9A9A", lw=0.8))
    ax.text(*xy(18.6, 0.55), "volume", ha="center", va="bottom", fontsize=6, color="#6E6E6E")


def panel_pattern(ax):
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.25, 1.25)
    ax.set_aspect("equal")
    ax.axis("off")
    genes = np.arange(12) * 2 + RNG.uniform(-0.5, 0.5, 12)
    rr = 0.42
    for cx, kind in ((-0.55, "ring"), (0.55, "tangle")):
        if kind == "ring":
            x, y = xy(genes, rr)
            col = REF
        else:
            x, y = RNG.uniform(-rr, rr, genes.size), RNG.uniform(-rr, rr, genes.size)
            col = NEW
        x, y = np.r_[x, x[0]] + cx, np.r_[y, y[0]]
        ax.plot(x, y, color=col, lw=0.7)
        ax.scatter(x[:-1], y[:-1], s=8, color=col, zorder=3, linewidths=0)


def panel_coupling(ax):
    face(ax)
    for sd_h, sd_r, col, n in ((0.5, 0.04, REF, 25), (1.8, 0.10, NEW, 25)):
        h = BODY + RNG.normal(0, sd_h, n)
        r = 0.7 + RNG.normal(0, sd_r, n)
        ax.scatter(*xy(h, r), s=7, color=col, alpha=0.85, linewidths=0, zorder=3 if col == REF else 2)


def panel_volume(ax):
    face(ax)
    dot(ax, BODY, 0.85, REF)
    dot(ax, BODY, 0.42, NEW)
    off = 0.6
    ax.annotate("", xy=xy(BODY + off, 0.45), xytext=xy(BODY + off, 0.82),
                arrowprops=dict(arrowstyle="-|>", color=NEW, lw=0.8))


def panel_phase(ax):
    face(ax)
    dot(ax, BODY, 0.75, REF)
    dot(ax, BODY + 3.5, 0.75, NEW)
    arc_arrow(ax, BODY + 0.6, BODY + 3.0, 0.75, NEW)


def panel_cells(ax):
    face(ax, body=False)
    for sd, col, n in ((0.6, REF, 30), (4.0, NEW, 30)):
        h = BODY + RNG.normal(0, sd, n)
        ax.scatter(*xy(h, 0.9), s=6, color=col, alpha=0.8, linewidths=0)
        z = np.mean(np.exp(1j * 2 * np.pi * h / 24)) * 0.9
        ax.annotate("", xy=(z.imag, z.real), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, shrinkA=0, shrinkB=0))


DRAW = dict(a=panel_plane, b=panel_pattern, c=panel_coupling, d=panel_volume, e=panel_phase, f=panel_cells)


def main():
    pf.use_style("slide")
    lay = pf.Layout.slide(["abcdef"], kind="wide", height=80)
    for key, title, examples in PANELS:
        ax = lay.axes[key]
        DRAW[key](ax)
        ax.set_title(title, fontsize=8, color=INK)
        ax.text(0.5, 0.02, examples, transform=ax.transAxes, ha="center", va="top", fontsize=5.5, color="#6E6E6E")
    lay.axes["f"].patch.set_alpha(0)
    fig = lay.finalize()
    fig.legend([Line2D([], [], marker="o", ls="", color=REF), Line2D([], [], marker="o", ls="", color=NEW),
                Line2D([], [], color=INK, lw=0.9)],
               ["healthy reference", "changed", "body's time"], loc="lower center", ncol=3, frameon=False,
               fontsize=6, bbox_to_anchor=(0.5, 0.0))
    print(pf.collisions(fig))
    OUT.mkdir(parents=True, exist_ok=True)
    pf.save(fig, OUT / "compass_scheme")


if __name__ == "__main__":
    main()
