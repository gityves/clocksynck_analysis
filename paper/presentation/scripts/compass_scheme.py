"""Schematic (introduction / Figure 1 candidate): the compass of internal circadian order.

One gate and four axes, drawn on the clock plane. On a clock face, angle = time (later peaks clockwise, as the other
faces) and radius = volume. The black ray is the body's time, which every compartment is read against.
- a. How to read the plane: organs share the body's time at different volumes.
- b. Pattern, the gate ("is there a clock to read?"): across persons, the clock genes covary in the clock's phase
  relations. Each gene sits at its peak phase; joined in phase order they close a ring. Without a clock-shaped pattern
  they tangle, and nothing further is read (a failed gate is uninformative, never "decoupled").
- c. Coupling: one dot per person, the compartment's state read against that person's body's time. Coupling is how
  tight the cloud is relative to its distance from the centre: c = |z|^2 V / (|z|^2 V + 2 psi). Two arrows split it:
  drive (distance from the centre, z2) and own noise (width of the cloud, psi); METHOD 3b.
- d. Volume: the same time, quieter (relative amplitude |z|, one mean point).
- e. Phase: the same volume, at another time (offset arg z). Only this axis is "internal desynchrony".
- f. Single cells: cells of one tissue spread in phase, so the tissue mean shortens. Not measured at the pseudobulk
  (bounded, A408).

In every panel, grey is the healthy reference and blue is the changed state. The dashed line separates the gate from
the axes. The axes are not stages: cancer cells keep the pattern but lose coupling (ledger 5.3).

Variants:
- `compass_scheme`: clean.
- `compass_scheme_examples`: with one example line per panel, for discussion. Each example is a row of the claims
  ledger (`docs/PAPER_BUILD_2026-11-30.md`, part A2): pattern: lymphocytes 2.2, before birth 6.1; coupling: intensive
  care drive 3.3, cancer cells 5.3, obesity lean 4.3 (not a registered loss); volume: intensive care 4.1, tumour stroma
  5.1; phase: psoriatic lesions 4.5, brain death order 4.2 (R, origin E).

Status: schematic, no data (2026-12-01; user framing "compass"). Positions are illustrative; random clouds use a fixed
seed. Output: presentation/figures/compass_scheme/compass_scheme{,_examples}.{svg,png} (wide slide).

    python scripts/compass_scheme.py
"""
from pathlib import Path

import numpy as np
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch

import paperfig as pf

OUT = Path(__file__).resolve().parents[1] / "figures" / "compass_scheme"
REF, NEW, INK, MUTED = "#6E6E6E", sns.color_palette().as_hex()[0], "#222222", "#9A9A9A"
BODY = 2.0  # body's time on the face [h]

PANELS = [  # key, title, example (discussion variant only)
    ("a", "clock plane", "organs share one time\nat different volumes"),
    ("b", "pattern", "absent in lymphocytes;\npresent before birth"),
    ("c", "coupling", "intensive care (drive);\ncancer cells; obesity (lean)"),
    ("d", "volume", "intensive care,\ntumour stroma"),
    ("e", "phase", "psoriatic lesions;\nbrain death (order)"),
    ("f", "single cells", "not measured\n(bounded)"),
]


def xy(h, r, c=(0.0, 0.0)):
    """Clock-face coordinates: hour h clockwise from the top, radius r, centre c."""
    a = 2 * np.pi * np.asarray(h) / 24
    return c[0] + np.asarray(r) * np.sin(a), c[1] + np.asarray(r) * np.cos(a)


def frame(ax):
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-1.25, 1.25)
    ax.set_aspect("equal")
    ax.axis("off")


def face(ax, body=True, c=(0.0, 0.0), s=1.0):
    """Faint circle of radius s at c, hour ticks at 0 / 6 / 12 / 18, and the body's time ray."""
    t = np.linspace(0, 24, 200)
    ax.plot(*xy(t, s, c), color="#D0D0D0", lw=0.6, zorder=0)
    for h in (0, 6, 12, 18):
        ax.plot(*xy([h, h], [0.95 * s, 1.05 * s], c), color="#B0B0B0", lw=0.6)
    if body:
        ax.annotate("", xy=xy(BODY, s, c), xytext=c,
                    arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9, shrinkA=0, shrinkB=0))
    frame(ax)


def dot(ax, h, r, color, size=28, **kw):
    ax.scatter(*xy(h, r), s=size, color=color, zorder=3, linewidths=0, **kw)


def arc_arrow(ax, h0, h1, r, color):
    p = FancyArrowPatch(xy(h0, r), xy(h1, r), connectionstyle=f"arc3,rad={-0.25 * np.sign(h1 - h0)}",
                        arrowstyle="-|>", mutation_scale=7, color=color, lw=0.8)
    ax.add_patch(p)


def note(ax, x, y, s, color=MUTED, **kw):
    ax.text(x, y, s, ha="center", va="center", fontsize=6, color=color, **kw)


def panel_plane(ax, rng):
    face(ax)
    for h, r in [(1.7, 0.45), (2.2, 0.7), (1.9, 0.92)]:
        dot(ax, h, r, REF)
    note(ax, *xy(BODY + 0.4, 1.17), "body's time", color=INK)
    arc_arrow(ax, 6.5, 9.5, 1.0, MUTED)
    note(ax, *xy(8.0, 1.2), "time", color=REF)
    ax.annotate("", xy=xy(18, 0.9), xytext=xy(18, 0.15), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8))
    ax.text(*xy(18.6, 0.55), "volume", ha="center", va="bottom", fontsize=6, color=REF)


def panel_pattern(ax, rng):
    """Two small faces without the body's ray: genes at their peak phase (ring) vs no clock shape (tangle)."""
    frame(ax)
    s = 0.5
    genes = np.arange(10) * 2.4 + rng.uniform(-0.4, 0.4, 10)
    for cx, kind in ((-0.6, "ring"), (0.6, "tangle")):
        c = (cx, 0.0)
        face(ax, body=False, c=c, s=s)
        if kind == "ring":
            x, y = xy(genes, 0.8 * s, c)
            col, lab = REF, "clock\nto read"
        else:
            x, y = xy(rng.uniform(0, 24, genes.size), rng.uniform(0.15, 0.9, genes.size) * s, c)
            col, lab = NEW, "nothing\nto read"
        ax.plot(np.r_[x, x[0]], np.r_[y, y[0]], color=col, lw=0.7)
        ax.scatter(x, y, s=8, color=col, zorder=3, linewidths=0)
        note(ax, cx, -0.8, lab, color=col)


def panel_coupling(ax, rng):
    """Clouds of persons; arrows: drive (centre's distance) and own noise (cloud width)."""
    face(ax)
    r0, wide = 0.55, 0.26
    cx, cy = xy(BODY, r0)
    for sd, col, n in ((0.04, REF, 25), (wide / 2, NEW, 25)):
        ax.scatter(cx + rng.normal(0, sd, n), cy + rng.normal(0, sd, n), s=7, color=col, alpha=0.85, linewidths=0,
                   zorder=3 if col == REF else 2)
    ax.add_patch(Circle((cx, cy), wide, fill=False, ec=NEW, lw=0.6, ls=(0, (2, 2))))
    # drive: the body's ray up to the cloud (its distance from the centre)
    note(ax, *xy(BODY - 3.2, 0.3), "drive", color=INK, rotation=90 - 360 * BODY / 24)
    # own noise: radius of the cloud, perpendicular to the ray
    ex, ey = xy(BODY + 6, wide, (cx, cy))
    ax.annotate("", xy=(ex, ey), xytext=(cx, cy),
                arrowprops=dict(arrowstyle="-|>", color=NEW, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=6))
    note(ax, *xy(BODY + 6, wide + 0.3, (cx, cy)), "own\nnoise", color=NEW)
    note(ax, 0, -0.6, "one dot per person", color=MUTED)


def panel_volume(ax, rng):
    face(ax)
    dot(ax, BODY, 0.85, REF)
    dot(ax, BODY, 0.42, NEW)
    off = 0.6
    ax.annotate("", xy=xy(BODY + off, 0.45), xytext=xy(BODY + off, 0.82),
                arrowprops=dict(arrowstyle="-|>", color=NEW, lw=0.8))


def panel_phase(ax, rng):
    face(ax)
    dot(ax, BODY, 0.75, REF)
    dot(ax, BODY + 3.5, 0.75, NEW)
    arc_arrow(ax, BODY + 0.6, BODY + 3.0, 0.75, NEW)


def panel_cells(ax, rng):
    face(ax, body=False)
    for sd, col, n in ((0.6, REF, 30), (4.0, NEW, 30)):
        h = BODY + rng.normal(0, sd, n)
        ax.scatter(*xy(h, 0.9), s=6, color=col, alpha=0.8, linewidths=0)
        z = np.mean(np.exp(1j * 2 * np.pi * h / 24)) * 0.9
        ax.annotate("", xy=(z.imag, z.real), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, shrinkA=0, shrinkB=0))
    note(ax, *xy(7.5, 0.4), "tissue\nmean", color=MUTED)


DRAW = dict(a=panel_plane, b=panel_pattern, c=panel_coupling, d=panel_volume, e=panel_phase, f=panel_cells)


def draw(examples):
    rng = np.random.default_rng(3)
    lay = pf.Layout.slide(["abcdef"], kind="wide", height=80)
    for key, title, example in PANELS:
        ax = lay.axes[key]
        DRAW[key](ax, rng)
        ax.set_title(title, fontsize=8, color=INK)
        if examples:
            ax.text(0.5, 0.02, example, transform=ax.transAxes, ha="center", va="top", fontsize=5.5, color=REF)
    fig = lay.finalize()
    # dashed divider between the gate (a, b) and the axes (c-f)
    xb, xc = lay.axes["b"].get_position().x1, lay.axes["c"].get_position().x0
    pos = lay.axes["c"].get_position()
    fig.add_artist(Line2D([(xb + xc) / 2] * 2, [pos.y0 + 0.05, pos.y1], color="#C8C8C8", lw=0.6, ls=(0, (3, 3))))
    fig.legend([Line2D([], [], marker="o", ls="", color=REF), Line2D([], [], marker="o", ls="", color=NEW),
                Line2D([], [], color=INK, lw=0.9)],
               ["healthy reference", "changed", "body's time"], loc="lower center", ncol=3, frameon=False,
               fontsize=6, bbox_to_anchor=(0.5, 0.0))
    return fig


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    for name, examples in (("compass_scheme", False), ("compass_scheme_examples", True)):
        fig = draw(examples)
        print(name, pf.collisions(fig))
        pf.save(fig, OUT / name)


if __name__ == "__main__":
    main()
