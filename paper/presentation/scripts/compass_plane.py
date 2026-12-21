"""Schematic (Figure 1 candidate, 2026-12-21): the compass as one host-referenced plane.

Replaces the hexagon of compasses around a separate shared-rhythm / own-noise plane (`compass_hallmarks.py`), where
only the magnitude moves (quieter, noisier, detached) lived on the centre plane and the phase moves needed their own
faces. Here every manifestation is a move in the same plane.

Geometry. Each compartment is read against the host (the clock state the person's anchor compartments share). In the
host's frame (north = the host's time):
- the compartment's shared state is a point z: angle = phase offset arg z (clockwise = peaks later, figure sign
  convention), distance from the centre = volume |z|;
- the persons scatter around z (one dot per person); the cloud's RMS radius r is the own noise relative to the host
  spread, r^2 = 2 psi / V;
- coupling c = |z|^2 V / (|z|^2 V + 2 psi) = |z|^2 / (|z|^2 + r^2) = cos^2(theta), where theta is the angle at the centre
  of the right triangle (needle |z|, cloud radius r drawn perpendicular to it). A point far out with a tight cloud
  couples closely; moving the point in (quieter) or widening the cloud (noisier) both lower coupling, by different
  routes. A narrower host spread V widens r: why groups are compared at a common spread (d*).
  The per-person scatter in the host frame is only approximately isotropic of radius sqrt(2 psi / V) (persons with a
  small host state scatter more); the panel is a scheme.

Panels:
- A. the reading: one compartment against the host, with phase, volume, spread of persons and the coupling angle.
- B-H. the manifestations, grey reference against blue condition: steady; amplitude (quieter, or louder); shifted;
  noisier; detached (the point falls to the centre while the clock genes still covary between persons); reordered
  (several compartments change their arrangement); unpatterned (no point to draw: the clock genes do not covary in the
  clock's phase relations, drawn as gene loadings on a ring, in order for the reference, scattered for the condition).
No text beyond short labels on the figure (skill rule, user 2026-12-21). Caption material, the examples per panel
(STORYLINE_2026-12-18.md and the user's decisions of 2026-12-21: "amplitude" merges quieter and louder; "dispersed" is
removed): steady, chronic disease, ageing, non-psoriatic lesions; amplitude (quieter), intensive care, tumour stroma;
shifted, psoriatic lesions; noisier, no lone case (A524 post hoc split, D: own variance rises with a shared-component
loss in oesophageal cancer cells, the other cancers with more own variance are unpatterned); detached, oesophageal
cancer cells; reordered, brain death; unpatterned, fetal heart, tissue lymphocytes, some cancer cells.

Status: schematic, no data; sizes are illustrative. Output: presentation/figures/compass_plane/compass_plane.{svg,png}.

    python scripts/compass_plane.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import paperfig as pf
from matplotlib.patches import Arc, Circle, FancyArrowPatch

OUT = Path(__file__).resolve().parents[1] / "figures" / "compass_plane"
REF, NEW, INK, MUTED = "#6E6E6E", "#1F77B4", "#222222", "#9A9A9A"
Z0, R0 = 0.95, 0.30               # reference volume |z| and cloud radius r (plane units)
N_PERSONS = 30
NOISE = np.random.default_rng(7).standard_normal((N_PERSONS, 2)) / np.sqrt(2)   # RMS radius 1, shared by panels


def xy(hours, length):
    """Point at `hours` clockwise from north (the host's time), at distance `length` from the centre."""
    a = 2 * np.pi * np.asarray(hours) / 24
    return length * np.sin(a), length * np.cos(a)


def plane(ax, lim=(-0.95, 0.95, -0.62, 1.42), host=True):
    ax.set_xlim(lim[0], lim[1])
    ax.set_ylim(lim[2], lim[3])
    ax.set_aspect("equal")
    ax.axis("off")
    if host:
        ax.annotate("", xy=(0, lim[3] - 0.02), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.6, ls=(0, (2, 2)), mutation_scale=6))
    ax.plot(0, 0, "o", ms=3, mfc="white", mec=INK, mew=0.7, zorder=6)


def state(ax, hours, length, r, color, persons=True, ring=True, needle=True, ls="-", zorder=3):
    """One compartment: needle to z, the cloud of persons and its RMS ring."""
    x, y = xy(hours, length)
    if persons:
        ax.scatter(x + r * NOISE[:, 0], y + r * NOISE[:, 1], s=2.2, color=color, alpha=0.55, lw=0, zorder=zorder)
    if ring:
        ax.add_patch(Circle((x, y), r, fill=False, ec=color, lw=0.7, ls=ls, alpha=0.9, zorder=zorder))
    if needle:
        ax.plot([0, x], [0, y], color=color, lw=1.6, solid_capstyle="round", ls=ls, zorder=zorder + 1)
    ax.plot(x, y, "o", ms=3, color=color, zorder=zorder + 2)
    return x, y


def move(ax, p, q, color=NEW, rad=0.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=6, color=color, lw=0.8,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=3, shrinkB=3, zorder=8))


def title(ax, text):
    ax.set_title(text, fontsize=7, fontweight="bold", color=INK, pad=1)


def key(ax):
    plane(ax, lim=(-0.45, 1.0, -0.12, 1.42))
    h = 2.0                                                    # reference drawn off north to show the angle
    x, y = state(ax, h, Z0, R0, REF)
    a_needle = 90 - 360 * h / 24                               # needle direction, degrees counter-clockwise from x
    # phase: arc from north to the needle
    ax.add_patch(Arc((0, 0), 0.40, 0.40, theta1=a_needle, theta2=90, color=INK, lw=0.6))
    ax.text(-0.04, 0.27, "phase", fontsize=6, color=INK, ha="right", va="center")
    # volume: along the needle, on its upper-left side
    m = 0.55 * Z0
    nx, ny = -np.sin(np.radians(a_needle)), np.cos(np.radians(a_needle))
    ax.text(m * np.cos(np.radians(a_needle)) + 0.07 * nx, m * np.sin(np.radians(a_needle)) + 0.07 * ny,
            "volume", fontsize=6, color=INK, ha="center", va="bottom", rotation=a_needle, rotation_mode="anchor")
    # cloud radius perpendicular to the needle, and the coupling angle
    ux, uy = x / Z0, y / Z0
    px, py = x + R0 * uy, y - R0 * ux
    ax.plot([x, px], [y, py], color=INK, lw=0.7)
    ax.plot([0, px], [0, py], color=INK, lw=0.6, ls=(0, (3, 2)))
    a_hyp = np.degrees(np.arctan2(py, px))
    ax.add_patch(Arc((0, 0), 0.80, 0.80, theta1=a_hyp, theta2=a_needle, color=INK, lw=0.6))
    am = np.radians((a_hyp + a_needle) / 2)
    ax.text(0.48 * np.cos(am), 0.48 * np.sin(am), "θ", fontsize=6.5, color=INK, ha="center", va="center")
    ax.text(px + 0.05, py - 0.04, "noise", fontsize=6, color=INK, ha="left", va="top")
    title(ax, "coupling = cos² θ")


def p_steady(ax):
    plane(ax, lim=(-0.95, 0.95, -0.12, 1.42))
    state(ax, 0, Z0, R0, REF)
    state(ax, 0, Z0, R0, NEW, persons=False, ls=(0, (2, 1.5)))
    title(ax, "steady")


def p_amplitude(ax):
    plane(ax, lim=(-0.95, 0.95, -0.12, 1.42))
    p = state(ax, 0, Z0, R0, REF)
    q = state(ax, 0, 0.45, R0, NEW)
    move(ax, (p[0] + 0.12, p[1]), (q[0] + 0.12, q[1]))
    ax.annotate("", xy=(0.42, 1.30), xytext=(0.42, Z0),
                arrowprops=dict(arrowstyle="-|>", color=NEW, lw=0.7, ls=(0, (2, 1.5)), mutation_scale=5))
    title(ax, "amplitude")


def p_shifted(ax):
    plane(ax, lim=(-0.8, 1.1, -0.12, 1.42))
    p = state(ax, 0, Z0, R0, REF)
    q = state(ax, 2.5, Z0, R0, NEW)
    move(ax, (p[0], p[1] + 0.06), (q[0], q[1] + 0.06), rad=-0.3)
    title(ax, "shifted")


def p_noisier(ax):
    plane(ax, lim=(-0.95, 0.95, -0.12, 1.52))
    state(ax, 0, Z0, R0, REF)
    state(ax, 0, Z0, 0.52, NEW)
    title(ax, "noisier")


def p_detached(ax):
    plane(ax, lim=(-0.95, 0.95, -0.62, 1.35))
    p = state(ax, 0, Z0, R0, REF)
    state(ax, 0, 0.0, 0.55, NEW, needle=False)
    move(ax, (p[0] + 0.12, p[1] - 0.05), (0.12, 0.08), rad=0.0)
    title(ax, "detached")


def p_reordered(ax):
    plane(ax, lim=(-0.95, 0.95, -0.35, 1.55), host=False)
    pairs = [(-3.0, 2.2, "s"), (0.0, 0.0, "o"), (3.0, -2.2, "^")]   # compartments 1 and 3 swap sides
    for h_ref, h_new, m in pairs:
        for h, c in ((h_ref, REF), (h_new, NEW)):
            x, y = xy(h, Z0)
            ax.plot([0, x], [0, y], color=c, lw=1.6, solid_capstyle="round", zorder=4)
            ax.plot(x, y, m, ms=4, color=c, zorder=6)
    move(ax, xy(-3.0, Z0 + 0.18), xy(2.2, Z0 + 0.18), rad=-0.30)
    move(ax, xy(3.0, Z0 + 0.18), xy(-2.2, Z0 + 0.18), rad=0.30)
    title(ax, "reordered")


def p_unpatterned(ax):
    plane(ax, lim=(-1.05, 1.05, -1.05, 1.05), host=False)
    ang = np.linspace(0, 2 * np.pi, 11)[:-1]
    xr, yr = 0.85 * np.sin(ang), 0.85 * np.cos(ang)
    ax.plot(np.r_[xr, xr[0]], np.r_[yr, yr[0]], color=REF, lw=0.7)
    ax.scatter(xr, yr, s=5, color=REF, zorder=3)
    rng = np.random.default_rng(3)
    xs, ys = rng.uniform(-0.55, 0.55, 10), rng.uniform(-0.55, 0.55, 10)
    ax.plot(np.r_[xs, xs[0]], np.r_[ys, ys[0]], color=NEW, lw=0.6, alpha=0.8)
    ax.scatter(xs, ys, s=5, color=NEW, zorder=4)
    title(ax, "unpatterned")


def legend(ax):
    ax.axis("off")
    T = ax.transAxes
    for i, (c, lab) in enumerate([(REF, "reference"), (NEW, "condition")]):
        y = 0.88 - 0.15 * i
        ax.plot([0.05, 0.22], [y, y], color=c, lw=1.6, transform=T)
        ax.plot(0.22, y, "o", ms=3, color=c, transform=T)
        ax.text(0.30, y, lab, fontsize=6, color=INK, va="center", transform=T)
    y = 0.58
    ax.scatter([0.10, 0.14, 0.18], [y + 0.01, y - 0.02, y + 0.02], s=2.2, color=REF, lw=0, transform=T)
    ax.text(0.30, y, "person", fontsize=6, color=INK, va="center", transform=T)
    y = 0.43
    ax.annotate("", xy=(0.24, y), xytext=(0.05, y), xycoords=T,
                arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.6, ls=(0, (2, 2)), mutation_scale=6))
    ax.text(0.30, y, "host time", fontsize=6, color=INK, va="center", transform=T)
    y = 0.28
    ax.plot(0.14, y, "o", ms=3, mfc="white", mec=INK, mew=0.7, transform=T)
    ax.text(0.30, y, "no shared\ntime", fontsize=6, color=INK, va="center", transform=T)


def main():
    pf.use_style("journal")
    lay = pf.Layout(["AABCDE", "AAFGHL"], width=pf.DOUBLE_COLUMN, row_heights=[38, 38], hgap=6)
    ax = lay.axes
    key(ax["A"])
    p_steady(ax["B"])
    p_amplitude(ax["C"])
    p_shifted(ax["D"])
    p_noisier(ax["E"])
    p_detached(ax["F"])
    p_reordered(ax["G"])
    p_unpatterned(ax["H"])
    legend(ax["L"])
    fig = lay.finalize(skip=("L",))
    print(pf.collisions(fig))
    OUT.mkdir(parents=True, exist_ok=True)
    pf.save(fig, OUT / "compass_plane")


if __name__ == "__main__":
    main()
