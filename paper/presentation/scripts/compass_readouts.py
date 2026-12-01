"""Schematic (method-to-results bridge slide): which output of clocksync reads which axis of the compass.

Written as plain SVG with the glyphs of `compass_hallmarks.py` (same compass, needle, fan and plane), so the bridge slide
and the manifestations slide look alike.
- Left: one compartment's compass, annotated. North is the body's time (the host); the needle's direction is the
  phase offset arg z, its length the relative amplitude |z| (volume); the fan is the compartment's spread across persons,
  set by its own noise psi relative to its volume. Each label names, in blue, the manifestations that readout carries:
  phase -> shifted, reordered (organ order is read from pairs of organ phases); volume -> quieter; own noise -> noisier,
  detached.
- Below it, the gate: is there a clock to read? (clock-gene coherence; a failure = unpatterned, uninformative about
  coupling, never "decoupled").
- Right: the coupling plane, shared rhythm |z|^2 V against own noise 2 psi, with lines of equal coupling
  c = |z|^2 V / (|z|^2 V + 2 psi) (METHOD 3b). The lines pass through the origin, so coupling falls towards the top left
  and a change in c alone does not say which magnitude moved.

Status: schematic, no data (2026-12-01). Positions are illustrative.
Output: presentation/figures/compass_scheme/compass_readouts.svg, and a .png preview when rsvg-convert is found.

    python scripts/compass_readouts.py
"""
import os
import shutil
import subprocess

import numpy as np

import compass_hallmarks as ch
from compass_hallmarks import INK, NEW, REF, TINT, arrow, line, marker, pol, text

W, H, TOP = 1360, 640, 55          # canvas width, bottom and top crop [px]
CX, CY, RC = 225, 300, 155          # annotated compass: centre and radius [px]
MU, LEN = 2.0, 0.8                  # its needle: phase [h, drawn clockwise] and length (fraction of the radius)
LX = 470                            # left edge of the label column
GX, GY, RG = 225, 565, 48           # gate glyph
PX0, PY0, PW = 900, 500, 360        # plane: left x, bottom y, side
LABEL, SUB, AXIS = 25, 21, 25       # font sizes [px]


def label(x, y, head, sub):
    """Readout name (ink) with the manifestations it carries (blue, italic) underneath."""
    return [text(x, y, head, LABEL, INK, "start"), text(x, y + 28, sub, SUB, NEW, "start", style="italic")]


def leader(x0, y0, x1, y1):
    return line(x0, y0, x1, y1, "#9A9A9A", 1.0)


def compass_panel():
    ch.R = RC
    s = ch.compass(CX, CY)
    s += [ch.fan(CX, CY, MU, LEN, ch.kappa(LEN), NEW, 0.2), ch.needle(CX, CY, MU, LEN, NEW, width=6)]
    # phase arc from north to the needle, with the north direction dotted
    r_arc = 0.93 * RC
    s.append(line(CX, CY, *pol(0, r_arc, CX, CY), "#9A9A9A", 1.2, extra='stroke-dasharray="3,4"'))
    a, b = pol(0.15, r_arc, CX, CY), pol(MU - 0.2, r_arc, CX, CY)
    s.append(f'<path d="M{a[0]:.1f},{a[1]:.1f} A{r_arc:.1f},{r_arc:.1f} 0 0 1 {b[0]:.1f},{b[1]:.1f}" fill="none" '
             f'stroke="{INK}" stroke-width="1.6" marker-end="url(#arrowink)"/>')
    s.append(ch.pivot(CX, CY))
    s.append(text(CX, CY - RC - 34, "body's time", LABEL, INK))
    # labels and leaders
    arc_mid = pol(MU / 2, r_arc + 4, CX, CY)
    tip_mid = pol(MU, 0.62 * LEN * RC, CX, CY)
    fan_edge = pol(MU + 1.05, 0.5 * LEN * RC, CX, CY)
    rows = [(150, "phase  arg z", "shifted, reordered", arc_mid),
            (265, "volume  |z|", "quieter", tip_mid),
            (380, "spread across persons", "own noise ψ: noisier, detached", fan_edge)]
    for y, head, sub, (px, py) in rows:
        s.append(leader(px, py, LX - 10, y - 8))
        s += label(LX, y, head, sub)
    ch.R = 110
    return s


def gate_panel():
    ch.R = RG
    s = ch.c_unpatterned(GX, GY)
    ch.R = 110
    s += label(LX, GY - 6, "a clock to read?", "no: unpatterned")
    s.append(leader(GX + RG + 8, GY - 14, LX - 10, GY - 14))
    return s


def plane_panel():
    x0, y0, w = PX0, PY0, PW
    to = lambda u, v: (x0 + u * w, y0 - v * w)  # noqa: E731
    s = [f'<rect x="{x0 - 70:.1f}" y="{y0 - w - 70:.1f}" width="{w + 120:.1f}" height="{w + 148:.1f}" rx="24" '
         f'fill="{TINT}"/>']
    for c in (0.75, 0.5, 0.25):  # equal coupling: own = shared (1 - c) / c
        slope = (1 - c) / c
        u, v = (0.95, 0.95 * slope) if slope <= 1 else (0.95 / slope, 0.95)
        s.append(line(*to(0, 0), *to(u, v), "#9A9A9A", 1.2, extra='stroke-dasharray="6,5"'))
        dx, anc = (8, "start") if slope <= 1 else (0, "middle")
        dy = 8 if slope <= 1 else -10
        xx, yy = to(u, v)
        s.append(text(xx + dx, yy + dy, f"c {c:g}", SUB, "#6E6E6E", anc))
    s += [arrow(*to(0, 0), *to(1.03, 0), INK, "arrowink", 2), arrow(*to(0, 0), *to(0, 1.03), INK, "arrowink", 2)]
    h = to(0.74, 0.16)
    s.append(f'<circle cx="{h[0]:.1f}" cy="{h[1]:.1f}" r="8" fill="{REF}"/>')
    s.append(text(h[0], h[1] + 34, "reference", SUB, REF))
    s.append(text(*to(0.5, -0.13), "shared rhythm  |z|²V", AXIS))
    s.append(text(x0 - 22, y0 - w / 2, "own noise  2ψ", AXIS, rotate=-90))
    s.append(text(*to(0.5, 1.1), "coupling c = |z|²V / (|z|²V + 2ψ)", SUB, INK))
    return s


def build():
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H - TOP}" viewBox="0 {TOP} {W} {H - TOP}">',
         f'<defs>{marker("arrow", NEW)}{marker("arrowink", INK)}</defs>',
         f'<rect y="{TOP}" width="{W}" height="{H - TOP}" fill="white"/>']
    s += plane_panel() + compass_panel() + gate_panel()
    s.append("</svg>")
    return "\n".join(s)


def main():
    ch.OUT.mkdir(parents=True, exist_ok=True)
    svg = ch.OUT / "compass_readouts.svg"
    svg.write_text(build())
    rsvg = os.environ.get("RSVG") or shutil.which("rsvg-convert")
    if rsvg:
        subprocess.run([rsvg, "-z", "1.2", "-o", str(svg.with_suffix(".png")), str(svg)], check=True)
    print(svg)


if __name__ == "__main__":
    main()
