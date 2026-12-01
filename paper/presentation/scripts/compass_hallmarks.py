"""Schematic (Figure 1 candidate): the ways internal desynchrony manifests, grouped by what the method reads.

Written as plain SVG (no matplotlib) so the glyphs are exact geometry. A concept scheme, laid out for reading rather
than as a strict grouping (user, 2026-12-01):
- Centre: the coupling plane, shared rhythm (|z|^2 V, the variance aligned with the body's time) against own noise
  (2 psi). The x axis is named for what is measured, not "drive" (user, 2026-12-01): a volume loss is a drive loss
  only when own noise stays (fingerprint kappa about 0; METHOD 3b), shown in intensive care (A2 3.3, C, 14 genes; core
  loop not decided) and across baboon organs (3.2, C), not in mouse conflicting feeding (A415, kappa 0.50) and not
  decomposed for tumour stroma. The horizontal "quieter" arrow is the drive case;
  coupling c = |z|^2 V / (|z|^2 V + 2 psi) falls towards the top left (METHOD 3b).
- A hexagon of six compasses around it, at clock positions. The four coupling ones sit where their move on the plane
  points from the reference point (bottom right):
  - 5 o'clock, steady (at the reference): unchanged within the detection bounds;
  - 9 o'clock, quieter: shared rhythm falls, own noise unchanged (short, wider fan; the drive case);
  - 1 o'clock, noisier: own noise rises, shared rhythm unchanged (long, wide fan);
  - 11 o'clock, detached: no shared rhythm, loud on its own (full ring, no needle).
  The two phase ones fill the other slots; their position has no meaning on the plane, so the coupling
  compasses share the plane's tinted backdrop on their faces and these two stay white (the plane holds magnitudes;
  phase is read on the compass faces):
  - 3 o'clock, shifted: the needle turns away from north (offset);
  - 7 o'clock, reordered: two organs' needles move in opposite directions and the order changes (organ order; not
    local).
- Top left, the entry question: unpatterned, the clock genes do not covary in the clock's phase order (the gate
  fails). A result of the method but a precondition, not a move against the body's time: dashed bezel, no north mark,
  outside the hexagon. A failed gate is uninformative about coupling, never "decoupled".
The single-cell axis (cells of one tissue spreading in phase; bounded, A408) is left to the text.

Glyph: north is the body's time; the bold needle is the compartment's shared state (direction = phase arg z, length =
volume |z|); the fan is its spread across persons, a von Mises petal r(theta) = L exp(kappa (cos(theta - mu) - 1))
with kappa = KAPPA0 (L / L0)^2 / noise, so a drive loss at fixed own noise also widens the fan. A compartment with no
drive but its own amplitude is a full ring (kappa = 0).
Grey is the reference (healthy tissue, or the structural cells of the same organ for lymphocytes), blue the condition.

Examples (variant `_examples`), each a row of the claims ledger (`docs/PAPER_BUILD_2026-11-30.md`; class in brackets):
quieter: intensive care, drive 1.9-fold lower with own noise unchanged (A2 3.3, C; 4.1, R), tumour stroma (5.1, C);
detached: cancer cells, z2 0.000-0.064 against matched 0.11-0.26 and psi 1.7-6.9 times their fibroblasts in four
cancers (part B T32, D), coherence C 0.432 (5.3, R), lung adenocarcinoma the exception (E), head and neck and cervical
cancer not fitting (T32), the loss not clock-specific (5.0, A453); noisier: no example; the obesity
coupling lean (4.3) is not split into shared rhythm and own noise, so it is not drawn ("not seen at our limits"; D6 applied
2026-12-01); detached is labelled as a general loss of the shared state, clock included (5.0, A453; D6);
shifted: psoriatic lesions (4.5, R); reordered: brain death (4.2, R, origin E); unpatterned: the fetal heart (A243, half the adult
size excluded; the adrenal, lung and liver pass, 6.1 / 6.2) and lymphocytes (2.2), states with no clock to read, not
losses; steady: chronic disease, 7 conditions (T2D, obesity, hypertension, ischaemic heart disease, COPD,
depression, smoking: coupling, A233; volume loss > 10 % excluded in five, A382), ageing, lesions outside skin (4.3 C / R,
4.4 C, 4.6 C; user 2026-12-01: steady is the commonest outcome of disease).

Status: schematic, no data (2026-12-01; user framing: internal desynchrony manifests in several ways, the phase shift
of mouse work being one of them; PI to confirm the wording). Sizes are illustrative and contradict no ledger row.
Output: presentation/figures/compass_scheme/compass_hallmarks{,_examples,_examples_wide}.svg (wide: slide width, larger
example labels, for the synthesis slide), and a .png preview when rsvg-convert is
found (on PATH or in $RSVG; ImageMagick's internal renderer ignores opacity, so it is not used).

    python scripts/compass_hallmarks.py
"""
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "figures" / "compass_scheme"
REF, NEW, INK, MUTED, RING = "#6E6E6E", "#1F77B4", "#222222", "#9A9A9A", "#C8C8C8"
FONT = "Helvetica, Arial, sans-serif"
W = 1200                          # canvas width [px]; about 180 mm wide on an A4 page, so 1 px is about 0.15 mm
CX, CY = 600, 595                 # centre of the coupling plane and of the hexagon
R, PLANE, HEX = 110, 290, 430     # compass radius, plane side, hexagon radius [px]
R_GATE = 75                       # radius of the entry-question compass [px]
L0, KAPPA0 = 0.8, 9.0             # reference needle length (fraction of R) and fan concentration
TINT = "#EEF3F8"                  # backdrop of the coupling plane, shared by the coupling compasses' faces
FACE = "white"                    # compass face fill (set per compass in build)


def pol(h, r, cx, cy):
    """Hour h clockwise from north, radius r [px], around (cx, cy)."""
    a = 2 * np.pi * np.asarray(h) / 24
    return cx + r * np.sin(a), cy - r * np.cos(a)


def path(xs, ys, close=True):
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in zip(xs, ys))
    return d + (" Z" if close else "")


def line(x0, y0, x1, y1, color, width=1.0, opacity=1.0, extra=""):
    return f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="{color}" stroke-width="{width}" ' \
           f'stroke-opacity="{opacity}" stroke-linecap="round" {extra}/>'


def text(x, y, s, size=11, color=INK, anchor="middle", weight="normal", style="normal", rotate=None):
    rot = f' transform="rotate({rotate} {x:.1f} {y:.1f})"' if rotate is not None else ""
    out = []
    for i, ln in enumerate(s.split("\n")):
        out.append(f'<text x="{x:.1f}" y="{y + i * size * 1.25:.1f}" font-family="{FONT}" font-size="{size}" '
                   f'fill="{color}" text-anchor="{anchor}" font-weight="{weight}" font-style="{style}"{rot}>{ln}</text>')
    return "\n".join(out)


def kappa(length, noise=1.0):
    return KAPPA0 * (length / L0) ** 2 / noise


def fan(cx, cy, mu, length, k, color, opacity=0.2, dashed=False):
    """Von Mises petal: the compartment's spread across persons around its shared state."""
    t = np.linspace(0, 24, 361)
    r = length * R * np.exp(k * (np.cos(2 * np.pi * (t - mu) / 24) - 1))
    if dashed:
        return f'<path d="{path(*pol(t, r, cx, cy))}" fill="none" stroke="{color}" stroke-width="1.3" ' \
               f'stroke-dasharray="4,3"/>'
    return f'<path d="{path(*pol(t, r, cx, cy))}" fill="{color}" fill-opacity="{opacity}" stroke="{color}" ' \
           f'stroke-opacity="0.5" stroke-width="0.8"/>'


def needle(cx, cy, mu, length, color, width=4.5, opacity=1.0):
    """Bold compass needle (the shared state): a slim diamond from the pivot to the tip."""
    tip = pol(mu, length * R, cx, cy)
    mid = length * R * 0.22
    dh = 24 * np.degrees(np.arctan(width / mid)) / 360
    left, right = pol(mu - dh, np.hypot(mid, width), cx, cy), pol(mu + dh, np.hypot(mid, width), cx, cy)
    xs, ys = [cx, left[0], tip[0], right[0]], [cy, left[1], tip[1], right[1]]
    return f'<path d="{path(xs, ys)}" fill="{color}" fill-opacity="{opacity}"/>'


def compass(cx, cy, muted=False, north=True, dashed=False):
    """Bezel, ticks every 3 h and the north mark (the body's time)."""
    ring = "#DDDDDD" if muted else RING
    dash = ' stroke-dasharray="6,4"' if dashed else ""
    s = [f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R}" fill="{FACE}" stroke="{ring}" stroke-width="1.4"{dash}/>']
    if not dashed:
        s.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R + 4}" fill="none" stroke="{ring}" stroke-width="0.6"/>')
    for h in np.arange(0, 24, 3):
        (x0, y0), (x1, y1) = pol(h, R - (6 if h % 6 == 0 else 3.5), cx, cy), pol(h, R, cx, cy)
        s.append(line(x0, y0, x1, y1, ring))
    n = MUTED if muted else INK
    if north:
        k = R / 60
        s.append(f'<path d="M{cx - 4.5 * k:.1f},{cy - R - 6 * k:.1f} L{cx + 4.5 * k:.1f},{cy - R - 6 * k:.1f} '
                 f'L{cx:.1f},{cy - R + 2 * k:.1f} Z" fill="{n}"/>')
    return s


def pivot(cx, cy):
    return f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.6" fill="white" stroke="{INK}" stroke-width="1"/>'


def state(cx, cy, mu, length, color, noise=1.0, opacity=0.2):
    return [fan(cx, cy, mu, length, kappa(length, noise), color, opacity), needle(cx, cy, mu, length, color)]


def reference(cx, cy, mu=0.0):
    return [fan(cx, cy, mu, L0, kappa(L0), REF, 0.12), needle(cx, cy, mu, L0, REF, opacity=0.55)]


def arrow(x0, y0, x1, y1, color, marker="arrow", width=1.4):
    return line(x0, y0, x1, y1, color, width, extra=f'marker-end="url(#{marker})"')


# ---- ring compasses ----------------------------------------------------------------------------------------------

def c_quieter(cx, cy):
    return compass(cx, cy) + reference(cx, cy) + state(cx, cy, 0.0, 0.38, NEW) + [pivot(cx, cy)]


def c_detached(cx, cy):
    return compass(cx, cy) + reference(cx, cy) + [fan(cx, cy, 0.0, 0.62, 0.0, NEW, 0.18), pivot(cx, cy)]


def c_noisier(cx, cy):
    return compass(cx, cy) + reference(cx, cy) + state(cx, cy, 0.0, L0, NEW, noise=7.0) + [pivot(cx, cy)]


def c_shifted(cx, cy):
    return compass(cx, cy) + reference(cx, cy) + state(cx, cy, 3.5, L0, NEW) + [pivot(cx, cy)]


def c_reordered(cx, cy):
    """Three organs: reference order clockwise; condition: two organs move in opposite directions, past the third, so
    the order changes (brain death, ledger 4.2; which organs moved is not resolved there, so the two arrows are
    illustrative)."""
    s = compass(cx, cy)
    organs = [(-2.5, 1.3, 0.92), (0.0, 0.0, 0.7), (2.5, -1.3, 0.5)]  # reference h, condition h, length (movers: longest, shortest)
    for h, _, ln in organs:
        s.append(needle(cx, cy, h, ln, REF, width=3.2, opacity=0.7))
    for h, h_new, ln in organs:
        if h_new != h:
            s.append(needle(cx, cy, h_new, ln, NEW, width=3.2))
            rr = ln * R + 7 if ln < 0.8 else ln * R - 16  # long needles: arrow inside the tip, off the bezel
            sgn = np.sign(h_new - h)
            a, b = pol(h + 0.5 * sgn, rr, cx, cy), pol(h_new - 0.4 * sgn, rr, cx, cy)
            s.append(f'<path d="M{a[0]:.1f},{a[1]:.1f} A{rr:.1f},{rr:.1f} 0 0 {int(sgn > 0)} {b[0]:.1f},{b[1]:.1f}" '
                     f'fill="none" '
                     f'stroke="{NEW}" stroke-width="1.3" marker-end="url(#arrow)"/>')
    return s + [pivot(cx, cy)]


def c_unpatterned(cx, cy):
    """Reference: clock genes in the clock's phase order close a ring. Changed: no order, a tangle."""
    rng = np.random.default_rng(5)
    s = compass(cx, cy, north=False, dashed=True)
    genes = np.arange(10) * 2.4 + rng.uniform(-0.4, 0.4, 10)
    xs, ys = pol(genes, 0.72 * R, cx, cy)
    s.append(f'<path d="{path(xs, ys)}" fill="none" stroke="{REF}" stroke-width="1" stroke-opacity="0.6"/>')
    s += [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2" fill="{REF}" fill-opacity="0.6"/>' for x, y in zip(xs, ys)]
    xs, ys = pol(rng.uniform(0, 24, 9), rng.uniform(0.15, 0.6, 9) * R, cx, cy)
    s.append(f'<path d="{path(xs, ys)}" fill="none" stroke="{NEW}" stroke-width="1.1"/>')
    s += [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.2" fill="{NEW}"/>' for x, y in zip(xs, ys)]
    return s


def c_steady(cx, cy):
    return compass(cx, cy) + reference(cx, cy) + [fan(cx, cy, 0.0, L0, kappa(L0), NEW, dashed=True), pivot(cx, cy)]


def at(hour):
    """Centre of the hexagon slot at a clock position."""
    a = 2 * np.pi * hour / 12
    return CX + HEX * np.sin(a), CY - HEX * np.cos(a)


# key, centre, draw, title, readout (docstring only), example
COMPASSES = [
    ("detached", at(11), c_detached, "detached", "no drive", "cancer cells: shared state\nlost, clock included"),
    ("noisier", at(1), c_noisier, "noisier", "own noise \u2191", "not seen at our limits"),
    ("shifted", at(3), c_shifted, "shifted", "phase", "psoriatic lesions"),
    ("steady", at(5), c_steady, "steady", "no change", "chronic disease\n(7 conditions); ageing"),
    ("reordered", at(7), c_reordered, "reordered", "organ order", "brain death"),
    ("quieter", at(9), c_quieter, "quieter", "drive \u2193", "intensive care;\ntumour stroma"),
]
COUPLING = {"detached", "noisier", "steady", "quieter"}
GATE_X = 105  # unpatterned, top left; centred level with the 11 o'clock compass
TITLE, EXAMPLE, LABEL, AXIS = 28, 21, 24, 26  # font sizes [px]


# ---- centre: coupling plane --------------------------------------------------------------------------------------

def plane():
    """Coupling plane on a tinted backdrop; the coupling compasses share the tint (shifted and reordered do not: the
    plane holds only magnitudes, and phase is read on the compass faces)."""
    w = PLANE
    x0, y0 = CX - w / 2, CY + w / 2
    to = lambda u, v: (x0 + u * w, y0 - v * w)  # noqa: E731
    s = [f'<rect x="{x0 - 62:.1f}" y="{y0 - w - 30:.1f}" width="{w + 112:.1f}" height="{w + 100:.1f}" rx="24" '
         f'fill="{TINT}"/>',
         arrow(*to(0, 0), *to(1.03, 0), INK, "arrowink", 2), arrow(*to(0, 0), *to(0, 1.03), INK, "arrowink", 2)]
    h = to(0.74, 0.16)
    for (u, v), hour, lab, dx, dy, anc in (((0.28, 0.16), 9, "quieter", 0, -14, "middle"),
                                           ((0.74, 0.78), 1, "noisier", 14, 8, "start"),
                                           ((0.14, 0.72), 11, "detached", 0, -14, "start")):
        p = to(u, v)
        s.append(arrow(*h, *p, NEW, width=2.4))
        s.append(text(p[0] + dx, p[1] + dy, lab, LABEL, NEW, anc))
    s.append(f'<circle cx="{h[0]:.1f}" cy="{h[1]:.1f}" r="8" fill="{REF}"/>')
    s.append(text(h[0] - 12, h[1] + 34, "reference", LABEL, REF, "end"))
    s.append(text(*to(0.5, -0.14), "shared rhythm", AXIS))
    s.append(text(x0 - 18, y0 - w / 2, "own noise", AXIS, rotate=-90))
    return s


def marker(name, color):
    return f'<marker id="{name}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" ' \
           f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 Z" fill="{color}"/></marker>'


def with_face(fill, draw, *args):
    """Draw one compass with another face fill (the glyph functions read the module FACE)."""
    global FACE
    saved, FACE = FACE, fill
    try:
        return draw(*args)
    finally:
        FACE = saved


def with_radius(r, draw, *args):
    """Draw one compass at another radius (the glyph functions read the module radius R)."""
    global R
    saved, R = R, r
    try:
        return draw(*args)
    finally:
        R = saved


WIDE_W, WIDE_SX, WIDE_EXAMPLE = 1950, 1.65, 30  # slide-width variant: canvas, horizontal spread, example font [px]
WIDE_SHIFT, WIDE_GATE_X = 60, 150  # wide: hexagon moved right of centre to balance the gate column; gate x [px]


def build(examples, wide=False):
    """wide: the same height spread to a 16:9 slide width (compasses moved apart horizontally, plane re-centred),
    with larger example labels (user, 2026-12-01)."""
    global W, CX, EXAMPLE, GATE_X
    saved = W, CX, EXAMPLE, GATE_X
    cx0 = CX
    if wide:
        W, CX, EXAMPLE, GATE_X = WIDE_W, WIDE_W / 2 + WIDE_SHIFT, WIDE_EXAMPLE, WIDE_GATE_X
    try:
        return _build(examples, (lambda x: CX + (x - cx0) * WIDE_SX) if wide else (lambda x: x))
    finally:
        W, CX, EXAMPLE, GATE_X = saved


def _build(examples, sx):
    # crop to the content: from just above the top titles to just below the bottom compasses (or their examples)
    y0 = at(11)[1] - R - 22 - TITLE - 12
    bottom = max(e.count("\n") + 1 for _, (_, cy), *_, e in COMPASSES if abs(cy - at(5)[1]) < 1)
    y1 = at(5)[1] + R + (32 + EXAMPLE + EXAMPLE * 1.25 * (bottom - 1) + 6 if examples else 12)
    h = y1 - y0
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{h:.0f}" viewBox="0 {y0:.0f} {W} {h:.0f}">',
         f'<defs>{marker("arrow", NEW)}{marker("arrowink", INK)}</defs>',
         f'<rect y="{y0:.0f}" width="{W}" height="{h:.0f}" fill="white"/>']
    s += plane()
    for key, (cx, cy), draw, title, readout, example in COMPASSES:
        cx = sx(cx)
        s.append(text(cx, cy - R - 22, title, TITLE, INK, weight="bold"))
        s += with_face(TINT if key in COUPLING else "white", draw, cx, cy)
        if examples:
            s.append(text(cx, cy + R + 32, example, EXAMPLE, REF, style="italic"))
    # entry question: is there a clock to read?
    gx, gy = GATE_X, at(11)[1]
    s.append(text(gx, gy - R_GATE - 54, "a clock", TITLE, INK, weight="bold"))
    s.append(text(gx, gy - R_GATE - 22, "to read?", TITLE, INK, weight="bold"))
    s += with_radius(R_GATE, c_unpatterned, gx, gy)
    s.append(text(gx, gy + R_GATE + 32, "no: unpatterned", EXAMPLE, INK))
    if examples:
        for k, line in enumerate(("fetal heart;", "lymphocytes")):
            s.append(text(gx, gy + R_GATE + 32 + EXAMPLE * 1.4 * (k + 1), line, EXAMPLE, REF, style="italic"))
    for j, (col, lab) in enumerate(((REF, "reference"), (NEW, "condition"))):
        x, y = 30, at(7)[1] + R - 50 - 34 * (1 - j)  # near the bottom of the 7 o'clock compass
        s.append(f'<circle cx="{x}" cy="{y - 8}" r="9" fill="{col}"/>')
        s.append(text(x + 18, y, lab, LABEL, INK, "start"))
    s.append("</svg>")
    return "\n".join(s)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rsvg = os.environ.get("RSVG") or shutil.which("rsvg-convert")
    for name, examples, wide in (("compass_hallmarks", False, False), ("compass_hallmarks_examples", True, False),
                                 ("compass_hallmarks_examples_wide", True, True)):
        svg = OUT / f"{name}.svg"
        svg.write_text(build(examples, wide))
        if rsvg:
            subprocess.run([rsvg, "-z", "1.2", "-o", str(OUT / f"{name}.png"), str(svg)], check=True)
        print(svg)


if __name__ == "__main__":
    main()
