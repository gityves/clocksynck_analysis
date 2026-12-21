"""Mock-up (graphical abstract or closing figure candidate, 2026-12-21): which readout moves in which context.

Rows are the contexts of the paper, columns the readouts of the compass plane (`compass_plane.py`): pattern (is there
a clock to read), amplitude (volume |z|), coupling (|z| against the spread of persons), phase (arg z) and arrangement
(several compartments). Each cell is one mark (no text on the figure, skill rule, user 2026-12-21; the key values
are kept in the CSV's `text` column for the caption):
- change: blue filled; kept within a stated bound: grey filled; present, no equivalence bound: grey open;
  undecided or not decidable: half filled; not read: dash.
The point the figure carries: phase and arrangement move only in local contexts (and brain death); systemic states
keep them within bounds that exclude a psoriasis-sized shift.

Status: MOCK-UP. The cell values were transcribed by hand from the evidence tables of
`docs/STORYLINE_2026-12-18.md` (each cites its RP entry; the amendment is in the `source` column of the CSV). Before
this enters the paper, a compute script must read every value from the amendments' output CSVs. Output:
presentation/output/scorecard/scorecard_cells.csv and presentation/figures/scorecard/context_scorecard.{svg,png}.

    python scripts/context_scorecard.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import paperfig as pf
from matplotlib.patches import Wedge, Circle

ROOT = Path(__file__).resolve().parents[1]
OUT_FIG, OUT_TAB = ROOT / "figures" / "scorecard", ROOT / "output" / "scorecard"
NEW, REF, INK, MUTED, LINE = "#1F77B4", "#6E6E6E", "#222222", "#9A9A9A", "#DDDDDD"
COLS = ["pattern", "amplitude", "coupling", "phase", "arrangement"]

# (group, context, reading, {column: (status, text, source)})
ROWS = [
    ("before birth, cell types", "fetal adrenal, lung, liver", "patterned",
     {"pattern": ("present", "clock pattern", "A328, A243, A516")}),
    ("before birth, cell types", "fetal heart, kidney", "unpatterned",
     {"pattern": ("change", "none (½-¾ of the\nadult excluded)", "A243, A240")}),
    ("before birth, cell types", "tissue lymphocytes", "unpatterned",
     {"pattern": ("change", "none (≥0.7 of\nfibroblasts excluded)", "A321, A326")}),
    ("systemic states", "chronic disease", "steady",
     {"amplitude": ("kept", "loss >10 % excluded\n(5 of 7)", "A382"),
      "coupling": ("kept", "within ±0.05;\nobesity undecided", "A233, A450"),
      "phase": ("kept", "organs ≤0.4-0.8 h", "A380, A235"),
      "arrangement": ("kept", "below brain-death\nlevel", "A379")}),
    ("systemic states", "ageing", "steady",
     {"amplitude": ("kept", "×1.04 (0.995-1.08)", "A373"),
      "coupling": ("kept", "d* +0.003", "A231"),
      "phase": ("kept", "0.05 h", "A231")}),
    ("systemic states", "intensive care", "quieter",
     {"amplitude": ("change", "shared rhythm\n1.9-fold lower", "A412, A315"),
      "coupling": ("change", "lower via amplitude;\nown noise kept", "A412"),
      "phase": ("kept", "organs moved ≤1.8 h", "A374"),
      "arrangement": ("present", "order kept (ρ 0.69)", "A293")}),
    ("systemic states", "brain death", "reordered",
     {"amplitude": ("kept", "×0.87, equivalent", "A315, A335"),
      "arrangement": ("change", "new order\n(origin post hoc)", "A317, A132b")}),
    ("local: lesion vs same person", "psoriatic lesions", "shifted",
     {"phase": ("change", "1.5 h late\n(9 of 9 series)", "A347, A451, A183")}),
    ("local: lesion vs same person", "atopic lesions", "steady",
     {"phase": ("kept", "0.2 h late (MDE 0.4 h)", "A347")}),
    ("local: lesion vs same person", "inflamed gut", "steady",
     {"phase": ("kept", "within ±0.5 h", "A479")}),
    ("local: lesion vs same person", "periodontitis, arthrosis, plaque", "steady",
     {"amplitude": ("undecided", "×0.66, at the line", "A254"),
      "phase": ("kept", "0.0 h (MDE 0.7 h)", "A254")}),
    ("local: lesion vs same person", "hidradenitis", "undecided",
     {"phase": ("undecided", "1.1 h late,\nnot clock-specific", "A254, A347")}),
    ("tumours", "tumour vs normal tissue", "kept time",
     {"coupling": ("present", "pairs with normal\n(7 of 10 cancers)", "A138")}),
    ("tumours", "tumour stroma", "quieter",
     {"amplitude": ("change", "×0.7-0.8 of\nnormal stroma", "A387"),
      "coupling": ("present", "c 0.44", "A387"),
      "phase": ("kept", "within ±0.8 h", "A387")}),
    ("tumours", "cancer cells", "looser,\ndetached",
     {"pattern": ("change", "lost in 4 cancers", "A513"),
      "coupling": ("change", "below stroma (10/10);\ndetached: oesophagus", "A524, A513")}),
]


def table():
    rec = []
    for group, ctx, reading, cells in ROWS:
        for col in COLS:
            status, text, source = cells.get(col, ("na", "", ""))
            rec.append(dict(group=group, context=ctx, reading=reading, readout=col, status=status, text=text,
                            source=source))
    return pd.DataFrame(rec)


def mark(ax, x, y, status, ms=5.5):
    """Point markers keep their shape whatever the axes aspect."""
    if status == "na":
        ax.plot([x - 0.13, x + 0.13], [y, y], color=MUTED, lw=0.8)
    elif status == "undecided":
        ax.plot(x, y, "o", ms=ms, mfc=REF, mec=REF, mew=0.8, fillstyle="left", markerfacecoloralt="white")
    elif status == "present":
        ax.plot(x, y, "o", ms=ms, mfc="white", mec=REF, mew=0.8)
    else:
        c = NEW if status == "change" else REF
        ax.plot(x, y, "o", ms=ms, mfc=c, mec=c, mew=0.8)


def main():
    df = table()
    OUT_TAB.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_TAB / "scorecard_cells.csv", index=False)

    pf.use_style("journal")
    lay = pf.Layout(["A"], width=pf.SINGLE_COLUMN, row_heights=[92], letters=False)
    ax = lay.axes["A"]
    groups = list(dict.fromkeys(r[0] for r in ROWS))
    short = {"before birth, cell types": "health", "systemic states": "systemic",
             "local: lesion vs same person": "local", "tumours": "tumours"}
    y, ys, gy = 0.0, {}, {}
    for g in groups:
        gy[g] = y
        y -= 0.9
        for r in [r for r in ROWS if r[0] == g]:
            ys[r[1]] = y
            y -= 0.8
        y -= 0.2
    x0, dx = 4.6, 1.05
    ax.set_xlim(0, x0 + dx * (len(COLS) - 0.4))
    ax.set_ylim(y - 1.3, 1.6)
    ax.axis("off")
    for j, col in enumerate(COLS):
        ax.text(x0 + dx * j, 0.55, col, fontsize=6.3, color=INK, ha="left", va="bottom", rotation=35,
                rotation_mode="anchor")
    for g in groups:
        ax.text(0, gy[g] - 0.3, short[g], fontsize=6.5, fontweight="bold", color=INK, ha="left", va="center")
        ax.plot([0, x0 + dx * (len(COLS) - 0.6)], [gy[g] + 0.15] * 2, color=LINE, lw=0.6)
    for _, row in df.iterrows():
        mark(ax, x0 + dx * COLS.index(row.readout), ys[row.context], row.status)
    for g, ctx, reading, cells in ROWS:
        ax.text(0.2, ys[ctx], ctx, fontsize=6, color=INK, ha="left", va="center")
    # key, two rows under the grid
    items = [("change", "changes"), ("kept", "kept, bounded"), ("present", "present"),
             ("undecided", "undecided"), ("na", "not read")]
    for i, (status, lab) in enumerate(items):
        kx, ky = 0.2 + 2.6 * (i % 3), y - 0.25 - 0.75 * (i // 3)
        mark(ax, kx, ky, status)
        ax.text(kx + 0.3, ky, lab, fontsize=6, color=INK, ha="left", va="center")
    fig = lay.finalize()
    print(pf.collisions(fig))
    OUT_FIG.mkdir(parents=True, exist_ok=True)
    pf.save(fig, OUT_FIG / "context_scorecard")


if __name__ == "__main__":
    main()
