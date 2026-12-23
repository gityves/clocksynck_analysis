"""Figure 4. Before birth the adrenal, lung and liver already carry the clock's pattern; the heart and kidney do not.

A. Clock genes against the phase read from the OTHER clock genes of the same sample (leave-one-gene-out, so noise makes
   no pattern), adult organs (GTEx sudden deaths, aggregates; kidney: all deaths) above fetal ones (data/fig4_rings.csv;
   illustration). Below: covariation C of the clock genes between fetuses over 200 matched and 200 responsive gene sets
   (A243 pooled organs, A328 blind adrenals; data/fig4_C.csv, fig4_null.csv); open marks: median C of an adult clock at
   half strength at the same design (three quarters for the kidney, whose design cannot exclude half).
B. The fetal adrenal in other samples, ages, laboratories and layers (A328, A242, A244).
C. Shape of the states: 0 a circle, 1 a line (iota, 90 % intervals, A340); per row the 5-95 % range of a daily clock and of clock
   genes without a clock at the same design, and what one slow factor gives.
D. BMAL1 against five morning clock genes between samples, the sample offset measured on other genes, 90 % intervals (A567):
   fetal organs (filled: opposite) and the same adult organs (GTEx sudden deaths). The clock strength of A535, drawn here
   before, is in notes/fig4.md.

    python fig4.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
from _common import BLUE, DATA, GREY, INK, LIGHT, csv, save

REF = pf.REFERENCE
ORGANS = [("adrenal", "adrenal_blind", "dv:all"), ("lung", "lung", "lung:all"), ("liver", "liver", "liver:all"), ("heart", "heart", "heart:all"),
          ("kidney", "kidney", "kidney:all")]
VMAX = 0.9


def ring(ax, d, unit, **kw):
    q = d[d.unit == unit]
    order = q.drop_duplicates("gene").sort_values("peak_h").gene
    m = q.pivot(index="gene", columns="bin_h", values="z").loc[order]
    morning = int((q.drop_duplicates("gene").peak_h < 16).sum())  # genes that peak by day inside, by night outside
    return pf.phase_rings(ax, m.to_numpy(), vmin=-VMAX, vmax=VMAX, split=morning, r_in=0.28, **kw)


def key_ring(ax, d):
    sm = ring(ax, d, "adult_lung", ticks=(0, 6, 12, 18))
    for (r, h), (tx, ty), text, ha in (((0.93, 21.5), (-0.62, 1.62), "night genes\nBMAL1, NPAS2, CLOCK", "center"),
                                       ((0.52, 9.5), (0.35, -1.5), "morning genes\nPER3, DBP, NR1D1", "center")):
        x, y = pf.on_clock(h, r)
        ax.annotate(text, (x, y), xytext=(tx, ty), ha=ha, va="center", fontsize=pf.small(), color=INK,
                    arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=0), zorder=9)
        ax.plot([x], [y], "o", ms=2.2, color=INK, mew=0, zorder=9)
    ax.text(0, 0, "one ring\nper gene", ha="center", va="center", fontsize=pf.small())
    ax.set(xlim=(-1.35, 1.35), ylim=(-1.8, 1.9))
    return sm


def coherence(ax):
    c, n = pd.read_csv(DATA / "fig4_C.csv").set_index("test"), pd.read_csv(DATA / "fig4_null.csv")
    tests = [t for *_, t in ORGANS]
    get = lambda fam: [n[(n.test == t) & (n.family == fam)].C.to_numpy() for t in tests]
    pf.null_strip(ax, [""] * 5, c.C[tests], {"matched genes": get("matched"), "stress genes": get("responsive")}, colors=[BLUE] * 5, ms=6.5, horizontal=False,
                  s=1.8)
    for i, t in enumerate(tests):
        if t in ("heart:all", "kidney:all"):
            v = c.half_size_C[t] if t == "heart:all" else c.three_quarter_C[t]
            ax.plot([i], [v], "o", ms=5.6, mfc="white", mec="#4d4d4d", mew=1.1, zorder=5)
    ax.axhline(0, color=LIGHT, lw=0.6, zorder=0)
    ax.set(xlim=(-0.5, 4.5), ylim=(-0.9, 0.95), ylabel="clock pattern [C]")
    ax.set_xticks(range(5), [o for o, *_ in ORGANS])
    ax.tick_params(axis="x", length=0)
    ax.set_yticks([-0.5, 0, 0.5])
    ax.spines["bottom"].set_visible(False)
    h = [Line2D([], [], ls="", marker="D", ms=4.6, color=BLUE, mew=0, label="clock genes"),
         Line2D([], [], ls="", marker="o", ms=4.6, mfc="white", mec="#4d4d4d", mew=1.1, label="a weaker adult\nclock"),
         Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[0], mew=0, label="matched genes"),
         Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[1], mew=0, label="stress genes"),
         Line2D([], [], ls="-", lw=1.2, color=pf.NULL_GREYS[1], label="95th percentile")]
    return h


def replications(ax):
    c, n = pd.read_csv(DATA / "fig4_C.csv").set_index("test"), pd.read_csv(DATA / "fig4_null.csv")
    rows = [("blind samples", "dv:all"), ("core clock genes", "dv:core"), ("before 12 weeks", "early"), ("after 12 weeks", "late"),
            ("other laboratory", "schroder"), ("cortex", "cortex"), ("medulla", "medulla")]
    get = lambda fam: [n[(n.test == t) & (n.family == fam)].C.to_numpy() for _, t in rows]
    pf.null_strip(ax, [r for r, _ in rows], [c.C[t] for _, t in rows], {"matched genes": get("matched"), "stress genes": get("responsive")}, colors=[BLUE] * 7,
                  ms=5.5, s=1.4)
    ax.axvline(0, color=LIGHT, lw=0.6, zorder=0)
    ax.set(xlim=(-0.92, 0.95), xlabel="clock pattern [C]")
    ax.set_xticks([-0.5, 0, 0.5])
    ax.set_title("fetal adrenal", pad=3)


def shape(ax):
    """Each row with its own references: a daily clock, clock genes without a clock, one slow factor."""
    v = csv("exploratory/A340_fetal_geometry/output/score/verdicts.csv").set_index(["unit", "waveform"])
    rows = [("adrenal", ("delvalle", "all")), ("adrenal,\ncore genes", ("delvalle", "core")), ("liver", ("liver", "all"))]
    for y, (_, k) in zip((2, 1, 0), rows):
        r = v.loc[k]
        for lo, hi, col, alpha, a, b in ((r.daily_q05, r.daily_q95, BLUE, 0.25, 0.02, 0.34), (r.noclock_q05, r.noclock_q95, GREY, 0.3, -0.34, -0.02), (r.line_q05, 1.0, INK, 0.55, -0.34, 0.34)):
            ax.fill_between([lo, hi], y + a, y + b, color=col, alpha=alpha, lw=0, zorder=0)
        ax.plot([r.iota_lo, r.iota_hi], [y, y], color=BLUE, lw=1.4, solid_capstyle="round", zorder=3)
        ax.plot([r.iota], [y], "o", ms=5.5, color=BLUE, mew=0, zorder=4)
    ax.set_yticks([2, 1, 0], [r for r, _ in rows])
    ax.tick_params(axis="y", length=0)
    a = v.loc[("delvalle", "all")]
    for x, text, col in (((a.daily_q05 + a.daily_q95) / 2, "daily\nclock", BLUE), ((a.noclock_q05 + a.noclock_q95) / 2, "no\nclock", GREY), (0.985, "slow\nfactor", INK)):
        ax.text(x, 2.42, text, color=col, ha="center", va="bottom", fontsize=pf.small())
    ax.set(xlim=(0, 1.0), ylim=(-0.6, 2.9), xlabel="shape of the fetal states")
    ax.set_xticks([0, 1], ["circle", "line"])


def bmal1(ax):
    u = csv("exploratory/A567_two_sided_pattern/output/units.csv")
    f, g = u[u.group == "before birth"].set_index("unit"), u[u.group == "GTEx, all hours"].set_index("unit")
    rows = [("adrenal", "adrenal_blind", "Adrenal Gland"), ("adrenal, pooled\ncohorts", "adrenal_all", None), ("lung", "lung", "Lung"), ("liver", "liver", "Liver"),
            ("heart", "heart", "Heart - Left Ventricle"), ("kidney", "kidney", None)]
    for y, (_, k, adult) in zip(range(len(rows))[::-1], rows):
        if adult:
            r = g.loc[adult]
            ax.plot([r.lo, r.hi], [y + 0.17] * 2, color=REF, lw=1.0, zorder=2)
            ax.plot([r.r_B], [y + 0.17], "o", ms=4, color=REF, mew=0, zorder=3)
        r = f.loc[k]
        ax.plot([r.lo, r.hi], [y - 0.12] * 2, color=BLUE, lw=1.4, solid_capstyle="round", zorder=4)
        ax.plot([r.r_B], [y - 0.12], "o", ms=5, color=BLUE if r.call == "opposite" else "white", mec=BLUE, mew=1.1, zorder=5)
    ax.axvline(0, color=GREY, lw=0.6, ls="--", zorder=0)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
    ax.tick_params(axis="y", length=0)
    ax.set(xlim=(-0.82, 0.34), ylim=(-0.6, len(rows) - 0.4), xlabel="BMAL1 against the\nmorning clock genes [r]")
    ax.set_xticks([-0.6, -0.3, 0, 0.3])
    h = [Line2D([], [], ls="", marker="o", ms=4, color=REF, mew=0, label="adult"), Line2D([], [], ls="", marker="o", ms=4.6, color=BLUE, mew=0, label="before birth")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.1, 1.0), ncol=2, columnspacing=0.8, handletextpad=0.1)


def main():
    pf.use_style("journal")
    d = pd.read_csv(DATA / "fig4_rings.csv")
    lay = pf.Layout(["AbcdeK", "fghijK", "SSSSSL", "BBCCDD"], width=pf.DOUBLE_COLUMN, row_heights=[25.5, 25.5, 30, 42], hgap=2, wgap=1.5,
                    col_ratios=[1, 1, 1, 1, 1, 1.55], blank="L", align=[("A", "S")])
    a = lay.axes
    for k, (name, _, _) in zip("Abcde", ORGANS):
        ring(a[k], d, f"adult_{name}", tick_labels=False)
        a[k].set_title(name, pad=2)
    for k, (name, unit, _) in zip("fghij", ORGANS):
        ring(a[k], d, unit, tick_labels=False)
    for k, text in (("A", "adult"), ("f", "before birth")):
        a[k].text(-1.32, 0, text, rotation=90, ha="center", va="center", fontsize=7)
    sm = key_ring(a["K"], d)
    pf.colorbar(a["K"], sm, "expression [z]", ticks=[-0.5, 0, 0.5], length=0.45)
    h = coherence(a["S"])
    a["L"].legend(handles=h, loc="center left", bbox_to_anchor=(0.0, 0.5), handletextpad=0.3, labelspacing=0.6)
    replications(a["B"])
    shape(a["C"])
    bmal1(a["D"])
    fig = lay.finalize(skip=tuple("bcdefghijKSL"))
    save(fig, "fig4")


if __name__ == "__main__":
    main()
