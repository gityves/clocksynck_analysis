"""Figure 6. A tumour as a whole keeps the patient's time; its stroma keeps the phase at lower volume, in a bed with a
weaker glucocorticoid signal.

A. Clock phase of the tumour minus that of the same patient's normal tissue (517 TCGA pairs, 10 cancers; density, 1 =
   chance, no rotation applied); dashed: normal tissue of another patient of the same cancer (2,000 permutations).
   data/fig6_rose.csv, illustration of A138.
B. Pairing of tumour and normal tissue beyond expression-matched gene sets per cancer (95 % intervals), pooled (diamond) and the
   95 % prediction interval for a further cancer (grey) (A427 P1).
C. Clock state of the tumour alone and of the normal breast alone against the recorded hour of surgery (A200, 42 women).
D. Leave-one-gene-out phase rings of the cell classes inside tumours, pooled over cancers (data/fig6_rings.csv), and their
   coherence C with the 95th percentiles of the gene sets (A447).
E. Tumour fibroblasts and endothelium read on the patient's normal stroma: phase and volume, 90 % intervals (A387; filled 14
   genes, open core loop).
F. Clock genes in tumour against adjacent normal tissue, log2 fold, 13 TCGA projects (A221).
G. Glucocorticoid-target programme, tumour minus adjacent tissue, by cell class, over 200 gene sets (A439).

    python fig6.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import loaders as L
import paperfig as pf
from _common import BLUE, BROWN, CYAN, DATA, GREEN, GREY, INK, LIGHT, ORANGE, PURPLE, save

REF = pf.REFERENCE
CLASS = [("fibroblast", "fibroblasts", BROWN), ("endothelial", "endothelium", BROWN), ("mural", "mural cells", BROWN), ("myeloid", "myeloid", ORANGE),
         ("T_NK", "T, NK cells", CYAN), ("B_plasma", "B, plasma", CYAN), ("cancer_cells", "cancer cells", PURPLE)]


def pairs_rose(ax):
    d = pd.read_csv(DATA / "fig6_rose.csv")
    pf.rose(ax, d.centre_h, weights=d.density, bins=12, start=-1.0, color=PURPLE, reference=d.shuffled.to_numpy(), rmax=2.45, ticks=(0, 6, 12, 18),
            tick_labels=("same hour", "+6", "12 h", "-6"))
    ax.text(0.0, -1.42, "tumour later than the patient's normal tissue [h]", ha="center", va="top")
    ax.plot([-0.62, -0.42], [-1.72, -1.72], color=INK, lw=0.8, ls=(0, (2, 1.5)), clip_on=False)
    ax.text(-0.36, -1.72, "another patient", ha="left", va="center", fontsize=pf.small())
    ax.set(ylim=(-1.85, 1.3), xlim=(-1.35, 1.35))


def per_cancer(ax):
    """Pairing beyond expression-matched gene sets, per cancer and pooled (A427 P1)."""
    f = L.a427_pairing_forest()
    lab = f.label.astype(str)
    pool, pred = f[lab.str.contains("pool", case=False)].iloc[0], f[lab.str.contains("pred", case=False)]
    c = f[~lab.str.contains("pool|pred", case=False)].sort_values("effect")
    y = np.arange(len(c)) + 1.8
    ax.axvline(0, color=GREY, lw=0.6, ls="--", zorder=0)
    if len(pred):
        ax.plot([pred.lo95.iloc[0], pred.hi95.iloc[0]], [0.2, 0.2], color="#dcdcdc", lw=6, solid_capstyle="butt", zorder=1)
        ax.text(pred.hi95.iloc[0] + 0.012, 0.2, "a further\ncancer", color=GREY, va="center", fontsize=pf.small(), linespacing=0.9)
    ax.plot([pool.lo95, pool.hi95], [0.2, 0.2], color=PURPLE, lw=2.0, zorder=2, solid_capstyle="round")
    ax.plot([pool.effect], [0.2], "D", ms=7, color=PURPLE, mec="white", mew=0.6, zorder=3)
    for yy, (_, r) in zip(y, c.iterrows()):
        ax.plot([r.lo95, r.hi95], [yy, yy], color=PURPLE, lw=1.1, alpha=0.75, zorder=2, solid_capstyle="round")
        ax.plot([r.effect], [yy], "o", ms=4.6, color=PURPLE, mew=0, zorder=3)
    ax.set_yticks([0.2, *y], ["all", *c.label])
    ax.tick_params(axis="y", length=0)
    ax.set(ylim=(-0.6, y.max() + 0.7), xlabel="tumour paired with the patient's normal\ntissue, beyond random genes [|r|]")
    ax.set_xticks([-0.2, 0, 0.2, 0.4])


def surgery(ax):
    d = pd.read_csv(DATA / "fig6_breast_surgery.csv")
    for c, col, name in (("tangent_normal_alone", REF, "normal breast"), ("tangent_tumour_alone", PURPLE, "tumour")):
        y = d[c] / d[c].std()
        ax.scatter(d.resection_h, y, s=10, color=col, linewidths=0, alpha=0.8, zorder=3)
        b, a = np.polyfit(d.resection_h, y, 1)
        x = np.array([d.resection_h.min(), d.resection_h.max()])
        ax.plot(x, a + b * x, color=col, lw=2.6 if col == REF else 1.4, alpha=0.55 if col == REF else 1, zorder=2)
    ax.set(xlabel="hour of surgery [h]", ylabel="clock state, later upwards [SD]", xlim=(8.8, 18.2), ylim=(-3.1, 3.4))
    ax.set_xticks([10, 14, 18])
    ax.text(9.0, 3.25, "tumour", color=PURPLE, ha="left", va="top")
    ax.text(9.0, 2.65, "normal breast", color=REF, ha="left", va="top")


def rings_row(axs):
    d = pd.read_csv(DATA / "fig6_rings.csv")
    for ax, (key, name, col) in zip(axs, CLASS):
        q = d[d.unit == key]
        o = q.drop_duplicates("gene").sort_values("peak_h")
        m = q.pivot(index="gene", columns="bin_h", values="z").loc[o.gene]
        sm = pf.phase_rings(ax, m.to_numpy(), vmin=-0.7, vmax=0.7, split=int((o.peak_h < 16).sum()), r_in=0.28, tick_labels=False)
        ax.set_title(name, color=col, pad=2)
        if key == "fibroblast":
            for (h, r), xy, text in (((19.0, 0.93), (-1.95, 0.75), "night\ngenes"), ((18.0, 0.52), (-1.95, -0.55), "morning\ngenes")):
                x, y = pf.on_clock(h, r)
                ax.annotate(text, (x, y), xytext=xy, ha="center", va="center", fontsize=pf.small(), annotation_clip=False,
                            arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=0), zorder=9)
    return sm


def coherence(ax):
    c = L.class_coherence()
    for i, (key, _, col) in enumerate(CLASS):
        r = c.loc[key]
        ax.plot([i - 0.22, i + 0.22], [r.matched_q95] * 2, color=pf.NULL_GREYS[0], lw=1.6, zorder=2)
        ax.plot([i - 0.22, i + 0.22], [r.responsive_q95] * 2, color=pf.NULL_GREYS[1], lw=1.6, zorder=2)
        ax.plot([i, i], [0, r.C], color=col, lw=1.0, zorder=1)
        ax.plot([i], [r.C], "D", ms=6, color=col if r.clock_specific else "white", mec=col, mew=1.1, zorder=3)
    ax.axhline(0, color=LIGHT, lw=0.6)
    ax.set(xlim=(-0.5, 6.5), ylim=(-0.06, 0.95), ylabel="clock\npattern [C]")
    ax.set_xticks([])
    ax.set_yticks([0, 0.5])
    ax.spines["bottom"].set_visible(False)
    h = [Line2D([], [], ls="", marker="D", ms=5, mfc="white", mec=CYAN, mew=1.1, label="not beyond gene sets"), Line2D([], [], color=pf.NULL_GREYS[1], lw=1.6, label="95 % of gene sets")]
    ax.legend(handles=h, loc="upper right", bbox_to_anchor=(0.84, 1.08), fontsize=pf.small(), handletextpad=0.4, handlelength=1.0)


def stroma(ax):
    s = L.stroma_needle()
    ax.axvline(0, color=LIGHT, lw=0.7, zorder=0)
    ax.axhline(1, color=LIGHT, lw=0.7, zorder=0)
    ax.plot([0], [1], "o", ms=6, color=REF, mew=0, zorder=5)
    for kind, col, off in (("fibroblast", BROWN, 0), ("endothelial", "#d29a8c", 0)):
        for read, solid in (("14", True), ("core", False)):
            r = s[(s.kind == kind) & (s.readout.astype(str) == read)].iloc[0]
            ax.plot([r.peak_lo90, r.peak_hi90], [r.volume_ratio] * 2, color=col, lw=1.0, zorder=2)
            ax.plot([r.peak_h] * 2, [r.volume_lo90, r.volume_hi90], color=col, lw=1.0, zorder=2)
            ax.plot([r.peak_h], [r.volume_ratio], "o" if solid else "s", ms=6 if solid else 4.8, color=col, mec="white", mew=0.5, zorder=4)
    ax.text(-1.75, 1.035, "normal stroma", color=REF, ha="left", va="bottom")
    ax.text(-1.75, 0.60, "fibroblasts", color=BROWN, ha="left", va="center")
    ax.text(0.48, 1.09, "endothelium", color="#c07f6f", ha="left", va="center")
    h = [Line2D([], [], ls="", marker="o", ms=4.6, color=GREY, mew=0, label="all clock genes"), Line2D([], [], ls="", marker="s", ms=4.0, color=GREY, mew=0, label="core genes")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.1, 1.0), ncol=2, columnspacing=0.7, handletextpad=0.1, fontsize=pf.small())
    ax.set(xlim=(-1.8, 1.8), ylim=(0.45, 1.25), xlabel="phase against the patient's\nnormal stroma [h]", ylabel="volume [fold]")
    ax.set_xticks([-1, 0, 1])
    ax.set_yticks([0.5, 0.75, 1])


def genes(ax):
    c = L.clock_gene_changes()
    m = c.pivot(index="gene", columns="project", values="lfc_paired")
    m = m.loc[m.mean(1).sort_values().index, m.mean(0).sort_values().index]
    names = ["BMAL1" if g == "ARNTL" else g for g in m.index]
    im = ax.imshow(m, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto", interpolation="nearest")
    ax.set_xticks(range(m.shape[1]), m.columns, rotation=90)
    ax.set_yticks(range(m.shape[0]), names)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    pf.colorbar(ax, im, "tumour / normal [log2]", ticks=[-2, 0, 2], length=0.6)


def cortisol(ax):
    g, s = L.gc_by_compartment().set_index("compartment"), L.gc_companions()
    rows = [("cancer cells", PURPLE), ("fibroblasts", BROWN), ("endothelium", BROWN), ("normal epithelium", GREEN)]
    sets = [s[s.contrast == g.contrast[k]].a.to_numpy() for k, _ in rows]
    pf.null_strip(ax, [k for k, _ in rows], [g.a[k] for k, _ in rows], {"gene sets": sets}, colors=[c for _, c in rows], ms=6, q=0.05)
    for i, (k, c) in enumerate(rows):
        ax.plot([g.ci_lo[k], g.ci_hi[k]], [3 - i] * 2, color=c, lw=1.4, zorder=4, solid_capstyle="round")
    ax.axvline(0, color=LIGHT, lw=0.6, zorder=0)
    h = [Line2D([], [], ls="", marker="D", ms=5, color=GREY, mew=0, label="cortisol genes"), Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[0], mew=0, label="random gene sets"),
         Line2D([], [], ls="", marker="|", ms=6, mew=1, color=pf.NULL_GREYS[1], label="5 %")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.32, 1.0), ncol=3, columnspacing=0.7, handletextpad=0.1, fontsize=pf.small())
    ax.set(xlim=(-0.85, 0.35), xlabel="cortisol-responsive genes,\ntumour / normal [log fold]")
    ax.set_xticks([-0.8, -0.4, 0])


def main():
    pf.use_style("journal")
    lay = pf.Layout(["AAAABBBBBBBCCCC", "DDDDDDDDDDDDDDD", "SSSSSSSSSSSSSSS", "EEEEFFFFFFGGGGG"], width=pf.DOUBLE_COLUMN, row_heights=[47, 21.5, 19, 42], hgap=4, wgap=3,
                    align=[("D", "S")])
    a = lay.axes
    pairs_rose(a["A"])
    per_cancer(a["B"])
    surgery(a["C"])
    r = lay.subgrid("D", 1, 7, wgap=1.5)
    rings_row(r[0])
    coherence(a["S"])
    stroma(a["E"])
    genes(a["F"])
    cortisol(a["G"])
    fig = lay.finalize(skip=("S",))
    save(fig, "fig6")


if __name__ == "__main__":
    main()
