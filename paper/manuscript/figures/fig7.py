"""Figure 7. Cancer cells share less with the patient than the stroma beside them, in every cancer.

A. Coupling to the patient's time of fibroblasts and of the cancer cells of the same tumours, 10 cancers (A513 compass runs, host =
   tumour endothelium and mural cells; the registered contrast at a common spread, A524, is F).
B. Leave-one-gene-out phase rings against the cells' own clock (phase from the other 13 genes) and against the patient's
   time (phase of the patient's other stromal cells): fibroblasts of oesophageal tumours, and cancer cells of lung
   adenocarcinoma, oesophageal and colorectal cancer (data/fig7_rings.csv; illustration of A513).
C. Clock pattern of the cancer cells between patients (C, A447) against their coupling to the patient's time (A513), with the
   registered classes; brown: fibroblasts of the same cancers.
D. BMAL1 against five morning clock genes (NR1D1, DBP, PER3, TEF, CIART) between patients, sample offset measured on other
   genes, 90 % intervals (A567, registered 2026-12-23): cancer cells and fibroblasts per cancer.
E. Colorectal tumours: clock pattern of the adjacent epithelium, of tumour epithelium without copy-number changes and of the
   cancer cells, with the 95th percentiles of the gene sets (A445).
F. Loss of coupling pooled over the ten cancers (A524) for the clock, for planes of the same genes without their circadian
   geometry and for stress-gene sets; ticks: 5th percentile.

    python fig7.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import loaders as L
import paperfig as pf
from _common import BLUE, BROWN, DATA, EXP, GREEN, GREY, INK, LIGHT, PURPLE, csv, save

REF = pf.REFERENCE
CLASS = {"coupled": (BLUE, True), "detached": (PURPLE, True), "unresolved": (PURPLE, False), "unpatterned": ("#9a9a9a", True),
         "not beyond gene sets": ("#9a9a9a", True)}
FULL = {"lung_mixed": "lung, mixed"}


def drop(ax):
    a = L.arm_couplings().pivot_table(index="cancer", columns="unit", values="coupling")
    a = a.dropna(subset=["fibroblasts"])
    sig = csv("exploratory/A513_cancer_classes/output/a524/per_cancer.csv").set_index("cancer").q < 0.05
    print("significant loss:", list(sig.index[sig]))
    for c, r in a.iterrows():
        ax.plot([0, 1], [r.fibroblasts, r["cancer cells"]], color="#c4b3d6", lw=1.3, zorder=2)
        ax.plot([0], [r.fibroblasts], "o", ms=4.8, color=BROWN, mew=0, zorder=3)
        ax.plot([1], [r["cancer cells"]], "o", ms=4.8, mfc=PURPLE if sig[c] else "white", mec=PURPLE, mew=1.1, zorder=3)
    ends = a["cancer cells"].sort_values()
    y = ends.to_numpy().copy()
    for _ in range(300):  # spread the labels
        for i in range(1, len(y)):
            if y[i] - y[i - 1] < 0.047:
                m = (y[i] + y[i - 1]) / 2
                y[i - 1], y[i] = m - 0.0236, m + 0.0236
    for c, yy in zip(ends.index, y):
        ax.plot([1.03, 1.10], [ends[c], yy], color=LIGHT, lw=0.5)
        ax.text(1.12, yy, FULL.get(c, c), ha="left", va="center", color=INK, fontsize=pf.small())
    ax.set(xlim=(-0.12, 1.5), ylim=(-0.1, 0.82), ylabel="coupling to the patient's time")
    ax.set_xticks([0, 1], ["fibro-\nblasts", "cancer\ncells"])
    ax.set_yticks([0, 0.4, 0.8])
    ax.tick_params(axis="x", length=0)
    ax.spines["bottom"].set_visible(False)


def rings_grid(axs):
    d = pd.read_csv(DATA / "fig7_rings.csv")
    cols = [("ESCA", "fibroblasts", "fibroblasts", BROWN), ("LUAD", "cancer cells", "lung cancer", PURPLE), ("ESCA", "cancer cells", "oesophageal", PURPLE),
            ("COAD", "cancer cells", "colorectal", PURPLE)]
    for i, clock in enumerate(("own", "patient")):
        for j, (cancer, cells, name, col) in enumerate(cols):
            q = d[(d.cancer == cancer) & (d.cells == cells) & (d.clock == clock)]
            o = q.drop_duplicates("gene").sort_values("peak_h")
            m = q.pivot(index="gene", columns="bin_h", values="z").loc[o.gene]
            pf.phase_rings(axs[i, j], m.to_numpy(), vmin=-0.8, vmax=0.8, split=int((o.peak_h < 16).sum()), r_in=0.28, tick_labels=False)
            if i == 0:
                axs[i, j].set_title(name, color=col, pad=2)
        if i == 0:
            for (hh, r), xy, text in (((1.6, 0.93), (1.55, 1.28), "night\ngenes"), ((14.0, 0.5), (1.55, -1.22), "morning\ngenes")):
                x, y = pf.on_clock(hh, r)
                axs[0, 0].annotate(text, (x, y), xytext=xy, ha="center", va="center", fontsize=pf.small(), annotation_clip=False,
                                   arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=0, shrinkB=0), zorder=9)
        axs[i, 0].text(-1.25, 0, ("own clock", "patient's time")[i], rotation=90, ha="center", va="center")


def class_map(ax):
    k = L.classes().set_index("cancer")
    m = L.coherence_matrix()
    cc, fb = (m[m.unit == u].set_index("cancer") for u in ("cancer_cells", "fibroblast"))
    fc = L.arm_couplings().pivot_table(index="cancer", columns="unit", values="coupling").fibroblasts
    both = fb.index.intersection(fc.dropna().index)
    ax.scatter(fb.C[both], fc[both], s=18, color=BROWN, linewidths=0, alpha=0.8, zorder=2)
    side = {"COAD": (6, 5, "left"), "OV": (6, 5, "left"), "BRCA": (-6, 4, "right"), "PRAD": (-6, 5, "right"), "THCA": (6, 5, "left"), "PAAD": (-6, 5, "right"),
            "STAD": (6, -5, "left"), "KIRC": (-6, 5, "right"), "CESC": (-6, -4, "right"), "LIHC": (-6, -1, "right"), "LUAD": (-6, 5, "right"), "lung_mixed": (6, 5, "left"),
            "ESCA": (6, 5, "left")}
    for c in k.index:
        cl = k["class"][c]
        if cl not in CLASS or not np.isfinite(k.coupling[c]):
            continue
        col, solid = CLASS[cl]
        ax.plot([cc.C[c]], [k.coupling[c]], "o", ms=6, mfc=col if solid else "white", mec=col, mew=1.2, zorder=4)
        dx, dy, ha = side[c]
        ax.annotate({"lung_mixed": "lung"}.get(c, c), (cc.C[c], k.coupling[c]), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center", fontsize=pf.small(), color=col)
    ax.text(0.73, 0.40, "fibroblasts", color=BROWN, ha="left", va="center", transform=ax.transData)
    ax.set(xlim=(-0.08, 1.0), ylim=(-0.06, 0.82), xlabel="clock pattern between patients [C]", ylabel="coupling to the patient's time")
    ax.set_xticks([0, 0.5, 1])
    ax.set_yticks([0, 0.4, 0.8])
    h = [Line2D([], [], ls="", marker="o", ms=4.8, mfc=CLASS[c][0] if CLASS[c][1] else "white", mec=CLASS[c][0], mew=1.1, label=n)
         for c, n in (("coupled", "follow the patient"), ("detached", "do not follow"), ("unresolved", "undecided"), ("unpatterned", "clock pattern not shown"))]
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 1.03), handletextpad=0.2, labelspacing=0.35, fontsize=pf.small())


def bmal1(ax):
    t = pd.read_csv(EXP / "A567_two_sided_pattern/output/units.csv")
    t = t[t.r_B.notna()]
    c, f = (t[t.group == g].set_index("unit") for g in ("cancer cells", "fibroblasts"))
    order = c.r_B.sort_values().index
    for i, u in enumerate(order):
        y = len(order) - 1 - i
        if u in f.index:
            ax.plot([f.lo[u], f.hi[u]], [y + 0.17] * 2, color=BROWN, lw=0.9, alpha=0.7, zorder=2)
            ax.plot([f.r_B[u]], [y + 0.17], "o", ms=3.8, color=BROWN, mew=0, zorder=3)
        r = c.loc[u]
        ax.plot([r.lo, r.hi], [y - 0.13] * 2, color=PURPLE, lw=1.4, zorder=4, solid_capstyle="round")
        ax.plot([r.r_B], [y - 0.13], "o", ms=5, mfc=PURPLE if r.call == "opposite" else "white", mec=PURPLE, mew=1.1, zorder=5)
    ax.axvline(0, color=GREY, lw=0.6, ls="--", zorder=1)
    ax.text(-0.45, len(order) - 0.25, "opposite,\nas in a clock", ha="center", va="bottom", color=GREY, fontsize=pf.small())
    ax.text(0.26, len(order) - 0.25, "together", ha="center", va="bottom", color=GREY, fontsize=pf.small())
    ax.set_yticks(range(len(order)), [{"lung_mixed": "lung"}.get(u, u) for u in order[::-1]])
    ax.tick_params(axis="y", length=0)
    ax.set(xlim=(-0.88, 0.5), ylim=(-0.7, len(order) - 0.3), xlabel="BMAL1 against the\nmorning clock genes [r]")
    ax.set_xticks([-0.8, -0.4, 0, 0.4])


def colon(ax):
    t = L.colon_epithelia().set_index("unit")
    rows = [("normal", "adjacent\nepithelium", GREEN), ("cn_normal", "normal-like\nin tumour", "#8fce8f"), ("cancer_cells", "cancer\ncells", PURPLE)]
    for i, (k, _, col) in enumerate(rows):
        r = t.loc[k]
        ax.plot([i - 0.25, i + 0.25], [r.matched_q95] * 2, color=pf.NULL_GREYS[0], lw=1.8, zorder=2)
        ax.plot([i - 0.25, i + 0.25], [r.responsive_q95] * 2, color=pf.NULL_GREYS[1], lw=1.8, zorder=2)
        ax.plot([i, i], [r.logo_min, r.logo_max], color=col, lw=1.0, zorder=2)
        ax.plot([i], [r.C], "D", ms=6.5, mfc=col if r.clock_specific else "white", mec=col, mew=1.2, zorder=3)
    ax.axhline(0, color=LIGHT, lw=0.6, zorder=0)
    ax.set(xlim=(-0.6, 2.6), ylim=(-0.2, 0.95), ylabel="clock pattern [C]")
    ax.set_xticks(range(3), [r[1] for r in rows])
    ax.set_yticks([0, 0.4, 0.8])
    ax.tick_params(axis="x", length=0)
    ax.set_title("colorectal", pad=2)
    ax.text(2.62, 0.335, "95 % of\ngene sets", ha="left", va="center", fontsize=pf.small(), color=GREY)


def pooled(q):
    """A524's registered pooling: inverse-variance mean over the cancers and its Z."""
    w = 1 / q.sd ** 2
    return (w * q.estimate).sum() / w.sum(), (w * q.estimate).sum() / w.sum() ** 0.5


def specificity(ax):
    m = pd.read_csv(EXP / "A513_cancer_classes/output/a524/moments.csv")
    m = m[(m.axis == "coupling") & m.ref_label.astype(str).str.contains("fib")]
    p = pd.DataFrame({s: pooled(q) for s, q in m.groupby("source")}, index=["E", "Z"]).T
    reg = L.a524_tests()
    assert abs(p.E["clock"] - float(np.ravel(reg.E)[0])) < 0.002, "the registered pooled estimate is not reproduced"
    print("A524 pooled clock:", p.loc["clock"].round(3).to_dict(), "families", len(p) - 1)
    rows = [("same genes, no\nclock geometry", "off"), ("stress genes", "resp")]
    pf.null_strip(ax, [n for n, _ in rows], [p.Z["clock"]] * 2, {"": [p[p.index.str.startswith(k)].Z for _, k in rows]}, colors=[PURPLE] * 2, ms=7, q=0.05, s=2.6, jitter=0.24)
    ax.axvline(0, color=LIGHT, lw=0.6, zorder=0)
    ax.text(p.Z["clock"], 1.3, "clock", color=PURPLE, ha="center", va="bottom")
    ax.set(ylim=(-0.5, 1.62), xlabel="cancer cells minus fibroblasts, coupling, ten cancers pooled [Z]")


def main():
    pf.use_style("journal")
    lay = pf.Layout(["AAAABBBBBBBBBB", "CCCCCCCCDDDDDD", "EEEEEGGGGGGGGG"], width=pf.DOUBLE_COLUMN, row_heights=[56, 50, 38], hgap=5, wgap=3)
    a = lay.axes
    drop(a["A"])
    b = lay.subgrid("B", 2, 4, wgap=1.5, hgap=2)
    rings_grid(b)
    class_map(a["C"])
    bmal1(a["D"])
    colon(a["E"])
    specificity(a["G"])
    fig = lay.finalize(labels={"G": "F"})
    save(fig, "fig7")


if __name__ == "__main__":
    main()
