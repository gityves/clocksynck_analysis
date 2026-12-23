"""Figure 2. Organs and their structural cells share one ordered body time and express it at very different volumes.

A. The clock's daily wave in 27 GTEx tissues, sudden deaths, against the recorded hour of death (dots: means of 3 h bins
   with >= 5 donors; curve: cosine fitted on the donors), projected on the genes that peak at 9 h. Order and right-hand
   dots: the volume read without the hours (A104 table, sqrt S). data/fig2_waves.csv (aggregates; illustration of A123, A270).
B. Untimed phase and volume of 40 tissues, one needle each (A123b design F, whole day).
C. Volume predicted from the organ's cell mix (A323, 8 tissues) and volume in unspliced pre-mRNA (A548, 23 organs) against
   the volume in mRNA, all relative to the mean.
D. Sharing of the clock state with the tissue's other cells: stromal-vascular cells against lymphocytes, per atlas (A272, A274;
   ticks: expression-matched genes), and of three states over the atlases (A275).
E. Phase and volume of the fine cell types of five organs (A437).
F. The clock's wave in persons whose OTHER organs are loud or quiet (data/fig2_persons.csv, illustration of A336).
G. Person volume: leverage of half of a person's organs on the other half, over gene sets (A336, A367, A385b).

    python fig2.py
"""
import sys

import numpy as np
import pandas as pd
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D

import figdata as D
import paperfig as pf
from _common import BLUE, BROWN, CYAN, DATA, GREY, INK, LIGHT, OLIVE, ORANGE, PRESENTATION, PURPLE, GREEN, TAB, csv, save

sys.path.insert(0, str(PRESENTATION / "scripts"))
from _systems import COLOR, gtex_system  # noqa: E402

SHORT = {"Adipose - Subcutaneous": "fat, subcutaneous", "Adipose - Visceral (Omentum)": "fat, visceral", "Adrenal Gland": "adrenal",
         "Artery - Aorta": "aorta", "Artery - Coronary": "coronary artery", "Artery - Tibial": "tibial artery", "Breast - Mammary Tissue": "breast",
         "Colon - Sigmoid": "colon, sigmoid", "Colon - Transverse": "colon, transverse", "Esophagus - Gastroesophageal Junction": "oesophagus, junction",
         "Esophagus - Mucosa": "oesophagus, mucosa", "Esophagus - Muscularis": "oesophagus, muscle", "Heart - Atrial Appendage": "heart, atrium",
         "Heart - Left Ventricle": "heart, ventricle", "Kidney - Cortex": "kidney", "Muscle - Skeletal": "skeletal muscle", "Nerve - Tibial": "tibial nerve",
         "Skin - Not Sun Exposed (Suprapubic)": "skin, covered", "Skin - Sun Exposed (Lower leg)": "skin, sun-exposed", "Whole Blood": "blood"}


def wave_panel(ax, ax_v):
    w, gain = pd.read_csv(DATA / "fig2_waves.csv"), D.gain_table().gain.sort_values(ascending=False)
    fit, bins = w[w.kind == "fit"].set_index("tissue"), w[w.kind == "bin"]
    x = np.linspace(0, 24, 193)
    rows = [fit.amplitude[t] * np.cos(2 * np.pi * (x - fit.crest_h[t]) / 24) for t in gain.index]
    cols = [COLOR[gtex_system(t)] for t in gain.index]
    pts = [(bins[bins.tissue == t].hour, bins[bins.tissue == t].value) for t in gain.index]
    base = pf.waves(ax, x, rows, labels=[SHORT.get(t, t.lower()) for t in gain.index], colors=cols, step=1.0, scale=0.55, fill=0.32, points=pts, lw=0.9)
    for lab, c in zip(ax.get_yticklabels(), cols):
        lab.set_color(c)
    ax.set(xlabel="hour of death [h]", ylim=(-1.2, len(base) + 0.6))
    ax.set_xticks([0, 6, 12, 18, 24])
    crest = fit.crest_h[gain.index[:-2]].median()
    ax.axvline(crest, color=INK, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax_v.hlines(base, 0, gain, color=cols, lw=0.8, alpha=0.6)
    ax_v.scatter(gain, base, s=17, color=cols, linewidths=0, zorder=3, clip_on=False)
    ax_v.set(xlim=(0, 3.5), xlabel="volume, read\nwithout hours")
    ax_v.set_xticks([0, 1, 2, 3])
    ax_v.set_yticks([])
    ax_v.spines["left"].set_visible(False)


def half_face(ax, rmax, rings=(), hours=(-6, -3, 0, 3, 6)):
    t = np.linspace(-np.pi / 2, np.pi / 2, 181)
    for r in rings:
        ax.plot(r * np.sin(t), r * np.cos(t), color="#e2e2e2", lw=0.5, zorder=0)
    ax.plot(rmax * np.sin(t), rmax * np.cos(t), color=LIGHT, lw=0.7, zorder=0)
    for h in hours:
        x, y = pf.on_clock(h, rmax)
        ax.plot([0, x], [0, y], color="#e8e8e8", lw=0.5, zorder=0)
        x, y = pf.on_clock(h, rmax * 1.09)
        ax.text(x, y, f"{h:+d} h" if h else "0", ha="center", va="center", fontsize=pf.small(), color=GREY)
    ax.set(xlim=(-rmax * 1.16, rmax * 1.16), ylim=(-0.05 * rmax, rmax * 1.16))
    ax.set_aspect("equal")
    ax.axis("off")


def organ_compass(ax):
    m = D.organ_map().sort_values("untimed_gain", ascending=False)
    half_face(ax, 2.35, rings=(1, 2))
    ax.set_ylim(-0.42, 2.35 * 1.16)
    x, y = pf.on_clock(-m.untimed_off_h, m.untimed_gain)  # later peaks clockwise
    cols = [COLOR[s] for s in m.system]
    for a, b, c in zip(x, y, cols):
        ax.plot([0, a], [0, b], color=c, lw=0.8, alpha=0.75, solid_capstyle="round", zorder=2)
    ax.scatter(x, y, s=14, color=cols, linewidths=0.3, edgecolors="white", zorder=3)
    ax.text(-2.55, -0.24, "earlier", ha="center", va="top", fontsize=pf.small(), color=GREY)
    ax.text(2.55, -0.24, "later", ha="center", va="top", fontsize=pf.small(), color=GREY)
    for r in (1, 2):
        ax.text(r, -0.07, f"{r}", ha="center", va="top", fontsize=pf.small(), color=GREY)
    ax.text(1.5, -0.30, "volume [fold]", ha="center", va="top", fontsize=pf.small(), color=GREY)
    ax.text(0.62, 0.62, "brain", ha="left", va="center", color=COLOR["brain, eye"])
    h = [Line2D([], [], ls="", marker="o", ms=3.4, color=c, mew=0, label=s) for s, c in COLOR.items()]
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0.93, 1.02), handletextpad=0.1, labelspacing=0.3, fontsize=pf.small())


def origin_of_volume(axs):
    comp = D.composition()[0]
    pre = D.premrna()
    pre = pre[0] if isinstance(pre, tuple) else pre
    fold = lambda v: np.exp(v - np.mean(v))
    data = [("cell mix", fold(np.log(comp.G)), fold(np.log(comp.sqrtS)), comp.index),
            ("pre-mRNA", fold(pre.volume_premrna), fold(pre.volume_mrna), pre.index)]
    lim = (0.32, 2.1)
    for ax, (title, x, y, names) in zip(axs, data):
        ax.plot(lim, lim, color=GREY, lw=0.6, ls="--", zorder=0)
        ax.scatter(x, y, s=13, color=[COLOR[gtex_system(t)] for t in names], linewidths=0, zorder=3)
        ax.set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel=("volume predicted from\nthe cell mix [fold]", "volume in\npre-mRNA [fold]")[title == "pre-mRNA"])
        ax.set_title(title, pad=2)
        for a in (ax.xaxis, ax.yaxis):
            a.set_major_locator(pf_fixed([0.5, 1, 2]))
            a.set_major_formatter(lambda v, _: f"{v:g}")
            a.set_minor_locator(pf_fixed([]))
        ax.set_box_aspect(1)
    axs[0].set_ylabel("volume in mRNA [fold]")
    axs[1].tick_params(labelleft=False)


def pf_fixed(values):
    from matplotlib.ticker import FixedLocator
    return FixedLocator(values)


def sharing(ax):
    s = D.sharing_atlas()
    names = {"organ_breast": "breast", "lung_hlca": "lung", "heart": "heart", "organ_optic_nerve": "optic nerve", "kong_colon": "colon (1)",
             "organ_colon": "colon (2)", "kong_ileum": "ileum"}
    k = D.classes()
    rows = []
    for a, n in names.items():
        q = s[s.atlas == a].set_index("klass")
        rows.append((n, q.clock["SV_X"], q.clock["LY_X"], q.matched_median["SV_X"], q.matched_median["LY_X"]))
    q = k.set_index(["gene_class", "klass"]).sharing
    m = (q["matched", "SV_X"], q["matched", "LY_X"])
    for g, n in (("gc_target", "cortisol genes"), ("immediate_early", "stress genes")):
        rows.append((n, q[g, "SV_X"], q[g, "LY_X"], *m))
    y = np.r_[np.arange(len(rows), 2, -1) + 0.0, [1.35, 0.35]]
    for (n, sv, ly, _, _), yy in zip(rows, y):
        ax.plot([ly, sv], [yy, yy], color="#cfcfcf", lw=2.2, solid_capstyle="round", zorder=1)
        ax.plot([sv], [yy], "o", ms=4.6, color=BROWN, mew=0, zorder=3)
        ax.plot([ly], [yy], "o", ms=4.6, color=CYAN, mew=0, zorder=3)
    lo, hi = np.min([r[3:] for r in rows]), np.max([r[3:] for r in rows])
    ax.axvspan(lo, hi, color=GREY, alpha=0.2, lw=0, zorder=0)
    ax.text((lo + hi) / 2, -0.12, "matched genes", ha="center", va="bottom", color="#6a6a6a", fontsize=pf.small())
    ax.axhline(2.18, color=LIGHT, lw=0.6)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.tick_params(axis="y", length=0)
    ax.set(xlim=(0, 0.66), ylim=(-0.35, len(rows) + 0.7), xlabel="state shared with the tissue's other cells [|r|]")
    h = [Line2D([], [], ls="", marker="o", ms=4, color=BROWN, mew=0, label="stromal, vascular"),
         Line2D([], [], ls="", marker="o", ms=4, color=CYAN, mew=0, label="lymphocytes")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.8, handletextpad=0.2, handlelength=1.0)


FAMILY = {"stromal-vascular": BROWN, "parenchyma/epithelial": PURPLE, "myeloid/blood": ORANGE, "lymphocyte": CYAN}


def cell_types(ax):
    organs = ["lung", "heart", "colon", "kidney", "liver"]
    t = D.celltypes(organs)
    t = t[0] if isinstance(t, tuple) else t
    rng = np.random.default_rng(3)
    for i, organ in enumerate(organs):
        q, y = t[t.organ == organ], len(organs) - 1 - i
        ax.plot([q.companion_q05.median(), q.companion_q95.median()] * np.array([-1, -1]), [y, y], color=GREY, alpha=0.22, lw=11, solid_capstyle="butt", zorder=0)
        ax.scatter(-q.offset_h, y + rng.uniform(-0.27, 0.27, len(q)), s=20 * np.exp(q.log_gain).clip(0.25, 2.5), color=[FAMILY[f] for f in q.family], linewidths=0.3,
                   edgecolors="white", zorder=3)
    ax.axvline(0, color=GREY, lw=0.6, ls="--", zorder=1)
    ax.set_yticks(range(len(organs)), organs[::-1])
    ax.tick_params(axis="y", length=0)
    ax.set(xlim=(-6.2, 6.2), ylim=(-0.55, len(organs) - 0.45), xlabel="phase of a cell type in its organ [h]")
    ax.set_xticks([-6, -3, 0, 3, 6])
    h = [Line2D([], [], ls="", marker="o", ms=4, color=c, mew=0, label=n) for n, c in
         (("stromal, vascular", BROWN), ("epithelial, parenchyma", PURPLE), ("myeloid", ORANGE), ("lymphocyte", CYAN))]
    h.append(Line2D([], [], ls="-", lw=6, color=GREY, alpha=0.22, label="random genes", solid_capstyle="butt"))
    h.append((Line2D([], [], ls="", marker="o", ms=2.4, color=GREY, mew=0), Line2D([], [], ls="", marker="o", ms=5.6, color=GREY, mew=0)))
    ax.legend(h, [*(x.get_label() for x in h[:-1]), "quiet, loud"], handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)}, loc="lower left", bbox_to_anchor=(-0.22, 1.0),
              ncol=2, columnspacing=0.8, handletextpad=0.6, handlelength=1.1, labelspacing=0.25, fontsize=pf.small())


def persons(ax):
    p = pd.read_csv(DATA / "fig2_persons.csv")
    x = np.linspace(0, 24, 193)
    for g, col, z in (("loud", BLUE, 4), ("quiet", "#9ec5e2", 3)):
        q = p[p.group == g]
        f, b = q[q.kind == "fit"].iloc[0], q[q.kind == "bin"]
        ax.plot(x, f.value * np.cos(2 * np.pi * (x - f.crest_h) / 24), color=col, lw=1.6, zorder=z)
        ax.errorbar(b.hour, b.value, yerr=b["sem"], fmt="o", ms=3.4, color=col, mew=0, elinewidth=0.8, zorder=z + 1)
    ax.axhline(0, color=LIGHT, lw=0.5, zorder=0)
    ax.text(14.6, 1.15, "loud in their\nother organs", color=BLUE, ha="left", va="center")
    ax.text(5.2, -0.95, "quiet in their\nother organs", color="#5e9ac6", ha="left", va="center")
    ax.set(xlim=(0, 24), ylim=(-1.75, 1.75), xlabel="hour of death [h]", ylabel="clock of the held-out\norgan [relative]")
    ax.set_xticks([0, 6, 12, 18, 24])
    ax.set_yticks([-1, 0, 1])


def leverage(ax):
    summary, draws = D.person_volume()
    s = summary.set_index(["dataset", "readout"]).value
    pick = [("sudden deaths", "human fast deaths", "core"), ("violent deaths", "human violent deaths", "core"), ("sheep", "sheep", "14 genes")]
    rows, obs, nulls = [], [], {"matched": [], "responsive": []}
    for name, key, read in pick:
        d = draws[key]
        col = next((c for c in ("readout", "gene_set") if c in d.columns), None)
        if col is not None:
            d = d[d[col] == read]
        val = next(c for c in ("leverage", "leverage_h1") if c in d.columns)
        rows.append(name)
        obs.append(s[key, read])
        for fam in nulls:
            nulls[fam].append(d[d.kind.astype(str).str.startswith(fam[:5])][val].to_numpy())
        print(name, len(nulls["matched"][-1]), np.quantile(nulls["matched"][-1], 0.95).round(3), np.quantile(nulls["responsive"][-1], 0.95).round(3))
    pf.null_strip(ax, rows, obs, nulls, colors=[BLUE] * 3, ms=5.5)
    h = [Line2D([], [], ls="", marker="D", ms=4.5, color=BLUE, mew=0, label="clock genes"), Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[0], mew=0, label="matched"),
         Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[1], mew=0, label="stress genes"), Line2D([], [], ls="", marker="|", ms=6, mew=1, color=pf.NULL_GREYS[1], label="95 %")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.42, 1.0), ncol=2, columnspacing=0.7, handletextpad=0.1, labelspacing=0.25, fontsize=pf.small())
    ax.set(xlabel="agreement between two halves\nof a person's organs in volume")
    ax.set_xticks([0, 0.4, 0.8])


def main():
    pf.use_style("journal")
    lay = pf.Layout(["AAAAAVBBBBBB", "AAAAAVCCCCCC", "AAAAAVDDDDDD", "EEEEFFFFGGGG"], width=pf.DOUBLE_COLUMN,
                    row_heights=[42, 31, 41, 38], hgap=5, wgap=3, col_ratios=[1, 1, 1, 1, 1, 0.8, 1, 1, 1, 1, 1, 1])
    a = lay.axes
    wave_panel(a["A"], a["V"])
    a["V"].set_ylim(a["A"].get_ylim())
    organ_compass(a["B"])
    c = lay.subgrid("C", 1, 2, wgap=3)
    origin_of_volume(c[0])
    sharing(a["D"])
    cell_types(a["E"])
    persons(a["F"])
    leverage(a["G"])
    fig = lay.finalize(skip=("V",))
    save(fig, "fig2")


if __name__ == "__main__":
    main()
