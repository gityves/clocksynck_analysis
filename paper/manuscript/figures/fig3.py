"""Figure 3. Louder organs follow body time more closely: organs differ in how strongly the drive reaches them, not in
their own noise.

A. Every fifth of 27 GTEx tissues by volume as a compass to scale (needle = sqrt S, disc radius = sqrt(2 psi), cone half-angle
   theta with coupling = cos^2 theta), and both quantities for all 27 (A104 / A294b).
B. Coupling against volume per organ in four mammals (A383, A394). Curve: coupling if every organ of the species had the
   species' median own noise (a guide, not a fit).
C. Spearman rho of B against 200 matched and 200 responsive gene sets (A383, A394).
D. Own clock noise against squared volume in 33 baboon organs with recorded times (A395); lines of slope 0 and 1.
E. The same slope for 109 rhythmic output programmes and for the clock with its 90 % interval (A407).
F. Human muscle after three days of behaviour shifted by 12 h, relative to before: clock (core loop, 14 genes) and 1,587
   rhythmic output genes (A257, A261); sectors: 90 % intervals.
G. Clock amplitude kept by mouse tissues fed at the wrong time against the weight of the feeding drive in the tissue
   (A322, A324); curve: two opposed drives adding up.
H. Amplitude kept by the mouse liver without a feeding rhythm, and what is expected if drives simply add (A297).

    python fig3.py
"""
import sys

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon, Wedge

import figdata as D
import paperfig as pf
from _common import BLUE, GREY, INK, LIGHT, ORANGE, PRESENTATION, csv, save

sys.path.insert(0, str(PRESENTATION / "scripts"))
from _systems import COLOR, baboon_system, gtex_system  # noqa: E402

REF = pf.REFERENCE
GUT = ("abomasum", "cecum", "colon", "duodenum", "ileum", "jejunum", "omasum", "rectum", "reticulum", "rumen", "liver", "pancreas", "stomach")
FAT = ("adipose", "ewat", "iwat", "bat", "skin", "mammary")


def system(species, name):
    if species == "human":
        return gtex_system(name)
    if species == "baboon":
        return baboon_system(name)
    n = name.lower()
    for key, words in (("digestive", GUT), ("adipose, skin, breast", FAT), ("cardiovascular", ("heart", "artery")), ("endocrine", ("adrenal", "thyroid"))):
        if any(w in n for w in words):
            return key
    return "other"


def scale_picture(ax, ax_all):
    """Every fifth organ from loud to quiet as a compass to scale, above the volume and own noise of all 27."""
    o = D.own_vs_shared().sort_values("S", ascending=False)
    names = {0: "oesophagus", 5: "coronary artery", 10: "liver", 15: "stomach", 20: "pituitary", 25: "testis"}
    ax.axis("off")
    ax.set(xlim=(-1.6, 26.6), ylim=(0, 1))
    trans = ax.get_xaxis_transform()
    for k, name in names.items():
        r = o.iloc[k]
        needle, disc, col = np.sqrt(r.S), np.sqrt(r.own2psi), COLOR[gtex_system(o.index[k])]
        tr = pf.at(ax, k, 0.24, 15, trans)
        ax.add_patch(Polygon([(0, 0), (-disc, needle), (disc, needle)], closed=True, fc=BLUE, alpha=0.13, lw=0, transform=tr, zorder=1, clip_on=False))
        ax.add_patch(Circle((0, needle), disc, fc="none", ec=REF, lw=1.3, transform=tr, zorder=2, clip_on=False))
        for side in (-1, 1):
            ax.plot([0, side * disc], [0, needle], color=BLUE, lw=0.7, ls=(0, (3, 2)), transform=tr, zorder=2, clip_on=False)
        ax.plot([0, 0], [0, needle], color=BLUE, lw=2.4, solid_capstyle="round", transform=tr, zorder=4, clip_on=False)
        pf.compass_origin(ax, tr, ms=3.2)
        ax.text(k, 0.10, name, ha="center", va="top", color=col, transform=trans)
        if k == 0:
            ax.annotate("volume", (0, 0.52 * needle), xycoords=tr, xytext=(-2.05, 0.75), textcoords=tr, color=BLUE, ha="center", va="center",
                        arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6, shrinkB=1), annotation_clip=False)
            ax.annotate("own noise", (disc * 0.72, needle + disc * 0.70), xycoords=tr, xytext=(2.0, needle + 2.05), textcoords=tr, color=REF, ha="left", va="center",
                        arrowprops=dict(arrowstyle="-", color=REF, lw=0.6, shrinkB=0), annotation_clip=False)
            ax.annotate("coupling:\nnarrow cone", (0.42, 1.05), xycoords=tr, xytext=(1.75, 0.55), textcoords=tr, color=INK, ha="left", va="center",
                        arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkB=0), annotation_clip=False)
    x = np.arange(len(o))
    ax_all.plot(x, np.sqrt(o.S), "-o", color=BLUE, ms=3.4, mew=0, lw=1.0, zorder=3)
    ax_all.plot(x, np.sqrt(o.own2psi), "-o", color=REF, ms=3.4, mew=0, lw=1.0, zorder=2)
    ax_all.text(26.9, np.sqrt(o.S.iloc[-1]), "volume", color=BLUE, ha="left", va="center")
    ax_all.text(26.9, np.sqrt(o.own2psi.iloc[-1]), "own noise", color=REF, ha="left", va="center")
    ax_all.set(xlim=(-1.6, 26.6), ylim=(0, 3.5), xlabel="27 organs, loud to quiet", ylabel="[relative]")
    ax_all.set_xticks([])
    ax_all.set_yticks([0, 1, 2, 3])


def species(axs):
    tabs, per = D.species_tables()
    for ax, k in zip(axs, ("human", "baboon", "sheep", "mouse")):
        p = per[k]
        t = tabs[k].loc[list(p if isinstance(p, list) or not hasattr(p, "index") else p.index if getattr(p, "dtype", None) != bool else p[p].index)]
        x, c = t.own_amplitude, t.coupling
        ok = c > 0.02
        noise = np.median(x[ok] ** 2 * (1 - c[ok]) / c[ok])
        g = np.linspace(0, x.max() * 1.08, 200)
        ax.plot(g, g ** 2 / (g ** 2 + noise), color=GREY, lw=0.9, zorder=1)
        ax.scatter(x, c, s=13, color=[COLOR[system(k, n)] for n in t.index], linewidths=0.3, edgecolors="white", zorder=3)
        ax.set(xlim=(0, x.max() * 1.1), ylim=(-0.03, 1.03))
        ax.set_yticks([0, 0.5, 1])
        ax.set_title(k, pad=2)
        ax.tick_params(labelleft=ax is axs[0])
    axs[0].set_ylabel("coupling to body time")
    h = [Line2D([], [], ls="", marker="o", ms=3.4, color=c, mew=0, label=n) for n, c in COLOR.items() if n != "brain, eye"]
    leg = axs[0].legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 1.13), ncol=5, columnspacing=1.2, handletextpad=0.1, fontsize=pf.small())
    leg.set_in_layout(False)
    axs[0].set_xlabel(" ")
    t = axs[1].text(1.06, -0.13, "organ volume", transform=axs[1].transAxes, ha="center", va="top")
    t.set_in_layout(False)


def rho_strip(ax):
    tabs, per = D.species_tables()
    from scipy.stats import spearmanr
    rows, obs, nulls = ["human", "baboon", "sheep", "mouse"], [], {"matched genes": [], "stress genes": []}
    for k in rows:
        p = per[k]
        idx = list(p if isinstance(p, list) or not hasattr(p, "index") else p.index if getattr(p, "dtype", None) != bool else p[p].index)
        t = tabs[k].loc[idx]
        obs.append(spearmanr(t.own_amplitude, t.coupling)[0])
        d = D.rho_distribution(k, per[k])
        nulls["matched genes"].append(d[d.family == "matched"].rho.to_numpy())
        nulls["stress genes"].append(d[d.family == "responsive"].rho.to_numpy())
    print("rho", dict(zip(rows, np.round(obs, 3))))
    pf.null_strip(ax, rows, obs, nulls, colors=[BLUE] * 4, ms=5.5, s=1.6)
    ax.axvline(0, color=LIGHT, lw=0.6, zorder=0)
    ax.set(xlim=(-0.95, 0.95), xlabel="volume and coupling, rank correlation")
    ax.set_xticks([-0.5, 0, 0.5])
    h = [Line2D([], [], ls="", marker="D", ms=4.5, color=BLUE, mew=0, label="clock"),
         Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[0], mew=0, label="matched genes"),
         Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[1], mew=0, label="stress genes"),
         Line2D([], [], ls="", marker="|", ms=7, mew=1.0, color=pf.NULL_GREYS[1], label="95 %")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.12, 1.0), ncol=4, columnspacing=0.7, handletextpad=0.1, fontsize=pf.small())


def baboon_noise(ax):
    b = D.baboon_noise()[0]
    x, y = b.amp_corr ** 2, b.psi_corr
    ax.scatter(x, y, s=13, color=[COLOR[baboon_system(k)] for k in b.index], linewidths=0.3, edgecolors="white", zorder=3)
    slope, inter = np.polyfit(np.log(x), np.log(y), 1)
    g = np.array([x.min() / 1.15, x.max() * 1.15])
    mx, my = np.exp(np.log(x).mean()), np.exp(np.log(y).mean())
    for s, ls, lab in ((0, (0, (1, 1.2)), "same noise in every organ"), (1, (0, (4, 2)), "noise grows with volume")):
        ax.plot(g, my * (g / mx) ** s, color=GREY, lw=1.0, ls=ls, zorder=1, label=lab)
    ax.plot(g, np.exp(inter) * g ** slope, color=INK, lw=1.4, zorder=2)
    print("baboon slope", round(slope, 3))
    ax.set(xscale="log", yscale="log", xlabel="squared volume", ylabel="organ's own noise", xlim=g, ylim=(y.min() / 1.35, y.max() * 1.6))
    ax.text(g[1] * 1.04, my, "same\nnoise", color=GREY, ha="left", va="center", fontsize=pf.small())
    ax.text(g[1] * 0.97, y.max() * 1.45, "noise grows with volume", color=GREY, ha="right", va="center", fontsize=pf.small())
    ax.set_yticks([0.5, 1, 2, 4])
    ax.set_xticks([1, 3, 10])
    for a in (ax.xaxis, ax.yaxis):
        a.set_minor_formatter(lambda v, _: "")
        a.set_major_formatter(lambda v, _: f"{v:g}")


def CLOCK_SLOPE(clock):
    """(estimate, lo, hi) of the clock's slope from the stored test row."""
    r = clock.iloc[0] if getattr(clock, "ndim", 1) == 2 else clock
    names = {str(k): k for k in r.index}
    est = next(r[names[k]] for k in ("b_t", "clock", "estimate", "value") if k in names)
    lo, hi = (next(r[names[k]] for k in names if k.startswith(p)) for p in ("lo", "hi"))
    return float(est), float(lo), float(hi)


def programmes(ax):
    c7, clock, _ = D.programme_slopes()
    est, lo, hi = CLOCK_SLOPE(clock)
    pf.null_strip(ax, [""], [est], {"outputs": [c7.b_t]}, colors=[BLUE], ms=6.5, q=0.05, s=7, jitter=0.42)
    ax.plot([lo, hi], [0, 0], color=BLUE, lw=1.5, solid_capstyle="round", zorder=4)
    for v, lab in ((0, "same noise"), (1, "grows with\nvolume")):
        ax.axvline(v, color=GREY, lw=0.8, ls="--", zorder=0)
        ax.text(v, 1.02, lab, transform=ax.get_xaxis_transform(), ha="center", va="bottom", color=GREY, fontsize=pf.small())
    ax.text(est, 0.13, "clock", color=BLUE, ha="center", va="bottom")
    ax.text(float(c7.b_t.quantile(0.05)), 0.3, "5 %", color="#7a7a7a", ha="center", va="bottom", fontsize=pf.small())
    ax.text(0.74, -0.47, "109 output programmes", color="#7a7a7a", ha="center", va="top", fontsize=pf.small())
    ax.set(xlim=(-0.12, 1.3), ylim=(-0.62, 0.55), xlabel="growth of own noise with volume [slope]")
    ax.set_xticks([0, 0.5, 1])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)


def shifted_men(ax):
    s, _, o = D.nightshift()
    pf.clockface(ax, rmax=1.12, unit_ring=1.0, ticks=(0, 6, 12, 18), labels=False)
    core, all14 = s.loc["core loop"], s.loc["14 genes"]
    out = o
    items = [(0, 1.0, None, None, pf.REFERENCE), (-out["shift_h"], out["ratio"], -out["shift_hi"], -out["shift_lo"], ORANGE),
             (-all14.shift_h, all14.excursion_ratio, -all14.shift_hi90, -all14.shift_lo90, "#7fb2d9"),
             (-core.shift_h, core.excursion_ratio, -core.shift_hi90, -core.shift_lo90, BLUE)]
    for h, r, lo, hi, col in items:
        r = float(r)
        if lo is not None:
            ax.add_patch(Wedge((0, 0), r, 90 - 15 * float(hi), 90 - 15 * float(lo), fc=col, alpha=0.18, lw=0, zorder=1))
        x, y = pf.on_clock(float(h), r)
        ax.plot([0, x], [0, y], color=col, lw=2.2, solid_capstyle="round", zorder=4)
        ax.plot([x], [y], "o", ms=4, color=col, mew=0, zorder=5)
    ax.plot([0], [0], "o", ms=3.4, mfc="white", mec=INK, mew=0.7, zorder=6)
    ax.text(0, 1.2, "before", ha="center", va="bottom", color=pf.REFERENCE)
    ax.text(0, -1.2, "where sleep and\nmeals moved (12 h)", ha="center", va="top", color=GREY)
    ax.text(-0.55, 0.62, "clock", ha="right", va="center", color=BLUE)
    ax.text(0.24, -0.62, "output\ngenes", ha="left", va="center", color=ORANGE)
    ax.set_title("human muscle", pad=2)
    ax.set(xlim=(-1.6, 1.35), ylim=(-1.62, 1.42))


def two_drives(ax):
    manella = D.feeding()[0]
    xin = csv("exploratory/A322_conflicting_drives/output/xin/ratios.csv").set_index("tissue")
    b = np.linspace(0, 1, 201)
    ax.plot(b, np.abs(1 - b + b * np.exp(1j * 2 * np.pi * 11.35 / 24)), color=GREY, lw=1.1, zorder=1)
    names = {"Liver": "liver", "WAT": "fat", "Lung": "lung", "liver": "liver", "heart": "heart", "kidney": "kidney", "VAT": "fat"}
    col = {"liver": COLOR["digestive"], "fat": COLOR["adipose, skin, breast"], "lung": COLOR["other"], "heart": COLOR["cardiovascular"], "kidney": COLOR["other"]}
    place = {"Liver": (6, 0, "left"), "WAT": (5, -5, "left"), "Lung": (5, 5, "left"), "liver": (6, -1, "left"), "heart": (-6, -2, "right"),
             "kidney": (4, 6, "left"), "VAT": (-6, -1, "right")}
    for t, mk in ((manella, "s"), (xin, "o")):
        for k, r in t.iterrows():
            c = col[names[k]]
            ax.plot([r.b, r.b], [r.amp_lo90, r.amp_hi90], color=c, lw=0.9, zorder=2)
            ax.plot([r.b], [r.amp_ratio], mk, ms=4.6, color=c, mec="white", mew=0.4, zorder=3)
            dx, dy, ha = place[k]
            ax.annotate(names[k], (r.b, r.amp_ratio), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center", color=c, fontsize=pf.small())
    ax.set(xlim=(0, 1), ylim=(0, 1.02), xlabel="drive that sets the tissue", ylabel="clock amplitude kept")
    ax.set_xticks([0, 0.5, 1], ["light\nonly", "both\nequally", "food\nonly"])
    ax.set_title("mice fed at the wrong time", pad=2)
    h = [Line2D([], [], ls="", marker=m, ms=4, color=GREY, mew=0, label=n) for m, n in (("s", "study 1"), ("o", "study 2"))]
    h.append(Line2D([], [], color=GREY, lw=1.1, label="drives add"))
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.52, 1.0), handletextpad=0.4, labelspacing=0.25, fontsize=pf.small())
    ax.set_yticks([0, 0.5, 1])


def no_feeding(ax):
    t = D.feeding()[3].set_index("contrast")
    exp = t.loc[[i for i in t.index if "prediction" in i]].amp_ratio
    ax.axhspan(exp.min(), exp.max(), color=GREY, alpha=0.25, lw=0)
    ax.text(-0.52, exp.max() + 0.02, "expected if drives add", color=GREY, ha="left", va="bottom", fontsize=pf.small())
    for x, (key, col) in enumerate((("control", REF), ("observed", BLUE))):
        r = t.loc[[i for i in t.index if key in i][0]]
        ax.plot([x, x], [r.amp_lo90, r.amp_hi90], color=col, lw=1.2, zorder=2)
        ax.plot([x], [r.amp_ratio], "o", ms=6, color=col, mew=0, zorder=3)
    ax.set(xlim=(-0.6, 1.6), ylim=(0, 1.2), ylabel="clock amplitude kept")
    ax.set_xticks([0, 1], ["fed at\nnight", "fed without\nrhythm"])
    ax.set_yticks([0, 0.5, 1])
    ax.tick_params(axis="x", length=0)
    ax.set_title("mouse liver", pad=2)


def main():
    pf.use_style("journal")
    lay = pf.Layout(["AAAAAAAAAAAA", "VVVVVVVVVVVV", "BBBBBBBBBBBB", "CCCCDDDDEEEE", "FFFFGGGGGHHH"], width=pf.DOUBLE_COLUMN, row_heights=[34, 17, 34, 35, 41], hgap=4, wgap=3,
                    blank="A", align=[("A", "V")])
    a = lay.axes
    scale_picture(a["A"], a["V"])
    b = lay.subgrid("B", 1, 4, wgap=2.5)
    species(b[0])
    rho_strip(a["C"])
    baboon_noise(a["D"])
    programmes(a["E"])
    shifted_men(a["F"])
    two_drives(a["G"])
    no_feeding(a["H"])
    fig = lay.finalize(skip=("V",))
    save(fig, "fig3")


if __name__ == "__main__":
    main()
