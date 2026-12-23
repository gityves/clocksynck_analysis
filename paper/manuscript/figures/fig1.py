"""Figure 1. One person's organs can be read on their own shared clock, even when everyone was sampled in hospital hours.

A. Scheme: three persons sampled once at unknown hours; an organ's phase differs between persons, its phase relative to
   the person's other organs does not. No data.
B. Scheme: the reading of one compartment (needle = phase and volume, disc = own noise, coupling = cos^2 theta). No data.
C. Scheme: the seven ways a clock can leave its reference (pf.manifestation_icon). No data.
D. Phase of 40 GTEx tissues read from 111 donors who died between 08 and 18 h, times hidden, against the recorded-time
   map; every method in its best direction. Right: circular r, whole day and hospital hours. data/fig1_gtex_offsets.csv (A123, A123b; registered, best direction post hoc). Aggregates only.
E. Untimed against timed phase differences: 43 cell-type pairs of mouse colon, 6 of mouse aorta (A273, A279), 63 baboon
   tissues (A36, A41), the epithelium of the injured mouse colon (A21), two layers of living human skin (A37).
F. Known perturbations in mice: hepatocyte Bmal1 knockout (A111 H111.3, coupling per arm) and daytime feeding (A111
   H111.1, untimed shift; open circles: shift from recorded times).
G. Two tissues of one living person share a clock state, a tissue and a cell line do not, and the clock genes read the
   hour of death: clock genes against gene sets (A251, A255, A270). data/fig1_living_pairing_sets.csv,
   fig1_hour_of_death_sets.csv.
H. False claims in 150 simulated cohorts without a clock (A209).

    python fig1.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Circle, FancyArrowPatch, Polygon, Wedge

import paperfig as pf
from _common import (BLUE, DATA, EXP, GREY, INK, LIGHT, MANIFESTATION, ORANGE, PRESENTATION, PURPLE, GREEN, RED, csv, save)

import sys
sys.path.insert(0, str(PRESENTATION / "scripts"))
from _systems import COLOR  # noqa: E402

REF = pf.REFERENCE
ORGANS = [("heart", COLOR["cardiovascular"], -3.0), ("liver", COLOR["digestive"], -0.6), ("skin", COLOR["adipose, skin, breast"], 1.6),
          ("lung", COLOR["other"], 4.0)]
HOURS_SAMPLED = (3.0, 10.0, 17.5)


def dial(ax, tr, hours, color, length=0.8, lw=1.5):
    ax.add_patch(Circle((0, 0), 1, transform=tr, fc="white", ec=LIGHT, lw=0.7, zorder=2))
    for h in range(0, 24, 6):
        (x0, y0), (x1, y1) = pf.on_clock(h, 0.86), pf.on_clock(h, 1.0)
        ax.plot([x0, x1], [y0, y1], color=LIGHT, lw=0.6, transform=tr, zorder=3)
    x, y = pf.on_clock(hours, length)
    ax.plot([0, x], [0, y], color=color, lw=lw, solid_capstyle="round", transform=tr, zorder=4)
    ax.plot([0], [0], "o", ms=1.8, color=color, mew=0, transform=tr, zorder=5)


def person(ax, tr, color=GREY):
    ax.add_patch(Circle((0, 0.55), 0.32, transform=tr, fc=color, ec="none", zorder=3))
    ax.add_patch(Wedge((0, -0.62), 0.72, 0, 180, transform=tr, fc=color, ec="none", zorder=3))


def principle(ax):
    ax.axis("off")
    ax.set(xlim=(0, 1), ylim=(0, 1))
    xs, ys, r = [0.155, 0.27, 0.385, 0.50], [0.76, 0.455, 0.15], 15.5
    jitter = np.array([[-0.62, 0.05, 0.6, -0.1], [0.1, -0.6, -0.05, 0.62], [0.6, 0.55, -0.62, -0.68]])
    for j, (name, col, _) in enumerate(ORGANS):
        ax.text(xs[j], 0.985, name, ha="center", va="top", color=col)
    for i, h in enumerate(HOURS_SAMPLED):
        person(ax, pf.at(ax, 0.035, ys[i] - 0.01, 8.5))
        for j, (_, col, off) in enumerate(ORGANS):
            dial(ax, pf.at(ax, xs[j], ys[i], r), h + off + jitter[i, j], col)
    ax.add_patch(FancyArrowPatch((0.575, 0.455), (0.655, 0.455), arrowstyle="-|>", mutation_scale=9, color=INK, lw=1.0))
    cx, cy, R = 0.83, 0.43, 43
    tr = pf.at(ax, cx, cy, R)
    ax.add_patch(Circle((0, 0), 1, transform=tr, fc="white", ec=LIGHT, lw=0.8, zorder=1))
    ax.plot([0, 0], [0, 1.0], color=INK, lw=0.8, ls=(0, (2, 2)), transform=tr, zorder=2)
    for j, (name, col, off) in enumerate(ORGANS):
        x, y = pf.on_clock(off, 0.74)
        ax.plot([0, x], [0, y], color=col, lw=2.0, solid_capstyle="round", transform=tr, zorder=4)
        for i in range(3):
            px, py = pf.on_clock(off + jitter[i, j], 0.88)
            ax.plot([px], [py], "o", ms=2.8, color=col, mec="white", mew=0.3, transform=tr, zorder=5)
    ax.plot([0], [0], "o", ms=3.4, mfc="white", mec=INK, mew=0.7, transform=tr, zorder=6)
    ax.text(cx, 0.985, "person's own time", ha="center", va="top")
    ax.text(cx, 0.845, "body time", ha="center", va="bottom", fontsize=pf.small(), color=INK)
    ax.text(cx, 0.0, "one dot per person", ha="center", va="bottom", fontsize=pf.small(), color=GREY)


def reading(ax):
    ax.set(xlim=(-0.55, 1.15), ylim=(-0.12, 1.36))
    ax.set_aspect("equal")
    ax.axis("off")
    h, z, r = 2.0, 0.95, 0.30
    ax.annotate("", xy=(0, 1.32), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color="#9A9A9A", lw=0.7, ls=(0, (2, 2)),
                                                                 mutation_scale=7))
    x, y = pf.on_clock(h, z)
    a = 90 - 360 * h / 24
    nx, ny = np.sin(np.radians(a)), -np.cos(np.radians(a))
    ax.add_patch(Polygon([(0, 0), (x + r * nx, y + r * ny), (x - r * nx, y - r * ny)], closed=True, fc=BLUE, alpha=0.14, lw=0, zorder=1))
    ax.plot([0, x - r * nx], [0, y - r * ny], color=INK, lw=0.7, ls=(0, (3, 2)))
    pf.compass_state(ax, h, z, r, BLUE, persons=30, lw=2.0, ms=4)
    ax.add_patch(Arc((0, 0), 0.5, 0.5, theta1=a, theta2=90, color=INK, lw=0.7))
    ax.text(-0.05, 0.30, "phase", ha="right", va="center")
    ux, uy = np.cos(np.radians(a)), np.sin(np.radians(a))
    ax.annotate("volume", (0.62 * z * ux, 0.62 * z * uy), xytext=(-0.09, 0.62), ha="right", va="center", color=BLUE,
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6, shrinkB=1), zorder=8)
    px, py = x + r * uy, y - r * ux
    ax.plot([x, px], [y, py], color=INK, lw=0.8, zorder=6)
    ax.plot([0, px], [0, py], color=INK, lw=0.7, ls=(0, (3, 2)))
    hyp = np.degrees(np.arctan2(py, px))
    ax.add_patch(Arc((0, 0), 0.92, 0.92, theta1=hyp, theta2=a, color=INK, lw=0.7))
    am = np.radians((hyp + a) / 2)
    ax.text(0.54 * np.cos(am), 0.54 * np.sin(am), "θ", ha="center", va="center", fontsize=8)
    ax.text(px + 0.05, py - 0.03, "own noise", ha="left", va="top")
    ax.text(0.80, 0.24, "narrow cone:\nhigh coupling", ha="center", va="center")
    ax.text(0.80, 0.03, "coupling = cos²θ", ha="center", va="center", fontsize=pf.small(), color=GREY)
    ax.annotate("persons", (x + 0.05, y + 0.20), xytext=(x + 0.36, y + 0.37), ha="left", va="center", color=BLUE,
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6, shrinkB=1))
    ax.plot(0, 0, "o", ms=3.4, mfc="white", mec=INK, mew=0.7, zorder=7)
    ax.text(0.05, 1.33, "body time", ha="left", va="top", color=GREY)


GLOSS = {"steady": "nothing moves", "quieter": "weaker clock", "noisier": "looser clock", "shifted": "wrong hour", "reordered": "organs swap places",
         "detached": "ignores body time", "unpatterned": "no clock to read"}


def icons(ax):
    ax.axis("off")
    ax.set(xlim=(0, 1), ylim=(0, 1))
    n = len(pf.MANIFESTATIONS)
    for i, name in enumerate(pf.MANIFESTATIONS):
        x = (i + 0.5) / n
        col = "#A0A0A0" if name == "unpatterned" else MANIFESTATION[name]
        pf.manifestation_icon(ax, name, x, 0.12, col, r=29, transform=ax.transAxes)
        ax.text(x, 1.06, name, ha="center", va="top", color=INK)
        ax.text(x, 0.94, GLOSS[name], ha="center", va="top", color=GREY, fontsize=pf.small())


METHODS = [("clocksync", "clocksync", BLUE), ("chiral", "CHIRAL", ORANGE), ("cofe_clock", "CoFE", GREEN), ("cyclops", "CYCLOPS", PURPLE)]


def organ_maps(axs, ax_r):
    g = pd.read_csv(DATA / "fig1_gtex_offsets.csv")
    hosp, day = "hospital hours (08-18 h)", "whole day"
    lim = (-6.6, 6.6)
    for ax, (key, name, col) in zip(axs, METHODS):
        m = g[(g.method == key) & (g.design == hosp)].dropna(subset=["est_h"])
        ax.plot(lim, lim, color=GREY, lw=0.6, ls="--", zorder=0)
        ax.scatter(-m.truth_h, -m.est_h, s=9, color=col, linewidths=0, alpha=0.9, zorder=3, clip_on=False)
        ax.set(xlim=lim, ylim=lim)
        ax.set_xticks([-6, 0, 6])
        ax.set_yticks([-6, 0, 6])
        ax.set_box_aspect(1)
        ax.set_title(name, color=col, pad=2)
        ax.tick_params(labelleft=ax is axs[0])
    axs[0].set_ylabel("untimed phase [h]")
    label = axs[1].text(1.07, -0.19, "phase from recorded times [h]", transform=axs[1].transAxes, ha="center", va="top")
    label.set_in_layout(False)
    axs[0].set_xlabel(" ")  # keeps the room of the shared label
    r = g.drop_duplicates(["method", "design"]).set_index(["method", "design"]).circ_r_best
    place = {"clocksync": 0.95, "CoFE": 0.43, "CYCLOPS": 0.29, "CHIRAL": 0.145}
    for key, name, col in METHODS[::-1]:
        y, top = [r[key, day], r[key, hosp]], key == "clocksync"
        ax_r.plot([0, 1], y, "-o", color=col, lw=2.0 if top else 1.1, ms=4.5 if top else 3.2, mew=0, zorder=4 if top else 3)
        ax_r.text(1.1, place[name], name, color=col, va="center", ha="left")
    ax_r.set(xlim=(-0.15, 1.15), ylim=(0, 1.03), ylabel="agreement [circular r]")
    ax_r.set_xticks([0, 1], ["whole\nday", "hospital\nhours"])
    ax_r.spines["bottom"].set_visible(False)
    ax_r.tick_params(axis="x", length=0)


def untimed_timed(ax):
    d = pd.read_csv(DATA / "fig1_identity.csv")
    lim, ticks = (-13, 13), [-12, -6, 0, 6, 12]
    ax.plot(lim, lim, color=GREY, lw=0.6, ls="--", zorder=0)
    inj = csv("exploratory/WP0_integrity/output/a21_shift_without_lymphatic.csv").set_index("compartment")
    e = inj.loc[[k for k in inj.index if "epithelial" in k][0]]
    groups = [("baboon tissues", "baboon, 63 tissues", GREY, "o", 8), ("mouse colon cell types", "mouse colon, cell types", BLUE, "o", 9),
              ("mouse aorta cell types", "mouse aorta, cell types", RED, "o", 11)]
    handles = []
    for key, name, col, mk, s in groups:
        q = d[d.design == key]
        ax.scatter(-q.timed, -q.untimed, s=s, color=col, linewidths=0, alpha=0.85, zorder=3)
        handles.append(Line2D([], [], ls="", marker=mk, ms=3.2, color=col, mew=0, label=name))
    skin = d[d.design.str.contains("skin")].iloc[0]
    for x, y, xe, ye, col, name in (
            (-skin.timed, -skin.untimed, (skin.timed_lo, skin.timed_hi), (skin.untimed_lo, skin.untimed_hi), ORANGE, "human skin, two layers"),
            (-e.shift_h_timed, -e.shift_h_untimed, (e.shift_h_timed_lo, e.shift_h_timed_hi), (e.shift_h_untimed_lo, e.shift_h_untimed_hi), GREEN,
             "injured mouse colon")):
        ax.plot([-xe[0], -xe[1]], [y, y], color=col, lw=0.8, zorder=4)
        ax.plot([x, x], [-ye[0], -ye[1]], color=col, lw=0.8, zorder=4)
        ax.plot([x], [y], "D", ms=4, color=col, mec="white", mew=0.4, zorder=5)
        handles.append(Line2D([], [], ls="", marker="D", ms=3.2, color=col, mew=0, label=name))
    ax.set(xlim=lim, ylim=lim, xlabel="phase difference, timed [h]", ylabel="phase difference, untimed [h]")
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_box_aspect(1)
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.02, 1.04), handletextpad=0.1, labelspacing=0.25, fontsize=pf.small())


def perturbations(axs):
    """Which tissue changes, and how: coupling after a knockout, phase after mistimed feeding (open: recorded times)."""
    ko = csv("exploratory/A111_feeding_controls/output/a111_h111_3.csv")
    ko = ko[(ko.dataset == "manella2021") & (ko.variant == "primary") & ko.contrast.str.startswith("AL:")].set_index("target")
    feed = csv("exploratory/A111_feeding_controls/output/a111_h111_1.csv")
    feed = feed[(feed.dataset == "xin2021") & (feed.variant == "primary")].iloc[0]
    col = {"liver": COLOR["digestive"], "fat": COLOR["adipose, skin, breast"], "lung": COLOR["other"], "heart": COLOR["cardiovascular"], "kidney": COLOR["other"]}
    ax, rows = axs[0], [("Liver", "liver"), ("WAT", "fat"), ("Lung", "lung")]
    for y, (key, name) in zip((2, 1, 0), rows):
        r = ko.loc[key]
        ax.plot([r.c_ref, r.c_case], [y, y], color=LIGHT, lw=2.2, solid_capstyle="round", zorder=1)
        ax.plot([r.c_ref], [y], "o", ms=4.6, color=REF, mew=0, zorder=2)
        ax.plot([r.c_case], [y], "o", ms=4.6, color=col[name], mew=0, zorder=3)
    ax.set(xlim=(0.6, 1.0), ylim=(-0.6, 2.6), xlabel="coupling to body time")
    ax.set_xticks([0.6, 0.8, 1.0])
    ax.set_yticks([2, 1, 0], [n for _, n in rows])
    ax.set_title("liver clock deleted", pad=2)
    ax.text(ko.c_ref["Liver"], 2.36, "control", ha="center", va="bottom", color=REF, fontsize=pf.small())
    ax, rows = axs[1], [("liver", "liver"), ("VAT", "fat"), ("heart", "heart"), ("kidney", "kidney")]
    for y, (key, name) in zip((3, 2, 1, 0), rows):
        ax.plot([0, -feed[f"untimed_{key}"]], [y, y], color=LIGHT, lw=2.2, solid_capstyle="round", zorder=1)
        ax.plot([-feed[f"untimed_{key}"]], [y], "o", ms=4.6, color=col[name], mew=0, zorder=2)
        ax.plot([-feed[f"timed_{key}"]], [y], "o", ms=6.6, mfc="none", mec=INK, mew=0.8, zorder=3)
    ax.axvline(0, color=REF, lw=0.8, zorder=0)
    ax.set(xlim=(-11, 4.5), ylim=(-0.6, 3.6), xlabel="phase shift [h]")
    ax.set_xticks([-9, -6, -3, 0, 3])
    ax.set_yticks([3, 2, 1, 0], [n for _, n in rows])
    ax.set_title("fed at the wrong time", pad=2)
    ax.annotate("recorded\ntimes", (-feed["timed_liver"], 2.8), xytext=(-8.4, 1.15), ha="center", va="center", fontsize=pf.small(),
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.5, shrinkB=2))
    for ax in axs:
        ax.tick_params(axis="y", length=0)


def specificity(ax):
    p = pd.read_csv(DATA / "fig1_living_pairing_sets.csv")
    p = p[~p.core.astype(bool)]
    h = pd.read_csv(DATA / "fig1_hour_of_death_sets.csv")
    rows, obs, nulls = [], [], {"matched genes": [], "stress genes": []}
    for label, key in (("two skin layers", "H251.2a"), ("skin and fat", "surgical cohorts pooled"), ("two skin sites", "H251.1"), ("fat and its\ncell line (control)", "muther fat-lcl")):
        q = p[p.name == key]
        rows.append(label)
        obs.append(q[q.family == "clock"].value.iloc[0])
        nulls["matched genes"].append(q[q.family == "matched"].value)
        nulls["stress genes"].append(q[q.family == "responsive"].value)
    rows.insert(3, "hour of death")
    obs.insert(3, h[h.kind == "clock"].R.iloc[0])
    nulls["matched genes"].insert(3, h[h.kind == "matched"].R)
    nulls["stress genes"].insert(3, h[h.kind == "responsive"].R)
    pf.null_strip(ax, rows, obs, nulls, colors=[BLUE] * 5, ms=5.5)
    h = [Line2D([], [], ls="", marker="D", ms=4.5, color=BLUE, mew=0, label="clock genes"),
         Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[0], mew=0, label="matched genes"),
         Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[1], mew=0, label="stress genes"),
         Line2D([], [], ls="", marker="|", ms=6, mew=1.0, color=pf.NULL_GREYS[1], label="95 % of sets")]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(-0.42, 1.0), ncol=2, columnspacing=0.8, handletextpad=0.1, labelspacing=0.25, fontsize=pf.small())
    ax.set(xlim=(-0.12, 0.95), xlabel="agreement of clock states [r]")
    ax.set_xticks([0, 0.3, 0.6, 0.9])


def false_claims(ax):
    """150 simulated cohorts without a clock, one dot each; red: a clock claimed (A209 arm N, 30 cohorts per cell)."""
    t = csv("exploratory/A209_gate_companion/output/rates.csv")
    t = t[t.arm == "N"]
    alone, both = (int(round(30 * t[c].sum())) for c in ("claim_gate", "claim_matched"))
    ax.axis("off")
    ax.set_aspect("equal")
    xs, ys = np.meshgrid(np.arange(15), np.arange(10)[::-1])
    for y0, name, bad in ((14.0, "clock test alone", alone), (0.0, "with gene sets", both)):
        col = np.where(np.arange(150) < bad, RED, "#d9d9d9")
        ax.scatter(xs.ravel(), y0 + ys.ravel(), s=9, color=col, linewidths=0, clip_on=False)
        ax.text(7, y0 + 10.2, name, ha="center", va="bottom")
    ax.text(7, -1.6, "a dot: a simulated cohort\nwithout a clock", ha="center", va="top", fontsize=pf.small(), color=GREY)
    ax.text(7, -5.0, "red: a clock claimed", ha="center", va="top", fontsize=pf.small(), color=RED)
    ax.set(xlim=(-0.8, 14.8), ylim=(-6.8, 26.5))
    print("false claims", alone, both)


def main():
    pf.use_style("journal")
    lay = pf.Layout(["AAAAAAAAAAAABBBBBB", "CCCCCCCCCCCCCCCCCC", "DDDDDDDDDDDDDRRRR.", "EEEEEFFFFFGGGGGHHH"], width=pf.DOUBLE_COLUMN,
                    row_heights=[46, 25, 27, 42], hgap=5, wgap=3, blank="ABCH")
    a = lay.axes
    principle(a["A"])
    reading(a["B"])
    icons(a["C"])
    faces = lay.subgrid("D", 1, 4, wgap=2)
    organ_maps(faces[0], a["R"])
    untimed_timed(a["E"])
    f = lay.subgrid("F", 2, 1, hgap=5)
    perturbations(f[:, 0])
    specificity(a["G"])
    false_claims(a["H"])
    fig = lay.finalize(skip=("R",))
    save(fig, "fig1")


if __name__ == "__main__":
    main()
