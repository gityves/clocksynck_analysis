"""Figure 5. Disease leaves the organs' clocks together; desynchrony is local.

A. Scheme: what a systemic cause would do to the organs (a mistimed cue moves them by their reliance on it, a weaker cue
   quiets them all) and what a local cause would do (one tissue leaves). No data.
B. Every condition on one compass, reference at the top (angle: later = clockwise, true scale; radius: clock volume). Dots:
   organs of the body in chronic conditions and ageing (phase A235 / A233 / A231 with own group baselines, A558; volume
   A382, A373); shaded: the equivalence margins (1 h, 10 %). Slow deaths and intensive care: change of the rhythm the
   organs share (A554), at the top because the phase of the whole body is not read. Outer tracks: lesions against the
   same person's uninvolved tissue, phase only, 14 genes, 90 % intervals (A542 / A347, A479, A254).
C. The negatives with their margins (coupling d*, phase, order, volume; same sources; order: upper 90 % bound of D_rho
   against the brain-death value, A379). Open: not decided.
D. The body's clock against the recorded hour of death in sudden deaths, slow deaths and intensive care
   (data/fig5_dying_waves.csv, aggregates), and the rhythm the organs share (needle) with their own noise (disc) in the
   three groups relative to sudden deaths (A554; compasses drawn at the median coupling of sudden deaths, A349).
E. Phase differences of 65 organ pairs in sudden deaths against ventilated donors with a living brain and brain-dead
   donors (A293, A317), and the loss of order in brain death for the clock and 400 gene sets, each standardised by its
   own null, in which the order is kept and every group keeps the strength of its clocks (A564, post hoc; registered test: A317).
F. Clock genes of psoriatic lesions and uninvolved skin on the phase of the same patient's uninvolved skin
   (data/fig5_psoriasis_wave.csv; 465 patients; illustration of A347).
G. Phase of lesions per series, dot area by patients, diamonds pooled (A347, A451, A542, A479, A254; new cohort, two sets of
   patients: A623).

    python fig5.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Wedge

import paperfig as pf
from _common import BLUE, CYAN, DATA, GREY, INK, LIGHT, ORANGE, RED, csv, save

REF, QUIET, ICU = pf.REFERENCE, "#0b5a66", "#17becf"
E = "exploratory/"
NAMES = {"T2D": "diabetes", "obesity": "obesity", "hypertension": "hypertension", "ischaemic heart disease": "ischaemic heart", "COPD": "COPD",
         "smoking": "smoking", "ageing": "ageing", "depression": "depression"}


def expected(axs):
    base = [-1.6, -0.5, 0.6, 1.7]
    cases = [("systemic:\ncue mistimed", [-1.6, 0.6, 3.2, 6.2], [0.9] * 4, RED), ("systemic:\ncue weaker", base, [0.5] * 4, QUIET),
             ("local cause", [-1.6, -0.5, 0.6, 5.0], [0.9] * 4, ORANGE)]
    for ax, (title, hours, length, col) in zip(axs, cases):
        ax.axis("off")
        ax.set(xlim=(-1.0, 1.15), ylim=(-0.12, 1.12))
        ax.set_aspect("equal")
        for b in base:
            x, y = pf.on_clock(b, 0.9)
            ax.plot([0, x], [0, y], color="#c9c9c9", lw=2.6, solid_capstyle="round", zorder=1)
        for h, r, b in zip(hours, length, base):
            changed = title != "local cause" or h != b
            x, y = pf.on_clock(h, r)
            c = col if changed else REF
            ax.plot([0, x], [0, y], color=c, lw=1.3, solid_capstyle="round", zorder=3)
            ax.plot([x], [y], "o", ms=3, color=c, mew=0, zorder=4)
        pf.compass_origin(ax, ms=3)
        ax.set_title(title, pad=1)
        if title == "local cause":
            ax.text(0.0, -0.2, "grey: before\none needle per organ", ha="center", va="top", fontsize=pf.small(), color=GREY)


def lesions():
    """(label, later [h], lo, hi, colour) of the pooled lesion offsets, 14 genes, 90 % intervals."""
    m = csv(E + "A542_other_skin_lesions/output/score/main.csv")
    m = m[m.readout.astype(str) == "14"].set_index("group")
    f = csv(E + "A347_inflamed_skin/output/score/families.csv")
    f = f[(f.disease == "atopic_dermatitis") & (f.readout.astype(str) == "14") & (f.family == "matched")].iloc[0]
    g = csv(E + "A479_disease_scan/output/gut_pool_series.csv")
    w = 1 / g.off_se ** 2
    gut, gse = (w * g.off).sum() / w.sum(), w.sum() ** -0.5
    o = csv(E + "A254_paired_lesions/output/score_pooled.csv").iloc[0]
    off, sd = o.pooled_offset_h, o.null_sd_h
    z = 1.645
    rows = [("psoriasis", -m.offset_h["psoriasis"], -m.hi90["psoriasis"], -m.lo90["psoriasis"], ORANGE),
            ("atopic dermatitis", -f.clock_offset_h, -f.clock_offset_h - z * f.clock_placebo_sd_h, -f.clock_offset_h + z * f.clock_placebo_sd_h, REF),
            ("hidradenitis", -m.offset_h["hidradenitis_suppurativa"], -m.hi90["hidradenitis_suppurativa"], -m.lo90["hidradenitis_suppurativa"], REF),
            ("other skin diseases", -m.offset_h["others"], -m.hi90["others"], -m.lo90["others"], REF),
            ("inflamed gut", -gut, -gut - z * gse, -gut + z * gse, REF), ("gum, joint, artery", -off, -off - z * sd, -off + z * sd, REF)]
    return rows


def arc(ax, r, h0, h1, **kw):
    x, y = pf.on_clock(np.linspace(h0, h1, 60), r)
    ax.plot(x, y, **kw)


def compass(ax):
    """Everything on one compass: angle the change of phase, radius the clock's volume relative to the reference."""
    ax.axis("off")
    ax.set_aspect("equal")
    h0, h1, rim = -2.0, 2.75, 1.36
    for r in (0.5, 1.0):
        arc(ax, r, h0, h1, color="#dcdcdc", lw=0.7, zorder=0)
        x, y = pf.on_clock(h0 - 0.13, r)
        ax.text(x, y, f"{r:g}", ha="right", va="center", fontsize=pf.small(), color=GREY)
    arc(ax, rim, h0, h1, color=LIGHT, lw=0.8, zorder=0)
    for h, text in ((-1, "-1 h"), (0, "0"), (1, "+1 h"), (2, "+2 h")):
        x, y = pf.on_clock(h, rim)
        ax.plot([0, x], [0, y], color="#efefef", lw=0.6, zorder=0)
        x, y = pf.on_clock(h, rim + 0.065)
        ax.text(x, y, text, ha="center", va="center", fontsize=pf.small(), color=GREY)
    tail, head = pf.on_clock(h1 - 0.02, rim), pf.on_clock(h1 + 0.2, rim)
    ax.annotate("", xy=head, xytext=tail, arrowprops=dict(arrowstyle="-|>", color=LIGHT, lw=0.8, mutation_scale=8, shrinkA=0, shrinkB=0))
    ax.text(head[0] + 0.03, head[1] - 0.05, "later", ha="left", va="center", color=GREY)
    x, y = pf.on_clock(-3.65, 1.02)
    ax.text(x, y, "clock volume", ha="center", va="center", rotation=90 + 15 * h0, rotation_mode="anchor", color=GREY)
    ax.add_patch(Wedge((0, 0), 1.1, 75, 105, width=0.2, fc=GREY, alpha=0.17, lw=0, zorder=1))
    x, y = pf.on_clock(0.52, 0.935)
    ax.text(x, y, "no\nchange", ha="center", va="center", fontsize=pf.small(), color="#6a6a6a", linespacing=0.9)
    ax.plot([0, 0], [0, 1.0], color=REF, lw=1.8, solid_capstyle="round", zorder=2)
    c = pd.read_csv(DATA / "fig5_conditions.csv")
    get = lambda name, axis: c[(c.condition == name) & c.axis.str.contains(axis)].iloc[0]
    for key in NAMES:
        v = get(key, "volume")
        x, y = pf.on_clock(-get(key, "offset").estimate, v.estimate)
        ax.plot([x], [y], "o", ms=4, mfc="white" if "not decided" in str(v.verdict) else REF, mec=REF, mew=0.8, zorder=5)
    lead = dict(arrowstyle="-", lw=0.6, shrinkA=2, shrinkB=1)
    ax.annotate("organs in diabetes, obesity,\nhypertension, heart disease,\nCOPD, smoking, depression,\nageing", pf.on_clock(-0.36, 1.0), xytext=(-0.72, 1.16), ha="right",
                va="center", arrowprops=dict(color=REF, **lead), color=INK, zorder=6)
    e = csv(E + "A554_slow_deaths/output/estimates.csv").iloc[0]
    for k, name, col, y in (("a_icu", "intensive care", ICU, 0.685), ("a_slow", "slow death", QUIET, 0.535)):
        r = np.exp(e[k] / 2)  # intervals in the caption
        arc(ax, r, -0.75, 0.75, color=col, lw=3.0, solid_capstyle="round", zorder=6)  # an arc, not a point: the phase of the whole body is not read
        ax.text(pf.on_clock(-0.9, r)[0], y, name, ha="right", va="center", color=col)
    rows, r0 = lesions(), 1.22
    for name, est, lo, hi, col in rows:
        x, y = pf.on_clock(est, r0)
        ax.plot([x], [y], "D", ms=7 if col == ORANGE else 5, color=col, mec="white", mew=0.5, zorder=5)
    _, est, lo, hi, _ = rows[0]
    arc(ax, r0, lo, hi, color=ORANGE, lw=2.0, zorder=4)
    x, y = pf.on_clock(est, r0)
    ax.plot([0, x], [0, y], color=ORANGE, lw=1.8, solid_capstyle="round", zorder=3)
    ax.annotate("psoriatic\nskin lesions", (x, y), xytext=(1.02, 1.30), ha="left", va="center", color=ORANGE, arrowprops=dict(color=ORANGE, arrowstyle="-", lw=0.6, shrinkB=4),
                zorder=6)
    ax.annotate("lesions of gut, gum, joint,\nartery, other skin diseases", pf.on_clock(0.42, r0 + 0.02), xytext=(0.60, 1.63), ha="left", va="center",
                arrowprops=dict(color=REF, **lead), color=INK, zorder=6)
    pf.compass_origin(ax, ms=3.8)
    ax.set(xlim=(-1.75, 1.75), ylim=(-0.05, 1.76))


def margins(axs):
    c = pd.read_csv(DATA / "fig5_conditions.csv")
    keys = list(NAMES)
    spec = [("coupling", "coupling", "coupling change", (-0.2, 0.2), (-0.15, 0.15), 0.0, [-0.15, 0, 0.15]),
            ("offset", "phase", "phase change [h]", (-1.3, 1.3), (-1, 1), 0.0, [-1, 0, 1]),
            ("arrangement", "order", "loss of order", (-0.1, 0.72), None, 0.0, [0, 0.5]),
            ("volume", "volume", "volume [fold]", (0.82, 1.18), (0.9, 1.1), 1.0, [0.9, 1, 1.1])]
    for ax, (axis, title, label, lim, band, ref, ticks) in zip(axs, spec):
        rows = [c[(c.condition == k) & c.axis.str.contains(axis)] for k in keys]
        rows = [r.iloc[0] if len(r) else None for r in rows]
        if band:
            ax.axvspan(*band, color=GREY, alpha=0.14, lw=0)
        ax.axvline(ref, color=GREY, lw=0.5, ls="--", zorder=1)
        for i, r in enumerate(rows):
            y = len(keys) - 1 - i
            if r is None:
                continue
            sign = -1 if axis == "offset" else 1  # later = positive
            est, lo, hi = sign * r.estimate, sign * r.lo90, sign * r.hi90
            if axis == "arrangement":
                ax.plot([est, r.hi90], [y, y], color=REF, lw=1.2, zorder=2)
                ax.plot([r.hi90, r.hi90], [y - 0.22, y + 0.22], color=REF, lw=1.0, zorder=2)
            else:
                ax.plot([lo, hi], [y, y], color=REF, lw=1.2, solid_capstyle="round", zorder=2)
            open_ = "not decided" in str(r.verdict)
            ax.plot([est], [y], "o", ms=3.8, mfc="white" if open_ else REF, mec=REF, mew=0.9, zorder=3)
        if axis == "arrangement":
            ax.axvline(0.621, color=RED, lw=1.2)
            ax.text(0.60, len(keys) - 0.35, "brain\ndeath", color=RED, ha="right", va="top", fontsize=pf.small())
        ax.set(xlim=lim, ylim=(-0.6, len(keys) - 0.4), xlabel=label)
        ax.set_xticks(ticks)
        ax.set_yticks(range(len(keys)), [NAMES[k] for k in keys[::-1]])
        ax.tick_params(axis="y", length=0, labelleft=ax is axs[0])


def dying(ax, ax_c):
    d = pd.read_csv(DATA / "fig5_dying_waves.csv")
    x = np.linspace(0, 24, 193)
    for g, col, lw in (("sudden", REF, 1.8), ("slow", QUIET, 1.6), ("intensive care", ICU, 1.6)):
        q = d[d.group == g]
        f, b = q[q.kind == "fit"].iloc[0], q[q.kind == "bin"]
        ax.plot(x, f.value * np.cos(2 * np.pi * (x - f.crest_h) / 24), color=col, lw=lw, zorder=4)
        ax.errorbar(b.hour, b.value, yerr=b["sem"], fmt="o", ms=2.8, color=col, mew=0, elinewidth=0.7, zorder=5)
    ax.axhline(0, color=LIGHT, lw=0.5, zorder=0)
    ax.set(xlim=(0, 24), ylim=(-1.35, 1.35), xlabel="hour of death [h]", ylabel="the body's clock [relative]")
    ax.set_xticks([0, 6, 12, 18, 24])
    ax.set_yticks([-1, 0, 1])
    ax.text(12.6, 1.02, "sudden death", color=REF, ha="left", va="center")
    ax.text(0.6, -1.0, "slow death", color=QUIET, ha="left", va="center")
    ax.text(0.6, -1.2, "intensive care", color="#109cab", ha="left", va="center")
    e = csv(E + "A554_slow_deaths/output/estimates.csv").iloc[0]
    icu = csv("manuscript/figures/data/fig5_a558_body.csv")
    row = icu[icu.astype(str).apply(lambda r: r.str.contains("intensive").any() and r.str.contains("own noise").any(), axis=1)].iloc[0]
    g_icu = float(row.estimate)
    noise = pf.noise_of(1.0, 0.69)
    ax_c.axis("off")
    ax_c.set(xlim=(0, 1), ylim=(0, 1))
    for i, (name, a, g, col) in enumerate((("sudden\ndeath", 0.0, 0.0, REF), ("slow\ndeath", e.a_slow, e.g_slow, QUIET), ("intensive\ncare", e.a_icu, g_icu, ICU))):
        tr = pf.at(ax_c, (i + 0.5) / 3, 0.34, 29, ax_c.transAxes)
        pf.compass_state(ax_c, 0, float(np.exp(a / 2)), float(noise * np.exp(g / 2)), col, tr, persons=0, lw=2.4, ms=4)
        pf.compass_origin(ax_c, tr, ms=3.4)
        if i == 0:
            ax_c.annotate("own noise", (0.55, 1.0 + noise * 0.92), xycoords=tr, xytext=(1.0, 1.0 + noise * 1.62), textcoords=tr, ha="left", va="center", color=GREY,
                          arrowprops=dict(arrowstyle="-", color=GREY, lw=0.6, shrinkB=0), annotation_clip=False, fontsize=pf.small())
            ax_c.annotate("rhythm the\norgans share", (0, 0.42), xycoords=tr, xytext=(-0.62, 0.02), textcoords=tr, ha="right", va="center", color=GREY,
                          arrowprops=dict(arrowstyle="-", color=GREY, lw=0.6, shrinkB=1), annotation_clip=False, fontsize=pf.small())
        ax_c.text((i + 0.5) / 3, 0.13, name, ha="center", va="top", color=col)


def brain_death(axs, ax_s):
    p = csv("presentation/output/pair_phases/pairs.csv")
    for ax, k, name, col in ((axs[0], "ventilated", "intensive care", ICU), (axs[1], "brain_death", "brain death", RED)):
        ax.plot([-3.6, 4.2], [-3.6, 4.2], color=GREY, lw=0.6, ls="--", zorder=0)
        ax.scatter(p.fast, p[k], s=8, color=col, linewidths=0, alpha=0.85, zorder=3)
        ax.set(xlim=(-3.6, 4.2), ylim=(-3.6, 4.2))
        ax.set_xticks([-3, 0, 3])
        ax.set_yticks([-3, 0, 3])
        ax.set_box_aspect(1)
        ax.set_title(name, color=col, pad=2)
    axs[1].tick_params(labelleft=False)
    axs[0].set_ylabel("phase between organs [h]")
    t = axs[0].text(1.06, -0.2, "phase between organs, sudden death [h]", transform=axs[0].transAxes, ha="center", va="top")
    t.set_in_layout(False)
    axs[0].set_xlabel(" ")
    s = csv(E + "A564_order_null/output/brain_death_sets.csv")
    get = lambda fam: s[s.family == fam].z
    pf.null_strip(ax_s, [""], [get("clock").iloc[0]], {"matched": [get("matched")], "responsive": [get("responsive")]}, colors=[RED], ms=6.5, horizontal=False)
    print("brain death z", get("clock").round(2).tolist(), {k: round(get(k).quantile(0.95), 2) for k in ("matched", "responsive")})
    ax_s.axhline(0, color=LIGHT, lw=0.6, zorder=0)
    ax_s.set(xlim=(-0.6, 0.6), ylim=(-7, 5.4), ylabel="loss of order in brain death [z]")
    ax_s.set_yticks([-4, 0, 4])
    ax_s.set_xticks([-0.3, 0.3], ["stress\ngenes", "matched\ngenes"], fontsize=pf.small())
    ax_s.tick_params(axis="x", length=0)
    ax_s.spines["bottom"].set_visible(False)


def wave(ax):
    d = pd.read_csv(DATA / "fig5_psoriasis_wave.csv")
    d = d[d.disease == "psoriasis"]
    for c, col, z in (("uninvolved", REF, 3), ("lesional", ORANGE, 4)):
        q = d[d.condition == c]
        ax.fill_between(q.hour, q.lo, q.hi, color=col, alpha=0.2, lw=0, zorder=z)
        ax.plot(q.hour, q.value, color=col, lw=1.8, zorder=z + 1)
    zero = []
    for c in ("uninvolved", "lesional"):  # where the falling side crosses the mean
        q = d[(d.condition == c) & (d.hour > 2)]
        i = int(np.flatnonzero(q.value.to_numpy() < 0)[0])
        x0, x1, y0, y1 = q.hour.iloc[i - 1], q.hour.iloc[i], q.value.iloc[i - 1], q.value.iloc[i]
        zero.append(x0 + (x1 - x0) * y0 / (y0 - y1))
    print("zero crossings", np.round(zero, 2))
    ax.annotate("", xy=(zero[1], 0), xytext=(zero[0], 0), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.4, shrinkA=0, shrinkB=0, mutation_scale=8), zorder=8)
    ax.axhline(0, color=LIGHT, lw=0.5, zorder=0)
    ax.text(-11.5, 0.42, "uninvolved\nskin", color=REF, ha="left", va="center")
    ax.text(4.6, 0.42, "psoriatic\nlesion", color=ORANGE, ha="left", va="center")
    ax.set(xlim=(-12, 12), ylim=(-0.5, 0.58), xlabel="hours after the gene's usual peak,\nuninvolved skin's time [h]", ylabel="clock genes [z]")
    ax.set_xticks([-12, -6, 0, 6, 12])
    ax.set_yticks([-0.4, 0, 0.4])


def series(ax):
    a = csv(E + "A347_inflamed_skin/output/score/per_series.csv")
    a = a[a.readout.astype(str) == "14"]
    h = csv(E + "A347_inflamed_skin/output/a451/score/per_series.csv")
    h = h[h.readout.astype(str) == "14"]
    o = csv(E + "A542_other_skin_lesions/output/score/per_series.csv")
    o = o[(o.readout.astype(str) == "14") & (o.group == "others")]
    hid = o.cohort.str.contains("hidradenitis")
    g = csv(E + "A479_disease_scan/output/gut_pool_series.csv")
    d = csv(E + "A254_paired_lesions/output/score_datasets.csv")
    d = d[d.gated.astype(bool) & (d.dataset != "GSE151243")]  # hidradenitis, already in its own row
    pooled = {k: (e, lo, hi) for k, e, lo, hi, _ in lesions()}
    q = csv(E + "A347_inflamed_skin/output/a451/score/families.csv")
    q = q[(q.readout.astype(str) == "14") & (q.family == "matched")].iloc[0]
    pooled["held out"] = tuple(-q.clock_offset_h + s * 1.645 * q.clock_placebo_sd_h for s in (0, -1, 1))
    print("held out pooled", np.round(pooled["held out"], 2), "q", round(q.q, 3))
    c = csv(E + "A623_delay_replication/output/delay.csv")
    c = c[c.genes.astype(str) == "14"].set_index("biopsies")
    pooled["new cohort"] = tuple(c.loc["both sets", ["later_h", "lo90", "hi90"]].astype(float))
    c = c.drop("both sets")
    rows = [("psoriasis", a[a.disease == "psoriasis"].offset_h, a[a.disease == "psoriasis"].n_pairs, "psoriasis", ORANGE),
            ("psoriasis, held out", h.offset_h, h.n_pairs, "held out", ORANGE), ("psoriasis, new cohort", -c.later_h, c.patients, "new cohort", ORANGE),
            ("atopic dermatitis", a[a.disease != "psoriasis"].offset_h, a[a.disease != "psoriasis"].n_pairs, "atopic dermatitis", REF),
            ("hidradenitis", o[hid].offset_h, o[hid].n_pairs, "hidradenitis", REF), ("other skin diseases", o[~hid].offset_h, o[~hid].n_pairs, "other skin diseases", REF),
            ("inflamed gut", g.off, g.n, "inflamed gut", REF), ("gum, joint, artery", d.offset_h, d.pairs, "gum, joint, artery", REF)]
    rng = np.random.default_rng(1)
    ax.axvspan(-0.75, 0.75, color=GREY, alpha=0.0)
    ax.axvline(0, color=GREY, lw=0.6, ls="--", zorder=0)
    for i, (name, off, n, key, col) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.scatter(-np.asarray(off, float), y + rng.uniform(-0.16, 0.16, len(off)), s=3 + 0.32 * np.asarray(n, float).clip(max=200), color=col, alpha=0.45, linewidths=0, zorder=2)
        if key:
            e, lo, hi = pooled[key]
            ax.plot([lo, hi], [y, y], color=col, lw=1.8, zorder=3, solid_capstyle="round")
            open_ = key == "held out"  # at the line against matched genes (q 0.051): not decided
            ax.plot([e], [y], "D", ms=5 if open_ else 5.5, mfc="white" if open_ else col, mec=col if open_ else "white", mew=1.1 if open_ else 0.6, zorder=4)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
    ax.tick_params(axis="y", length=0)
    ax.set(xlim=(-2.2, 3.3), ylim=(-0.6, len(rows) - 0.4), xlabel="lesion later than uninvolved tissue [h]")
    ax.set_xticks([-2, -1, 0, 1, 2, 3])


def main():
    pf.use_style("journal")
    lay = pf.Layout(["AABBBBBBBBBB", "CCCCCCCCCCCC", "DDDDDDDEEEEE", "FFFFFGGGGGGG"], width=pf.DOUBLE_COLUMN, row_heights=[60, 31, 38, 40], hgap=5, wgap=3, blank="B")
    a = lay.axes
    s = lay.subgrid("A", 3, 1, hgap=3)
    expected(s[:, 0])
    compass(a["B"])
    m = lay.subgrid("C", 1, 4, wgap=3)
    margins(m[0])
    d = lay.subgrid("D", 1, 2, wgap=2, col_ratios=[1, 1.15])
    dying(d[0, 0], d[0, 1])
    e = lay.subgrid("E", 1, 3, wgap=2, col_ratios=[1, 1, 0.72])
    brain_death(e[0, :2], e[0, 2])
    wave(a["F"])
    series(a["G"])
    fig = lay.finalize()
    save(fig, "fig5")


if __name__ == "__main__":
    main()
