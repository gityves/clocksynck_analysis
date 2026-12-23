"""Figure S1. The reading holds in living people, follows known shifts, and stays silent without a clock.

Living people, recorded times
A. Breast surgery: internal time (no hour used) against the hour of surgery (A200). R.
B. Fat biopsies, 12 men, four times each: internal time of single biopsies against zeitgeber time (A113). R.
C. Heart surgery: the clock states of 16 patients; the mean moves from the morning to the afternoon group in the direction that hours
   predict (A174). States are centred over all patients, so only the direction is a result, not the distance in hours. R (seen data).
D. Two biopsies of one person: the hour of day read from the move of the clock genes against the protocol's (A252, A256). R / C.
One person or animal, two tissues
E. Tissues of one person agree on the core genes alone, over gene sets (A348, A320). R (core blind).
F. Cell types of the aorta without Bmal1 agree little more than gene sets do; with it, far more (A354). R.
G. Mice fed at the wrong time: shift of a tissue read without times against the shift with them, two laboratories (A111). C.
When it is wrong
H. Clock claimed against true coupling, with and without the gene sets; dashed: no clock (A209). C (simulation).
I. The two pattern tests agree, with and without a clock (A500, A501). C (simulation).
J. Organ map from deaths at 08-18 h (current compass, fig1_organ_map.py) against recorded times of OTHER donors (A123c; below the registered bar as scored). R.
K. No pairing: share of cohorts called, eight designs (A154). C (simulation).
L. Bias of a coupling change when one group is sampled over fewer hours: own spread per group against one for both (A258). R (simulation).
M. Phase difference between two groups, read without times, against recorded times: an organ replaced by another organ of the same persons in one group (A576). R; pairs averaged over splits post hoc.

GTEx: values per tissue only.      python figS1.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
from _common import BLUE, BROWN, CYAN, DATA, DGREY, EXP, GREEN, GREY, INK, LIGHT, OLIVE, ORANGE, PRESENTATION, RED, save

SMALL = pf.small
W = 2 * np.pi / 24


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def circular_mean(h):
    return np.angle(np.exp(1j * W * np.asarray(h, float)).mean()) / W


def dot(color, face=None, marker="o", ms=3.2):
    return Line2D([], [], marker=marker, ls="", color=color, mfc=face or color, mec=color, mew=0.8, ms=ms)


def key(ax, handles, labels, loc="upper left", **kw):
    ax.legend(handles, labels, loc=loc, handletextpad=0.1, borderaxespad=0.1, labelspacing=0.25, fontsize=SMALL(), **kw)


# ---- living people -------------------------------------------------------------------------------------------------------
def breast(ax):
    p = pd.read_csv(PRESENTATION / "output/living/breast_patients.csv")
    y = p.resection_h + wrap(p.internal_h - p.resection_h)
    pf.identity(ax, p.resection_h, y, color=BLUE, s=9, lim=(8, 19), ticks=[9, 12, 15, 18])
    ax.set(xlabel="hour of surgery [h]", ylabel="internal time [h]")
    ax.set_title("breast surgery")


def fat(ax):
    p = pd.read_csv(EXP / "A113_living_time/output/a113_phases.csv").query("dataset == 'adipose GSE104674'")
    y = p.time_h + wrap(p.phase_h - circular_mean(p.phase_h - p.time_h) - p.time_h)
    pf.identity(ax, p.time_h + np.random.default_rng(0).uniform(-0.35, 0.35, len(p)), y, color="#9ec5e2", s=6, lim=(-3, 20), ticks=[0, 6, 12, 18])
    for t, g in p.assign(y=y).groupby("time_h"):
        r = abs(np.exp(1j * W * g.y).mean())
        ax.errorbar([t], [t + wrap(circular_mean(g.y) - t)], yerr=np.sqrt(-2 * np.log(r)) / W, fmt="o", color=BLUE, ms=4, lw=1.1, zorder=5)
    ax.set(xlabel="zeitgeber time [h]", ylabel="internal time [h]")
    ax.set_title("fat biopsies")


def heart(ax):
    h = pd.read_csv(EXP / "A174_v3_heart/output/v3_host.csv")
    s = pd.read_csv(EXP / "A174_v3_heart/output/v3_scores.csv").set_index("analysis").loc["primary"]
    rmax = h.radius.max() * 1.12
    pf.clockface(ax, rmax=rmax, labels=True)
    mean = {}
    for g, color in (("AM", CYAN), ("PM", BROWN)):
        q = h[h.window == g]
        xy = np.array([pf.on_clock(p, r) for p, r in zip(q.phase_h, q.radius)])
        ax.scatter(*xy.T, s=11, color=color, linewidths=0, zorder=4)
        mean[g] = xy.mean(0)
    a, b = mean["AM"], mean["PM"]
    length = np.hypot(*(b - a))
    expected = a + np.array(pf.on_clock(s.angle_h - s.error_h, length))
    ax.annotate("", expected, a, arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.1, ls=(0, (3, 2)), shrinkA=0, shrinkB=0), zorder=5)
    ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.6, shrinkA=0, shrinkB=0), zorder=6)
    ax.text(0.62 * rmax, -0.62 * rmax, "06-10 h", color="#109cab", ha="center", va="center", fontsize=SMALL())
    ax.text(-0.42 * rmax, 0.74 * rmax, "14-18 h", color=BROWN, ha="center", va="center", fontsize=SMALL())
    ax.text(*(expected + [0, -0.13 * rmax]), "expected", color=GREY, ha="center", va="top", fontsize=SMALL())
    ax.set_title("heart surgery")
    print("C: measured", round(np.angle(complex(b[1] - a[1], b[0] - a[0])) / W % 24, 2), "stored", round(s.angle_h, 2))


def two_biopsies(ax):
    first = pd.read_csv(EXP / "A252_elapsed_time/output/score_datasets.csv")
    new = pd.read_csv(EXP / "A256_elapsed_replication/output/score_cells.csv")
    pf.identity(ax, first.protocol_midpoint_h, first.implied_midpoint_h, color=BLUE, s=11, lim=(8, 18.5), ticks=[9, 12, 15, 18])
    ax.scatter(new.protocol_midpoint_h, new.implied_midpoint_h, s=11, facecolor="white", edgecolor=BLUE, linewidths=0.9, zorder=4)
    key(ax, [dot(BLUE), dot(BLUE, "white")], ["first studies", "new studies"])
    ax.set(xlabel="hour between the biopsies [h]", ylabel="hour read from the genes [h]")
    ax.set_title("two biopsies, one person")


# ---- one person, two tissues ----------------------------------------------------------------------------------------------
def one_person(ax):
    s = pd.read_csv(DATA / "fig1_living_pairing_sets.csv").query("core")
    rows = [("two skin layers", "a251", "H251.2a"), ("skin and fat", "a255", "surgical cohorts pooled"), ("two skin sites", "a251", "H251.1"),
            ("skin and fat,\ntwins", "a255", "muther fat-skin")]
    get = lambda t, n, f: s[(s.test == t) & (s.name == n) & (s.family == f)].value.to_numpy()
    pf.null_strip(ax, [r[0] for r in rows], [get(t, n, "clock")[0] for _, t, n in rows],
                  {"matched": [get(t, n, "matched") for _, t, n in rows], "stress": [get(t, n, "responsive_broad") for _, t, n in rows]},
                  colors=[BLUE] * 4, ms=5)
    ax.set(xlabel="agreement of clock states [r]", xlim=(-0.03, 0.85))
    ax.set_xticks([0, 0.3, 0.6])
    ax.set_title("two tissues of one person")
    ax.legend([dot(BLUE, marker="D"), dot(pf.NULL_GREYS[0]), dot(pf.NULL_GREYS[1]), Line2D([], [], color=pf.NULL_GREYS[1], lw=1.1, marker="|", ls="", ms=6, mew=1.1)],
              ["core clock genes", "matched genes", "stress genes", "95 %"], loc="lower center", bbox_to_anchor=(0.32, 1.13), ncol=4, fontsize=SMALL(), handletextpad=0.1,
              columnspacing=0.8, borderpad=0)


def knockout(ax):
    q = pd.read_csv(EXP / "A279_aorta_pairwise_truth/output/a354/pairs.csv").query("stromal")
    name = {"EC": "endothelium", "Fibroblast": "fibroblast", "SMC": "muscle"}
    names = {k: next((v for a, v in name.items() if k.lower().startswith(a.lower()[:3]) or k.startswith(a)), k) for k in {*q.a, *q.b}}
    pairs = list(q[q.arm == "aligned"][["a", "b"]].itertuples(index=False, name=None))
    for i, (a, b) in enumerate(pairs):
        for arm, color, off in (("aligned", BLUE, 0.17), ("bmal1_ko", ORANGE, -0.17)):
            r = q[(q.a == a) & (q.b == b) & (q.arm == arm)].iloc[0]
            y = len(pairs) - 1 - i + off
            ax.plot([r.matched_q05, r.matched_q95], [y, y], color=pf.NULL_GREYS[0], lw=4, solid_capstyle="butt", zorder=1)
            ax.plot(abs(r.clock_r), y, "D", color=color, ms=5, mec="white", mew=0.5, zorder=3)
    ax.set_yticks(range(len(pairs)), [f"{names[a]},\n{names[b]}" for a, b in pairs[::-1]])
    ax.tick_params(axis="y", length=0)
    ax.set(xlim=(0, 1.04), ylim=(-0.6, len(pairs) - 0.4), xlabel="agreement of clock states [r]")
    ax.set_xticks([0, 0.5, 1])
    ax.set_title("mouse aorta")
    ax.legend([dot(BLUE, marker="D"), dot(ORANGE, marker="D"), Line2D([], [], color=pf.NULL_GREYS[0], lw=4, solid_capstyle="butt")], ["intact", "Bmal1 deleted", "matched genes"], loc="lower center",
              bbox_to_anchor=(0.4, 1.13), ncol=3, fontsize=SMALL(), handletextpad=0.5, handlelength=1.0, columnspacing=1.0, borderpad=0)


def feeding(ax):
    f = pd.read_csv(EXP / "A111_feeding_controls/output/a111_h111_1.csv").query("variant == 'primary'").set_index("dataset")
    tissues = dict(liver=GREEN, Liver=GREEN, VAT=ORANGE, WAT=ORANGE, heart=RED, kidney=OLIVE, Lung=OLIVE)
    points = [(f.loc[d, f"timed_{t}"], f.loc[d, f"untimed_{t}"], tissues[t], m) for d, m, ts in
              (("xin2021", "o", ("liver", "VAT", "heart", "kidney")), ("manella2021", "s", ("Liver", "WAT", "Lung"))) for t in ts]
    x, y, colors, markers = zip(*points)
    pf.identity(ax, x, y, color="none", s=1, lim=(-9.5, 11.5), ticks=[-6, 0, 6])
    for u, v, c, m in points:
        ax.scatter(u, v, s=20, color=c, marker=m, edgecolor="white", linewidths=0.4, zorder=4)
    key(ax, [dot(GREEN), dot(ORANGE), dot(RED), dot(OLIVE)], ["liver", "fat", "heart", "kidney, lung"])
    ax.add_artist(ax.get_legend())
    key(ax, [dot(GREY), dot(GREY, marker="s")], ["night to day", "free to day"], loc="lower right")
    ax.set(xlabel="shift, timed [h]", ylabel="shift, untimed [h]")
    ax.set_title("mice fed at the wrong time")


# ---- when it is wrong -----------------------------------------------------------------------------------------------------
def no_pairing(ax):
    v = pd.read_csv(EXP / "A154_gate_calibration/output/v154_2_null.csv")
    parts = v.design.str.extract(r"n(\d+)_K(\d+)")
    v = v.assign(n=parts[0].astype(int), k=parts[1].astype(int), single=v.design.str.contains("single"))
    order = [(100, 8), (100, 4), (30, 8), (30, 4)]
    ax.axvline(5, color=GREY, lw=0.7, ls="--", zorder=0)
    for i, (n, k) in enumerate(order):
        for single, off in ((False, 0.15), (True, -0.15)):
            r = v[(v.n == n) & (v.k == k) & (v.single == single)].iloc[0]
            y = len(order) - 1 - i + off
            ax.plot([100 * r.wilson_lo, 100 * r.wilson_hi], [y, y], color=BLUE, lw=1.1, zorder=2)
            ax.plot(100 * r["share_p_lt_0.05"], y, "o", ms=4, mfc="white" if single else BLUE, mec=BLUE, mew=0.9, zorder=3)
    ax.set_yticks(range(len(order)), [f"{n} persons,\n{k} tissues" for n, k in order[::-1]])
    ax.tick_params(axis="y", length=0)
    ax.set(xlim=(0, 12), ylim=(-0.6, 3.6), xlabel="false calls [% of cohorts]")
    key(ax, [dot(BLUE), dot(BLUE, "white")], ["bulk", "single cell"], loc="upper right")
    ax.set_title("no shared time")


def claims(ax):
    r = pd.read_csv(EXP / "A209_gate_companion/output/rates.csv")
    for arm, ls, face in (("W", "-", None), ("N", "--", "white")):
        q = r[r.arm == arm]
        for column, color in (("claim_gate", DGREY), ("claim_matched", BLUE)):
            ax.plot(q.true_c, 100 * q[column], ls=ls, marker="o", ms=3.4, color=color, mfc=face or color, lw=1.5 if arm == "W" else 1.0, zorder=3 if color == BLUE else 2)
    ax.set(xlabel="true coupling", ylabel="clock claimed [% of cohorts]", ylim=(-4, 106), xlim=(-0.05, 1.05))
    ax.set_xticks([0, 0.5, 1])
    ax.text(0.17, 86, "clock test\nalone", color=DGREY, ha="center", va="center", fontsize=SMALL())
    ax.text(0.57, 62, "with\ngene sets", color=BLUE, ha="left", va="center", fontsize=SMALL())
    ax.text(1.0, 26, "no clock", color=INK, ha="right", va="center", fontsize=SMALL())
    ax.set_title("simulated cohorts")


def pattern_tests(ax):
    r = pd.read_csv(EXP / "A501_pattern_likelihood_offset/output/rates.csv")
    none = r.scenario.str.startswith("N")
    pf.identity(ax, 100 * r.call_C[~none], 100 * r.call_LR[~none], color=BLUE, s=11, lim=(-5, 105), ticks=[0, 50, 100])
    ax.scatter(100 * r.call_C[none], 100 * r.call_LR[none], s=11, color=GREY, linewidths=0, zorder=3)
    key(ax, [dot(BLUE), dot(GREY)], ["clock", "no clock"])
    ax.set(xlabel="found by correlation [%]", ylabel="found by likelihood [%]")
    ax.set_title("two pattern tests")


def spread_bias(ax):
    b = pd.read_csv(EXP / "A258_spread_bias/output/v258_1_bias.csv").query("psi_anchor == 0.05 and case_window == '10-14'")
    for comp, ls in (("T cell", "-"), ("fibroblast", ":")):
        q = b[b.comp == comp].sort_values("n")
        for kind, color in (("pooled", DGREY), ("arm", BLUE)):
            ax.errorbar(q.n, q[f"d_star_{kind}"], yerr=q[f"d_star_sem_{kind}"], color=color, ls=ls, lw=1.3, marker="o", ms=3.4, elinewidth=0.8)
    ax.axhline(0, color=GREY, lw=0.7, ls="--", zorder=0)
    ax.set(xlabel="persons", ylabel="false coupling change", ylim=(-0.17, 0.06), xlim=(25, 215))
    ax.set_xticks([40, 80, 200])
    ax.set_yticks([-0.1, 0])
    ax.text(205, -0.035, "own spread\nper group", color=BLUE, ha="right", va="center", fontsize=SMALL())
    ax.text(205, -0.135, "one spread for both", color=DGREY, ha="right", va="center", fontsize=SMALL())
    top = b[b.n == 200].set_index("comp").d_star_arm
    pf.end_labels(ax, 200, [top["fibroblast"], top["T cell"]], ["fibroblasts", "T cells"], colors=[BLUE, BLUE], fontsize=SMALL())
    ax.set_title("groups sampled at different hours")


def other_donors(ax):
    organ = pd.read_csv(EXP / "A123_working_hours/output/organ_map.csv").set_index("tissue")
    truth = pd.read_csv(EXP / "A123_working_hours/output/a123c/truth_iii.csv")
    truth = truth.set_index("compartment" if "compartment" in truth else "tissue").query("kept")
    untimed = pd.read_csv(DATA / "fig1_compass_map.csv").query("design.str.startswith('hospital')", engine="python").set_index("tissue").est_h
    common = organ.index.intersection(truth.index)
    centred = lambda x: -wrap(np.asarray(x) - circular_mean(x))  # drawn: later to the right
    x = centred(truth.offset_h_centred[common])
    pf.identity(ax, x, centred(untimed[common]), color=BLUE, s=11, lim=(-7, 4.2), ticks=[-6, -3, 0, 3])
    ax.scatter(x, centred(organ.truth_i_offset_h[common]), s=11, facecolor="none", edgecolor=GREY, linewidths=0.8, zorder=2.5)
    key(ax, [dot(BLUE), dot(GREY, "none")], ["untimed, 08-18 h", "timed, whole day"])
    ax.set(xlabel="phase in other donors, timed [h]", ylabel="phase of the organ [h]")
    ax.set_title("truth from other donors")
    print("J: tissues", len(common))


def two_groups(ax):
    r, t = pd.read_csv(EXP / "A576_timed_calibration/output/reads.csv"), pd.read_csv(EXP / "A576_timed_calibration/output/timed.csv")
    r = r[(r.window == "all hours") & (r.organ != r.other)]
    t = t[t.window == "all hours"].set_index(["split", "organ"]).timed
    at = lambda c: t.reindex(pd.MultiIndex.from_arrays([r.split, r[c]])).to_numpy()
    r = r.assign(true=wrap(at("other") - at("organ")))
    m = r[["organ", "other", "d", "true"]].dropna().groupby(["organ", "other"]).mean()
    pf.identity(ax, -m.true, -m.d, color=BLUE, s=5, lim=(-7.5, 7.5), ticks=[-6, -3, 0, 3, 6])
    ax.set(xlabel="shift, recorded times [h]", ylabel="shift, untimed [h]")
    ax.set_title("two groups of persons")
    print("M: ordered pairs", len(m), "r", round(np.corrcoef(m.d, m.true)[0, 1], 2), "largest", m.abs().max().round(1).to_dict())


def main():
    pf.use_style("journal")
    lay = pf.Layout("AAABBBCCCDDD;EEEEEEFFFFFF;GGGHHHIIIJJJ;KKKKLLLLLMMM", width=pf.DOUBLE_COLUMN, row_heights=[37, 40, 37, 37], hgap=9, wgap=7, aspect={k: 1 for k in "ABCDGHIJM"})
    for k, f in dict(A=breast, B=fat, C=heart, D=two_biopsies, E=one_person, F=knockout, G=feeding, H=claims, I=pattern_tests, J=other_donors, K=no_pairing, L=spread_bias, M=two_groups).items():
        f(lay.axes[k])
    save(lay.finalize(), "figS1")


if __name__ == "__main__":
    main()
