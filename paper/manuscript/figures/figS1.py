"""Figure S1. Method validation and calibration (free format, one tall page; the main-text Figure 1 carries the headline checks).

Panels (claim / source / status), all tissue- or run-level aggregates (no GTEx per-donor value):
 A  out-of-window truth: clocksync offsets from 08-18 h deaths against a truth from OTHER donors only (A123c; 39 tissues). Reported as scored
    (FAIL of the registered 0.7); the truth itself is imprecise (against the whole-day truth: black). exploratory/A123_working_hours/output/{organ_map.csv,a123c/truth_iii.csv}. R.
 B  heart biopsies, morning vs afternoon surgery (A174): the angle between the two groups' clock states against the angle the hours predict
    (grey), 7 analysis variants. exploratory/A174_v3_heart/output/v3_scores.csv. R (seen data).
 C  living tissues of one person share a clock state on the CORE loop (no PER1, PER2, NR1D1): value (diamond) over 200 matched and 200 broad
    responsive sets (A348 / A320). data/fig1_living_pairing_sets.csv (recomputed with the scored builders; clock values reproduce the scored ones). R (core blind).
 D  tissue pairs of one person against a cultured cell line of the same person (A255, MuTHER): pairing r with the matched-set 95th percentile. C.
 E  inverted feeding moves the untimed liver offset as it moves the timed one (A111 H111.1; Xin 2021 and Manella 2021). C.
 F  why gene sets: aorta cell types of Bmal1-knockout mice still correlate as high as gene sets do; with the clock intact every stromal pair stays above
    them (A354). exploratory/A279_aorta_pairwise_truth/output/a354/pairs.csv. R.
 G  two biopsies of one person: time of day implied by the clock genes against the protocol's (A252, A256; 14 + 20 cells). exploratory/A252_elapsed_time/output/score_datasets.csv, A256_elapsed_replication/output/score_cells.csv. R / C.
 H  the clock genes read the recorded hour: breast surgery hour (A200, seen data; summary of 200 matched pseudo-clock sets) and hour of death (A270, 200 + 200 sets). R.
 I  pooled rotation with elapsed time over gene sets (A252 H252.1; sets recomputed with the scoring code, data/fig1_rotation_sets.csv). R.
 J  the gate is specific: share of p < 0.05 under no pairing in 8 designs (A154 V154.2). exploratory/A154_gate_calibration/output/v154_2_null.csv. C.
 K  false claims against power in simulation: gate alone, gate plus matched set (A209). exploratory/A209_gate_companion/output/rates.csv. C.
 L  stage-1 statistic: LR' against C, 36 simulated cells (A500, A501). exploratory/A501_pattern_likelihood_offset/output/rates.csv. C (simulation).
 M  host-spread bias of the contrast d* with an arm-wise or a pooled prior (A258). exploratory/A258_spread_bias/output/v258_1_bias.csv. R.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd

import paperfig as pf
import _common as C

pf.use_style("journal")
E = C.EXP
W = pf.Layout("ABC;DEF;GHI;JKL;MNO", width=pf.DOUBLE_COLUMN, row_heights=[31] * 5, hgap=7, wgap=7, polar=(), aspect={"A": 1, "D": 1})
ax = W.axes


def circ_mean(x):
    return np.angle(np.mean(np.exp(1j * np.asarray(x) * np.pi / 12))) * 12 / np.pi


def centred(x):
    x = np.asarray(x, float)
    return (x - circ_mean(x) + 12) % 24 - 12


def circ_r(x, y):
    """Jammalamadaka-SenGupta circular correlation (hours)."""
    a, b = np.asarray(x) * np.pi / 12, np.asarray(y) * np.pi / 12
    a0, b0 = np.angle(np.mean(np.exp(1j * a))), np.angle(np.mean(np.exp(1j * b)))
    s, t = np.sin(a - a0), np.sin(b - b0)
    return float(np.sum(s * t) / np.sqrt(np.sum(s ** 2) * np.sum(t ** 2)))


# A  out-of-window truth ------------------------------------------------------------------------------------------------
om = pd.read_csv(E / "A123_working_hours/output/organ_map.csv").set_index("tissue")
t3 = pd.read_csv(E / "A123_working_hours/output/a123c/truth_iii.csv").set_index("compartment" if "compartment" in pd.read_csv(E / "A123_working_hours/output/a123c/truth_iii.csv").columns else "tissue")
t3 = t3[t3.kept]
common = om.index.intersection(t3.index)
est, tru3, tru1 = (om.loc[common, "est_offset_h"].to_numpy(), t3.loc[common, "offset_h_centred"].to_numpy(), om.loc[common, "truth_i_offset_h"].to_numpy())
x3 = -centred(tru3)  # drawn: later peaks to the right (clocksync offsets > 0 are advanced)
ye = -centred(est)
y1 = -centred(tru1)
a = ax["A"]
pf.identity(a, x3, ye, color=C.BLUE, s=9, lim=(-6, 6), ticks=[-6, -3, 0, 3, 6])
a.scatter(x3, y1, s=9, facecolor="none", edgecolor=C.INK, lw=0.5, zorder=3)
a.set_xlabel("phase offset truth, other donors [h]")
a.set_ylabel("phase offset [h]")
from matplotlib.lines import Line2D
a.legend([Line2D([], [], marker="o", ls="", color=C.BLUE, ms=3), Line2D([], [], marker="o", ls="", mfc="none", mec=C.INK, ms=3)], ["clocksync", "whole-day truth"],
         loc="upper left", frameon=False, handletextpad=0.2, borderpad=0.2)
print("A: n", len(common), "circ r clocksync vs truth iii", round(circ_r(est, tru3), 3), "truth i vs iii", round(circ_r(tru1, tru3), 3))

# B  heart surgery: internal time of the 16 patients ---------------------------------------------------------------------------
hh = pd.read_csv(E / "A174_v3_heart/output/v3_host.csv")
Wc = 2 * np.pi / 24
b = ax["B"]
for k, (g, col, lab) in enumerate((("AM", C.CYAN, "06-10 h"), ("PM", C.BROWN, "14-18 h"))):
    x = hh.phase_h[hh.window == g].to_numpy()
    y = 1 - k + np.random.default_rng(k).uniform(-0.12, 0.12, len(x))
    b.scatter(x, y, s=12, color=col, edgecolor="white", lw=0.4, zorder=3)
    m = np.mod(np.angle(np.exp(1j * Wc * x).mean()) / Wc, 24)
    b.plot([m, m], [1 - k - 0.3, 1 - k + 0.3], color=col, lw=2, zorder=2)
    b.text(-0.5, 1 - k, lab, color=col, ha="right", va="center")
b.set_xlim(0, 24)
b.set_xticks(range(0, 25, 6))
b.set_ylim(-0.6, 1.6)
b.set_yticks([])
b.spines["left"].set_visible(False)
b.set_xlabel("internal time [h]")
print("B: patients", len(hh), hh.groupby("window").size().to_dict())

# C  living pairing on the core loop ------------------------------------------------------------------------------------
s = pd.read_csv(C.DATA / "fig1_living_pairing_sets.csv")
s = s[s.core]
rows = [("skin sites", "a251", "H251.1"), ("skin layers", "a251", "H251.2a"), ("fat-skin, surgical", "a255", "surgical cohorts pooled"), ("fat-skin, MuTHER", "a255", "muther fat-skin")]
obs, m1, m2 = [], [], []
for _, t, n in rows:
    q = s[(s.test == t) & (s.name == n)]
    obs.append(float(q[q.family == "clock"].value.iloc[0]))
    m1.append(q[q.family == "matched"].value.to_numpy())
    m2.append(q[q.family == "responsive_broad"].value.to_numpy())
pf.null_strip(ax["C"], [r[0] for r in rows], obs, {"matched": m1, "responsive": m2}, colors=[C.BLUE] * 4, ms=4)
ax["C"].set_xlim(-0.2, 0.9)
ax["C"].legend([Line2D([], [], marker="o", ls="", color=pf.NULL_GREYS[0], ms=3), Line2D([], [], marker="o", ls="", color=pf.NULL_GREYS[1], ms=3)], ["matched sets", "responsive sets"], loc="lower right", frameon=False, handletextpad=0.2, borderpad=0.2)
ax["C"].set_xlabel("pairing r, core loop")
print("C:", {r[0]: round(o, 3) for r, o in zip(rows, obs)})

# D  tissue vs cell line ------------------------------------------------------------------------------------------------
t = pd.read_csv(E / "A255_living_tissues/output/score_tests.csv").set_index("test")
names = [("fat-skin", "muther fat-skin"), ("skin-cell line", "muther skin-lcl"), ("fat-cell line", "muther fat-lcl")]
d = ax["D"]
for i, (lab, k) in enumerate(names[::-1]):
    y = i
    d.plot([t.loc[k, "null_mean"] - 2 * t.loc[k, "null_sd"], t.loc[k, "matched_q95"]], [y, y], color=C.NULL_MATCHED, lw=3, solid_capstyle="butt", zorder=1)
    d.plot(t.loc[k, "r"], y, "D", color=C.BLUE if i == 2 else C.INK, ms=4.5, mec="white", mew=0.5, zorder=3)
d.set_yticks(range(3), [n[0] for n in names[::-1]])
d.set_ylim(-0.6, 2.6)
d.tick_params(axis="y", length=0)
d.set_xlabel("pairing r, 14 genes")
d.set_xlim(-0.05, 0.62)
d.set_box_aspect(0.7)
print("D:", t.loc[[k for _, k in names], ["r", "matched_q95"]].round(3).to_dict())

# E  inverted feeding ---------------------------------------------------------------------------------------------------
f = pd.read_csv(E / "A111_feeding_controls/output/a111_h111_1.csv").query("variant == 'primary'").set_index("dataset")
pts = []
for ds, tis, mk in (("xin2021", ["liver", "VAT", "heart", "kidney"], "o"), ("manella2021", ["Liver", "WAT", "Lung"], "s")):
    for k in tis:
        pts.append((f.loc[ds, f"timed_{k}"], f.loc[ds, f"untimed_{k}"], k.lower() in ("liver",), mk))
e = ax["E"]
pf.identity(e, [p[0] for p in pts], [p[1] for p in pts], color=[C.GREEN if p[2] else C.GREY for p in pts], s=14, lim=(-9, 11), ticks=[-6, 0, 6])
e.set_xlabel("phase shift timed [h]")
e.legend([Line2D([], [], marker="o", ls="", color=C.GREEN, ms=3), Line2D([], [], marker="o", ls="", color=C.GREY, ms=3)], ["liver", "other tissues"], loc="upper left", frameon=False, handletextpad=0.2, borderpad=0.2)
e.set_ylabel("phase shift clocksync [h]")
print("E: liver shifts", [(round(p[0], 2), round(p[1], 2)) for p in pts if p[2]])

# F  Bmal1 knockout aorta -----------------------------------------------------------------------------------------------
q = pd.read_csv(E / "A279_aorta_pairwise_truth/output/a354/pairs.csv")
q = q[q.stromal]
q = pd.concat([q[q.arm == "aligned"].assign(o=lambda d: range(len(d)) ), q[q.arm == "bmal1_ko"].assign(o=lambda d: range(len(d)))]).sort_values(["o", "arm"]).drop(columns="o")
g = ax["F"]
for i, (_, r) in enumerate(q.iloc[::-1].iterrows()):
    ko = r.arm == "bmal1_ko"
    g.plot([r.matched_q05, r.matched_q95], [i, i], color=C.NULL_MATCHED, lw=3.2, solid_capstyle="butt", zorder=1)
    g.plot(abs(r.clock_r), i, "D", color=C.PURPLE if ko else C.BLUE, ms=4.5, mec="white", mew=0.5, zorder=3)
g.set_yticks(range(len(q)), [f"{r.a[:3]}-{r.b[:3]}" for _, r in q.iloc[::-1].iterrows()])
g.set_xlim(0, 1)
g.set_xlabel("correlation between cell types")
g.tick_params(axis="y", length=0)
g.text(0.0, 1.03, "intact", color=C.BLUE, transform=g.transAxes, va="bottom")
g.text(1.0, 1.03, "knockout", color=C.PURPLE, transform=g.transAxes, va="bottom", ha="right")
print("F: n pairs", len(q))

# G  gate specificity ---------------------------------------------------------------------------------------------------
v = pd.read_csv(E / "A154_gate_calibration/output/v154_2_null.csv")
G = ax["J"]
y = np.arange(len(v))[::-1]
G.axvspan(0.05 - 0.0146, 0.05 + 0.0146, color=C.LIGHT, alpha=0.4, lw=0)
G.axvline(0.05, color=C.GREY, lw=0.6, ls="--")
for yi, (_, r) in zip(y, v.iterrows()):
    G.plot([r.wilson_lo, r.wilson_hi], [yi, yi], color=C.BLUE, lw=0.9)
    G.plot(r.share_p_lt_0_05 if "share_p_lt_0_05" in r else r["share_p_lt_0.05"], yi, "o", color=C.BLUE, ms=3)
G.set_yticks(y, [f"n {r.design.split('_')[0][1:]} K{r.design.split('_')[1][1:]} {'sc' if 'single' in r.design else 'bulk'}" for _, r in v.iterrows()])
G.set_xlim(0, 0.12)
G.set_xlabel("share of p < 0.05 without pairing")
G.tick_params(axis="y", length=0)
print("G: range", v["share_p_lt_0.05"].min().round(4), v["share_p_lt_0.05"].max().round(4))

# H  false claims vs power ----------------------------------------------------------------------------------------------
r = pd.read_csv(E / "A209_gate_companion/output/rates.csv")
H = ax["K"]
Wr = r[r.arm == "W"]
H.plot(Wr.true_c, Wr.claim_matched, "-o", color=C.BLUE, ms=3, lw=1.2, label="gate + gene set")
H.plot(Wr.true_c, Wr.claim_gate, "-o", color=C.GREY, ms=3, lw=1.2, label="gate alone")
Nr = r[r.arm == "N"]
H.plot(Nr.true_c, Nr.claim_gate, "--o", color=C.GREY, ms=3, lw=0.8, mfc="white")
H.plot(Nr.true_c, Nr.claim_matched, "--o", color=C.BLUE, ms=3, lw=0.8, mfc="white")
H.set_xlabel("simulated coupling")
H.set_ylabel("claim rate")
H.set_ylim(-0.03, 1.05)
H.legend([Line2D([], [], color=C.BLUE, marker="o", ms=3, lw=1.2), Line2D([], [], color=C.GREY, marker="o", ms=3, lw=1.2), Line2D([], [], color=C.INK, ls="--", marker="o", mfc="white", ms=3, lw=0.8)], ["gate + gene set", "gate alone", "no clock"], loc="center right", frameon=False, handlelength=1.8)
print("H: W gate+set", Wr.claim_matched.round(2).tolist(), "N gate", Nr.claim_gate.round(2).tolist())

# I  LR' vs C -----------------------------------------------------------------------------------------------------------
ra = pd.read_csv(E / "A501_pattern_likelihood_offset/output/rates.csv")
I = ax["L"]
nullrow = ra.scenario.str.startswith("N")
pf.identity(I, ra.call_C[~nullrow], ra.call_LR[~nullrow], color=C.BLUE, s=10, lim=(-0.03, 1.03), ticks=[0, 0.5, 1])
I.scatter(ra.call_C[nullrow], ra.call_LR[nullrow], s=10, color=C.PURPLE, linewidths=0, zorder=3)
I.set_xlabel("patterned, C")
I.set_ylabel("patterned, LR'")
I.text(0.97, 0.03, "no clock", color=C.PURPLE, transform=I.transAxes, ha="right")
I.text(0.03, 0.96, "clock", color=C.BLUE, transform=I.transAxes, va="top")
print("I: cells with clock", int((~nullrow).sum()), "LR' higher in", int((ra.call_LR[~nullrow] > ra.call_C[~nullrow]).sum()), "; null max LR'", round(ra.call_LR[nullrow].max(), 3), "null max C", round(ra.call_C[nullrow].max(), 3))

# L  spread bias --------------------------------------------------------------------------------------------------------
b8 = pd.read_csv(E / "A258_spread_bias/output/v258_1_bias.csv")
b8 = b8[(b8.psi_anchor == 0.05) & (b8.case_window == "10-14")]
L = ax["M"]
for comp, ls in (("T cell", "-"), ("fibroblast", ":")):
    d_ = b8[b8.comp == comp].sort_values("n")
    L.errorbar(d_.n, d_.d_star_arm, yerr=d_.d_star_sem_arm, color=C.BLUE, ls=ls, lw=1, marker="o", ms=2.5, elinewidth=0.5)
    L.errorbar(d_.n, d_.d_star_pooled, yerr=d_.d_star_sem_pooled, color=C.ORANGE, ls=ls, lw=1, marker="o", ms=2.5, elinewidth=0.5)
L.axhline(0, color=C.GREY, lw=0.5, ls="--")
L.set_xticks([40, 80, 200])
L.set_xlabel("persons")
L.set_ylabel("bias of d*")
L.text(0.97, 0.62, "arm prior", color=C.BLUE, transform=L.transAxes, ha="right")
L.text(0.97, 0.46, "pooled prior", color=C.ORANGE, transform=L.transAxes, ha="right")
print("L:", b8.groupby(["comp", "n"])[["d_star_arm", "d_star_pooled"]].first().round(3).to_dict("index"))

# M  rotation: implied against protocol hour (A252, A256) -------------------------------------------------------------------
r52 = pd.read_csv(E / "A252_elapsed_time/output/score_datasets.csv")
r56 = pd.read_csv(E / "A256_elapsed_replication/output/score_cells.csv")
Mx = ax["G"]
pf.identity(Mx, r52.protocol_midpoint_h, r52.implied_midpoint_h, color=C.BLUE, s=10, lim=(8, 18.5), ticks=[9, 12, 15, 18])
Mx.scatter(r56.protocol_midpoint_h, r56.implied_midpoint_h, s=10, color=C.ORANGE, linewidths=0, zorder=3)
Mx.set_xlabel("protocol midpoint [h]")
Mx.set_ylabel("implied by clock genes [h]")
Mx.text(0.04, 0.96, "first study", color=C.BLUE, transform=Mx.transAxes, va="top")
Mx.text(0.04, 0.86, "replication", color=C.ORANGE, transform=Mx.transAxes, va="top")
allc = pd.concat([r52[["protocol_midpoint_h", "implied_midpoint_h"]], r56[["protocol_midpoint_h", "implied_midpoint_h"]]])
print("M: cells", len(allc), "within 1 h", int((abs(allc.implied_midpoint_h - allc.protocol_midpoint_h) <= 1).sum()), "within 2 h", int((abs(allc.implied_midpoint_h - allc.protocol_midpoint_h) <= 2).sum()))

# N  recorded hour read by the clock genes ---------------------------------------------------------------------------------
hs = pd.read_csv(C.DATA / "fig1_hour_of_death_sets.csv")
a200 = pd.read_csv(E / "A200_breast_surgery_rerun/output/tests.csv").iloc[0]
Nx = ax["H"]
Nx.plot([a200.pseudo_median, a200.pseudo_q95], [1, 1], color=C.NULL_MATCHED, lw=3, solid_capstyle="butt", zorder=1)
Nx.plot(a200.value, 1, "D", color=C.BLUE, ms=4.5, mec="white", mew=0.5, zorder=3)
rng_ = np.random.default_rng(0)
for kind, col in (("matched", pf.NULL_GREYS[0]), ("responsive", pf.NULL_GREYS[1])):
    v = hs[hs.kind == kind].R.to_numpy()
    Nx.scatter(v, 0 + (0.12 if kind == "matched" else -0.12) + rng_.uniform(-0.07, 0.07, len(v)), s=2, color=col, linewidths=0, alpha=0.7)
    Nx.plot([np.quantile(v, .95)] * 2, [-0.26 + (0.24 if kind == "matched" else 0), -0.02 + (0.24 if kind == "matched" else 0)], color=pf.NULL_GREYS[1], lw=0.9)
Nx.plot(float(hs[hs.kind == "clock"].R.iloc[0]), 0, "D", color=C.BLUE, ms=4.5, mec="white", mew=0.5, zorder=3)
Nx.set_yticks([1, 0], ["breast, surgery hour", "GTEx, hour of death"])
Nx.set_ylim(-0.6, 1.5)
Nx.tick_params(axis="y", length=0)
Nx.set_xlabel("correlation with recorded hour")
Nx.set_xlim(-0.2, 0.8)
print("N: breast", round(a200.value, 3), "median", round(a200.pseudo_median, 3), "q95", round(a200.pseudo_q95, 3), "| hour of death", round(float(hs[hs.kind == "clock"].R.iloc[0]), 3), "q95 resp", round(float(np.quantile(hs[hs.kind == "responsive"].R, .95)), 3))

# O  pooled rotation against gene sets ------------------------------------------------------------------------------------
rs = pd.read_csv(C.DATA / "fig1_rotation_sets.csv")
pf.null_strip(ax["I"], ["adipose, 15 men"], [float(rs[rs.kind == "clock"].rho.iloc[0])], {"matched": [rs[rs.kind == "matched"].rho.to_numpy()], "responsive": [rs[rs.kind == "responsive"].rho.to_numpy()]}, colors=[C.BLUE], ms=4)
ax["I"].set_xlabel("rotation with elapsed time")
ax["I"].set_xlim(-0.6, 1.6)
ax["I"].set_box_aspect(0.25)

# P  breast surgery, Q  adipose --------------------------------------------------------------------------------------------
wrap = lambda h_: (np.asarray(h_, float) + 12) % 24 - 12
bp = pd.read_csv(C.PRESENTATION / "output/living/breast_patients.csv")
Px = ax["N"]
Px.plot([8, 19], [8, 19], color=C.GREY, lw=0.6, ls="--", zorder=1)
Px.scatter(bp.resection_h, bp.resection_h + wrap(bp.internal_h - bp.resection_h), s=9, color=C.BLUE, linewidths=0, zorder=3)
Px.set_xlim(8, 19); Px.set_ylim(8, 19); Px.set_box_aspect(1)
Px.set_xticks(range(8, 19, 2)); Px.set_yticks(range(8, 19, 2))
Px.set_xlabel("resection hour [h]"); Px.set_ylabel("internal time [h]")
ad = pd.read_csv(E / "A113_living_time/output/a113_phases.csv").query("dataset == 'adipose GSE104674'")
off = np.angle(np.exp(1j * Wc * (ad.phase_h - ad.time_h)).mean()) / Wc
ad = ad.assign(internal=ad.time_h + wrap(ad.phase_h - off - ad.time_h))
Qx = ax["O"]
Qx.plot([-3, 20], [-3, 20], color=C.GREY, lw=0.6, ls="--", zorder=1)
Qx.scatter(ad.time_h + np.random.default_rng(0).uniform(-0.35, 0.35, len(ad)), ad.internal, s=6, color=C.BLUE, alpha=0.35, linewidths=0)
for t_, g_ in ad.groupby("time_h"):
    z = np.exp(1j * Wc * g_.internal).mean()
    Qx.errorbar([t_], [t_ + wrap(np.angle(z) / Wc - t_)], yerr=np.sqrt(-2 * np.log(abs(z))) / Wc, fmt="o", color=C.BLUE, ms=3.5, lw=1, capsize=0, zorder=3)
Qx.set_xlim(-2, 18); Qx.set_ylim(-3, 20); Qx.set_box_aspect(1)
Qx.set_xticks([0, 6, 12, 18]); Qx.set_yticks([0, 6, 12, 18])
Qx.set_xlabel("zeitgeber time [h]"); Qx.set_ylabel("internal time [h]")
print("P/Q: breast", len(bp), "adipose", len(ad))

for k, t in dict(A="other donors as truth", B="heart surgery", C="one person, core loop", D="cell line control", E="inverted feeding", F="",
                 G="two biopsies", H="recorded hour", I="elapsed time", J="no pairing", K="false claims", L="pattern test", M="host spread",
                 N="breast surgery", O="adipose biopsies").items():
    ax[k].set_title(t, loc="left", fontsize=7, color=C.INK)
fig = W.finalize()
C.save(fig, "figS1")
