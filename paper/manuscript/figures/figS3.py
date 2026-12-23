"""Figure S3. Damping in detail (second drawing, 2026-12-23; plan: SUPPLEMENT_PLAN.md). Words as in the main figures ("volume", "own noise",
"coupling"; matched / stress genes). Aggregates only; no GTEx per-donor value is drawn or written. R = registered, C = calibration /
companion, E = estimate (post hoc arithmetic).

 A  measurement alone would give high coupling at every volume: coupling of the 27 peripheral tissues (blue) against what a perfectly locked tissue
    would read in the same design (grey, 5 to 95 % of simulations) (A291). exploratory/A291_attenuation/output/tissues.csv. R.
 B  the shared rhythm exceeds gene sets: squared volume of the clock genes against 95 % of 200 matched and 200 stress gene sets under the gene-noise
    model (A463b, A463c B2). A463_projection_overdispersion/output/A463c/b2/b2_per_tissue.csv. R.
 C  organs have more own noise in the clock than in matched genes: ratio per organ, filled where beyond 95 % of matched sets (A294b).
    A294_floor/output/tissues.csv. R.
 D  does own noise grow with volume, across organs: slope in 33 baboon organs and 15 mouse organs (registered waveform filled; three alternative
    waveforms thin) (A395, A397, A425). C / R.
 E  within organs: slope in intensive care (A412) and under conflicting mouse feeding drives (A415; the two laboratories thin). C.
 F  outputs do not follow an organ's own noise beyond matched gene sets (baboon, A413). A395_baboon_timed_gain/output/a413/. C (fail).
 G  organs need about a week to re-align: time constant from the share of a behaviour shift completed (aorta 6 h; muscle 12 h) (A201, A257). POST HOC,
    descriptive arithmetic with the two design constants; an upper limit (includes the central clock's move).
 H  what single persons could show: smallest shift seen at 80 % power (A124, A156). C.
 I  forced desynchrony in blood: the rhythmic programme turns and loses amplitude (A262). R.
Not drawn (notes/figS3.md): the population-of-oscillators model (A310), own noise against cell sampling (A408), Bmal1 knockout (A417), gene noise stage 1 (A463).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator

import paperfig as pf
import _common as C

pf.use_style("journal")
E = C.EXP
SM = pf.small()
W = pf.Layout("AABBCC;DDEEFF;DDEEGG;HHHHII", width=pf.DOUBLE_COLUMN, row_heights=[46, 13, 22, 28], hgap=7, wgap=7, aspect={"A": 1, "B": 1, "I": 1})
ax = W.axes


def fold_axis(a_, axis, ticks):
    s = a_.xaxis if axis == "x" else a_.yaxis
    (a_.set_xscale if axis == "x" else a_.set_yscale)("log")
    s.set_major_locator(FixedLocator(ticks))
    s.set_major_formatter(lambda v, _: f"{v:g}")
    s.set_minor_locator(NullLocator())


def guides(a_, note0="same noise", note1="grows with\nvolume"):
    """Dashed guide lines at slope 0 and 1 with a label on top, as in Figure 3E."""
    for v, lab in ((0, note0), (1, note1)):
        a_.axvline(v, color=C.GREY, lw=0.8, ls="--", zorder=0)
        a_.text(v, 1.02, lab, transform=a_.get_xaxis_transform(), ha="center", va="bottom", color=C.GREY, fontsize=SM)


def forest(a_, rows, est, lo, hi, thin_rows=(), **kw):
    n_before = len(a_.lines)
    y = pf.intervals(a_, rows, est, lo, hi, ref=None, **kw)
    for i in thin_rows:
        a_.lines[n_before + 2 * i].set_linewidth(0.6)
    return y


# A  ceiling ---------------------------------------------------------------------------------------------------------------
t = pd.read_csv(E / "A291_attenuation/output/tissues.csv", index_col="tissue")
t = t[t.block == "periphery"]
a = ax["A"]
a.vlines(t.own_amplitude, t.c_ceil_q05, t.c_ceil_q95, color=C.LIGHT, lw=2.2, zorder=1)
a.scatter(t.own_amplitude, t.c_ceil, s=9, color=C.GREY, zorder=2, linewidths=0)
a.scatter(t.own_amplitude, t.coupling, s=11, color=C.BLUE, zorder=3, linewidths=0)
a.set_ylim(0, 1.25)
a.set_yticks([0, 0.5, 1])
a.set_xlabel("organ volume")
a.set_ylabel("coupling to body time")
a.text(0.04, 0.97, "if organs followed body time perfectly", transform=a.transAxes, color=C.GREY, va="top", fontsize=SM)
a.text(0.97, 0.05, "measured", transform=a.transAxes, color=C.BLUE, ha="right", va="bottom")
print("A: tissues", len(t), "ceiling range", round(t.c_ceil.min(), 3), round(t.c_ceil.max(), 3), "coupling range", round(t.coupling.min(), 2), round(t.coupling.max(), 2))

# B  gene-noise model -------------------------------------------------------------------------------------------------------
b2 = pd.read_csv(E / "A463_projection_overdispersion/output/A463c/b2/b2_per_tissue.csv")
b2 = b2[b2["mode"] == "E0"]
b = ax["B"]
lim = (0.09, 20)
b.plot(lim, lim, color=C.GREY, lw=0.6, ls="--", zorder=0)
for fam, col in (("matched", C.NULL_MATCHED), ("responsive", C.NULL_RESPONSIVE)):
    d = b2[b2.family == fam]
    b.scatter(d.companion_q95_S, d.clock_S, s=9, color=col, linewidths=0, zorder=2)
fold_axis(b, "x", [0.1, 1, 10])
fold_axis(b, "y", [0.1, 1, 10])
b.set_xlim(*lim)
b.set_ylim(*lim)
b.set_xlabel("squared volume, 95 % of gene sets")
b.set_ylabel("squared volume, clock genes")
dm, dr = b2[b2.family == "matched"], b2[b2.family == "responsive"]
b.text(0.1, 18, "matched genes", color="#999999", ha="left", va="top", fontsize=SM)
b.text(18, 0.75, "stress genes", color=C.NULL_RESPONSIVE, ha="right", va="top", fontsize=SM)
for fam in ("matched", "responsive"):
    d = b2[b2.family == fam]
    print("B:", fam, int((d.clock_S > d.companion_q95_S).sum()), "of", len(d), "above the 95th percentile")

# C  own noise against matched genes ---------------------------------------------------------------------------------------------
tt = pd.read_csv(E / "A294_floor/output/tissues.csv", index_col="tissue")
tt = tt.assign(fold=np.exp(tt.log_ratio), beyond=tt.own > tt.own_matched_q95).sort_values("fold", ascending=False)
c = ax["C"]
x = np.arange(len(tt))
c.axhline(1, color=C.GREY, lw=0.6, ls="--", zorder=0)
c.vlines(x, 1, tt.fold, color=C.BLUE, lw=0.8, zorder=2)
bd, fv = tt.beyond.to_numpy(), tt.fold.to_numpy()
c.scatter(x, fv, s=13, facecolor=np.where(bd, C.BLUE, "white"), edgecolor=C.BLUE, lw=0.8, zorder=3)
c.set_yscale("log")
fold_axis(c, "y", [1, 2, 4])
c.set_ylim(0.8, fv.max() * 1.3)
c.set_xticks([])
c.set_xlim(-1, len(tt))
c.set_xlabel("27 organs")
c.set_ylabel("own noise, clock over\nmatched genes [fold]")
c.text(0.97, 0.97, "filled: beyond 95 % of\nmatched genes", transform=c.transAxes, ha="right", va="top", color=C.BLUE, fontsize=SM)
print("C: filled order", tt.beyond.astype(int).tolist())
print("C: tissues", len(tt), "above matched median", int((tt.own > tt.own_matched_median).sum()), "above q95", int(tt.beyond.sum()), "median fold", round(float(np.exp(tt.log_ratio.median())), 2))

# D  b_t across datasets ----------------------------------------------------------------------------------------------------------
bab = pd.read_csv(E / "A395_baboon_timed_gain/output/tests.csv")
bab = bab[(bab.readout == "14 genes") & (bab.slope == "b_t corrected")].iloc[0]
mo = pd.read_csv(E / "A395_baboon_timed_gain/output/mouse/tests.csv")
mo = mo[(mo.readout == "14 genes") & (mo.slope == "b_t corrected")].iloc[0]
a425 = pd.read_csv(E / "A395_baboon_timed_gain/output/a425/tests.csv")
a425 = a425[(a425.readout == "14 genes") & (a425.slope == "b_t corrected") & (a425.waveform != "H")]  # H is the registered waveform (= mo)
rows = ["baboon", "mouse", "", "mouse, other\nwaveforms", ""]
est = [bab.value, mo.value] + list(a425.value)
lo = [bab.lo90, mo.lo90] + list(a425.lo90)
hi = [bab.hi90, mo.hi90] + list(a425.hi90)
col = [C.BLUE] + [C.BROWN] * 4
d_ = ax["D"]
forest(d_, rows, est, lo, hi, thin_rows=(2, 3, 4), colors=col, filled=[1, 1, 0, 0, 0], group_gap=0.0)
guides(d_)
d_.set_xlim(-0.3, 1.4)
d_.set_xlabel("growth of own noise with volume [slope]")
print("D: est", np.round(est, 2), "waveforms", list(a425.waveform))

# E  kappa across contexts ---------------------------------------------------------------------------------------------------------
k1 = pd.read_csv(E / "A412_icu_own_noise/output/score_kappa.csv")
k1 = k1[k1.design == "matched"].set_index("gene_set")
k2 = pd.read_csv(E / "A322_conflicting_drives/output/a415/score_kappa.csv").set_index("subset")
rows_e = ["intensive care,\nall clock genes", "intensive care,\ncore genes", "mouse fed at\nwrong time", "first laboratory", "second laboratory"]
vals_e = [k1.loc["14 genes"], k1.loc["core"], k2.loc["all"], k2.loc["manella2021"], k2.loc["xin2021"]]
e_ = ax["E"]
forest(e_, rows_e, [v.kappa for v in vals_e], [v.lo90 for v in vals_e], [v.hi90 for v in vals_e], thin_rows=(3, 4), groups=[0, 0, 1, 1, 1], group_gap=0.3,
       colors=[C.CYAN, C.CYAN, C.ORANGE, C.ORANGE, C.ORANGE], filled=[1, 1, 1, 0, 0], markers=["o", "s", "o", "o", "o"])
guides(e_, "same noise", "grows with\nshared rhythm")
e_.set_xlim(-0.4, 1.15)
e_.set_xlabel("growth of own noise with the\nshared rhythm [slope]")
print("E: kappa", [round(v.kappa, 3) for v in vals_e])

# F  outputs follow organ departure -----------------------------------------------------------------------------------------------------
tf = pd.read_csv(E / "A395_baboon_timed_gain/output/a413/tests.csv").iloc[0]
cf = pd.read_csv(E / "A395_baboon_timed_gain/output/a413/companions.csv")
pf.null_strip(ax["F"], [""], [tf.value], {"matched": [cf.rho_med.to_numpy()]}, colors=[C.ORANGE], ms=6)
ax["F"].axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
ax["F"].set_yticks([])
ax["F"].spines["left"].set_visible(False)
ax["F"].set_ylim(-0.5, 0.6)
ax["F"].text(-0.31, 0.3, "matched genes", color=C.GREY, ha="left", va="bottom", fontsize=SM)
ax["F"].text(tf.value, 0.28, "rhythmic outputs", color=C.ORANGE, ha="center", va="bottom", fontsize=SM)
ax["F"].set_xlabel("outputs follow organ's own noise\n[rank correlation]")
print("F: rho", round(tf.value, 3), "q95", round(tf.companion_q95, 3), "sets", len(cf))

# G  relaxation time constants (post hoc arithmetic) -----------------------------------------------------------------------------------
a201 = pd.read_csv(E / "A201_aorta_jetlag/output/tests.csv").iloc[0]
ns = pd.read_csv(C.PRESENTATION / "output/nightshift/summary.csv", index_col="gene_set")


def tau(moved, total_h, days):
    f = np.clip(np.abs(moved) / total_h, 1e-3, 0.999)
    return -days / np.log1p(-f)


cases = [("aorta, 6 h", a201.estimate, a201.lo90, a201.hi90, 6.0, 5.0, C.BROWN),
         ("muscle, 12 h,\ncore genes", ns.loc["core loop"].shift_h, ns.loc["core loop"].shift_lo90, ns.loc["core loop"].shift_hi90, 12.0, 3.5, C.BLUE),
         ("muscle, 12 h,\nall clock genes", ns.loc["14 genes"].shift_h, ns.loc["14 genes"].shift_lo90, ns.loc["14 genes"].shift_hi90, 12.0, 3.5, C.BLUE)]
rows_g, est_g, lo_g, hi_g, col_g = [], [], [], [], []
for nm, m, l, h_, tot, d_days, cc in cases:
    lo_m, hi_m = sorted((abs(l), abs(h_)))
    rows_g.append(nm)
    est_g.append(tau(m, tot, d_days))
    lo_g.append(tau(hi_m, tot, d_days))  # the larger shift is the faster one
    hi_g.append(tau(lo_m, tot, d_days))
    col_g.append(cc)
pf.intervals(ax["G"], rows_g, est_g, lo_g, hi_g, colors=col_g, ref=None, markers=["o", "s", "o"])
ax["G"].set_xlabel("time constant [days]")
ax["G"].set_xlim(0, 25)
print("G: tau", np.round(est_g, 1), "lo", np.round(lo_g, 1), "hi", np.round(hi_g, 1))

# H  estimator limits -----------------------------------------------------------------------------------------------------------------------
m1 = pd.read_csv(E / "A124_night_shift/output/mde.csv").iloc[0].mde_80
m2 = pd.read_csv(E / "A156_forced_desynchrony/output/mde.csv").iloc[0].mde80_h
h = ax["H"]
h.axvspan(12, 14.5, color=C.LIGHT, alpha=0.4, lw=0)
for k, (nm, v) in enumerate((("night shift, muscle", m1), ("forced desynchrony, blood", m2))):
    y = 1 - k
    h.plot([0, v], [y, y], color=C.GREY, lw=5, solid_capstyle="butt", zorder=2)
    h.scatter(v, y, s=16, color=C.INK, zorder=3, linewidths=0)
h.set_yticks([1, 0], ["night shift, muscle", "forced desynchrony,\nblood"])
h.set_ylim(-0.6, 1.6)
h.set_xlim(0, 14.5)
h.set_xticks([0, 4, 8, 12])
h.tick_params(axis="y", length=0)
h.set_xlabel("smallest shift one person could show [h]")
h.text(13.25, 0.5, "beyond\nhalf a day", ha="center", va="center", color=C.GREY, fontsize=SM)
print("H: MDE", round(m1, 2), round(m2, 2))

# I  blood forced desynchrony ----------------------------------------------------------------------------------------------------------------
pr = pd.read_csv(E / "A262_blood_misalignment/output/programs.csv")
r = pr[(pr.design == "D1 GSE48113") & (pr.program == "ALL_RHYTHMIC")].iloc[0]
i_ = ax["I"]
pf.clockface(i_, rmax=1.0, unit_ring=1.0, labels=False)
pf.needles(i_, [0.0], [1.0], colors=[pf.REFERENCE], lw=1.8)
pf.needles(i_, [-r.shift_h], [r.ratio], colors=[C.ORANGE], lw=1.8, hour_lo=-r.shift_hi, hour_hi=-r.shift_lo)
i_.plot([0], [0], "o", ms=3.2, mfc="white", mec=C.INK, mew=0.7, zorder=6)
i_.text(0, 1.1, "aligned", ha="center", va="bottom", color=pf.REFERENCE)
i_.text(-0.2, -0.25, "misaligned", ha="left", va="top", color=C.ORANGE)
i_.set(xlim=(-1.3, 1.3), ylim=(-1.08, 1.32))
print("I: shift", round(r.shift_h, 2), "ratio", round(r.ratio, 3), "interval", round(r.shift_lo, 2), round(r.shift_hi, 2))

fig = W.finalize()
C.save(fig, "figS3")
