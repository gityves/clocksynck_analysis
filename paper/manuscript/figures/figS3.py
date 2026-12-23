"""Figure S3. Boundaries and controls of the oscillator frame (free format, one tall page; main-text Figure 3 carries the headline).

Panels (claim / source / status). Aggregates only; no GTEx per-donor value is drawn or written.
 A  measurement does not make coupling rise with volume: a perfectly locked tissue reads 0.94-0.98 at every GTEx design (grey, 5-95 % of
    simulated locked tissues), observed coupling of the 27 peripheral tissues against their clock volume (A291).
    exploratory/A291_attenuation/output/tissues.csv. R.
 B  gene-level noise does not create the shared variance: the clock's shared variance S against the 95th percentile of 200 matched and
    200 responsive sets under the gene-noise model, 27 tissues (A463b, A463c B2). exploratory/A463_projection_overdispersion/output/A463c/b2/b2_per_tissue.csv. R.
 C  personal departure (own term) of the clock against matched genes, per tissue: clock against the matched-set median (segment to the 95th percentile) (A294b).
    exploratory/A294_floor/output/tissues.csv. R (departure), D (arithmetic).
 D  boundary, across organs: own-noise slope b_t (own noise on squared gain), baboon (blue) and mouse datasets (A395; A397, A425). Not replicated in mouse. C / R.
 E  boundary, within organs: the own-noise slope kappa of intensive care (A412) and of conflicting mouse feeding drives (A415). C.
 F  boundary: the rhythmic outputs of baboon organs follow their organ's own departure no more than expected (rho 0.138 against the matched-set 95th percentile)
    (A413). exploratory/A395_baboon_timed_gain/output/a413/. C (FAIL).
 G  re-alignment time constants after a shift of behaviour (aorta, 6 h advance, 5 d; muscle, 12 h shift, 3.5 d): 1 / lambda from the share re-aligned. POST HOC, descriptive,
    arithmetic on the scored shifts (A201, A257) with the two design constants; an upper limit for the organs (it includes the central clock's own shift). E.
 H  per-subject estimators cannot see a shift: the smallest shift detectable at 80 % power in two blood designs against the 12 h maximum (A124, A156). C.
 I  forced desynchrony: the blood's rhythmic programme turns by 4.0 h and keeps 0.36 of its amplitude (clock face; the aligned programme is the grey needle) (A262). R.
Not drawn (notes/figS3.md): the fitted population-of-oscillators model (A310, inadequate), own term against cell sampling (A408), Bmal1-knockout own noise (A417, D),
gene-noise stage 1 (A463).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
import _common as C

pf.use_style("journal")
E = C.EXP
W = pf.Layout("ABC;DEF;GHI", width=pf.DOUBLE_COLUMN, row_heights=[50, 50, 50], hgap=8, wgap=7, polar=(), aspect={"I": 1})
ax = W.axes
LG = dict(frameon=False, bbox_to_anchor=(0.0, 1.0), loc="lower left", ncol=2, handletextpad=0.2, borderpad=0.1, columnspacing=0.8, handlelength=1.3)

# A  ceiling ---------------------------------------------------------------------------------------------------------------
t = pd.read_csv(E / "A291_attenuation/output/tissues.csv", index_col="tissue")
t = t[t.block == "periphery"]
a = ax["A"]
a.vlines(t.own_amplitude, t.c_ceil_q05, t.c_ceil_q95, color=C.LIGHT, lw=2.2, zorder=1)
a.scatter(t.own_amplitude, t.c_ceil, s=9, color=C.GREY, zorder=2, linewidths=0)
a.scatter(t.own_amplitude, t.coupling, s=11, color=C.BLUE, zorder=3, linewidths=0)
a.set_ylim(0, 1.05)
a.set_xlabel("clock volume of the tissue")
a.set_ylabel("coupling")
a.legend([Line2D([], [], marker="o", color=C.BLUE, ls="", ms=3), Line2D([], [], marker="o", color=C.GREY, ls="", ms=3)], ["observed", "perfect lock"], **LG)
print("A: tissues", len(t), "ceiling range", round(t.c_ceil.min(), 3), round(t.c_ceil.max(), 3), "coupling range", round(t.coupling.min(), 2), round(t.coupling.max(), 2))

# B  gene-noise model -------------------------------------------------------------------------------------------------------
b2 = pd.read_csv(E / "A463_projection_overdispersion/output/A463c/b2/b2_per_tissue.csv")
b2 = b2[b2["mode"] == "E0"]
b = ax["B"]
lim = (0.3, 20)
b.plot(lim, lim, color=C.GREY, lw=0.6, ls="--", zorder=0)
for fam, col in (("matched", C.NULL_MATCHED), ("responsive", C.NULL_RESPONSIVE)):
    d = b2[b2.family == fam]
    b.scatter(d.companion_q95_S, d.clock_S, s=9, color=col, linewidths=0, zorder=2, label=fam)
b.set_xscale("log")
b.set_yscale("log")
b.set_xlim(*lim)
b.set_ylim(*lim)
b.set_xticks([0.5, 1, 2, 4, 8, 16], ["0.5", "1", "2", "4", "8", "16"])
b.set_yticks([0.5, 1, 2, 4, 8, 16], ["0.5", "1", "2", "4", "8", "16"])
b.minorticks_off()
b.set_box_aspect(1)
b.set_xlabel("gene sets, 95th percentile of S")
b.set_ylabel("clock genes, S")
b.legend(loc="upper left", frameon=False, handletextpad=0.1, borderpad=0.1, markerscale=1.2)
for fam in ("matched", "responsive"):
    d = b2[b2.family == fam]
    print("B:", fam, int((d.clock_S > d.companion_q95_S).sum()), "of", len(d), "above the 95th percentile")

# C  departure vs matched ---------------------------------------------------------------------------------------------------------
tt = pd.read_csv(E / "A294_floor/output/tissues.csv", index_col="tissue")
c = ax["C"]
c.plot([0.3, 6], [0.3, 6], color=C.GREY, lw=0.6, ls="--", zorder=0)
c.vlines(tt.own_matched_median, tt.own_matched_median, tt.own_matched_q95, color=C.LIGHT, lw=1.0, zorder=1)
c.scatter(tt.own_matched_median, tt.own, s=11, color=C.BLUE, zorder=3, linewidths=0)
c.set_xscale("log")
c.set_yscale("log")
c.set_xlim(0.3, 6)
c.set_ylim(0.3, 6)
c.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
c.set_yticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
c.minorticks_off()
c.set_box_aspect(1)
c.set_xlabel("matched genes, own noise [median]")
c.set_ylabel("clock genes, own noise")
c.legend([Line2D([], [], color=C.LIGHT, lw=1.5)], ["matched 95th percentile"], loc="lower left", bbox_to_anchor=(0.0, 1.0), frameon=False, borderpad=0.1, handlelength=1.0)
print("C: tissues", len(tt), "above matched median", int((tt.own > tt.own_matched_median).sum()), "above q95", int((tt.own > tt.own_matched_q95).sum()), "median fold", round(float(np.exp(tt.log_ratio.median())), 2))

# D  b_t across datasets ----------------------------------------------------------------------------------------------------------
bab = pd.read_csv(E / "A395_baboon_timed_gain/output/tests.csv")
bab = bab[(bab.readout == "14 genes") & (bab.slope == "b_t corrected")].iloc[0]
mo = pd.read_csv(E / "A395_baboon_timed_gain/output/mouse/tests.csv")
mo = mo[(mo.readout == "14 genes") & (mo.slope == "b_t corrected")].iloc[0]
a425 = pd.read_csv(E / "A395_baboon_timed_gain/output/a425/tests.csv")
a425 = a425[(a425.readout == "14 genes") & (a425.slope == "b_t corrected")]
rows = ["baboon", "mouse"] + [f"mouse, waveform {i + 1}" for i in range(len(a425))]
est = [bab.value, mo.value] + list(a425.value)
lo = [bab.lo90, mo.lo90] + list(a425.lo90)
hi = [bab.hi90, mo.hi90] + list(a425.hi90)
col = [C.BLUE] + [C.BROWN] * (len(rows) - 1)
d_ = ax["D"]
for x_, ls in ((0, ":"), (0.5, "--"), (1, ":")):
    d_.axvline(x_, color=C.GREY, lw=0.6, ls=ls, zorder=0)
y = pf.intervals(d_, rows, est, lo, hi, colors=col, ref=None)
d_.set_xlabel("own noise on squared gain, slope b$_t$")
d_.set_xlim(-0.3, 1.5)
print("D: rows", rows, "est", np.round(est, 2))

# E  kappa across contexts ---------------------------------------------------------------------------------------------------------
k1 = pd.read_csv(E / "A412_icu_own_noise/output/score_kappa.csv")
k1 = k1[k1.design == "matched"].set_index("gene_set")
k2 = pd.read_csv(E / "A322_conflicting_drives/output/a415/score_kappa.csv").set_index("subset")
rows_e = ["intensive care, 14 genes", "intensive care, core loop", "mouse feeding, both", "mouse feeding, study 1", "mouse feeding, study 2"]
vals_e = [k1.loc["14 genes"], k1.loc["core"], k2.loc["all"], k2.loc["manella2021"], k2.loc["xin2021"]]
e_ = ax["E"]
for x_, ls in ((0, ":"), (0.5, "--"), (1, ":")):
    e_.axvline(x_, color=C.GREY, lw=0.6, ls=ls, zorder=0)
pf.intervals(e_, rows_e, [v.kappa for v in vals_e], [v.lo90 for v in vals_e], [v.hi90 for v in vals_e], groups=[0, 0, 1, 1, 1],
             colors=[C.CYAN, C.CYAN, C.ORANGE, C.ORANGE, C.ORANGE], ref=None, filled=[1, 1, 1, 0, 0], group_gap=0.25)
e_.set_xlabel("own noise on shared rhythm, slope $\\kappa$")
e_.set_xlim(-0.4, 1.1)
print("E: kappa", [round(v.kappa, 3) for v in vals_e])

# F  outputs follow organ departure -----------------------------------------------------------------------------------------------------
tf = pd.read_csv(E / "A395_baboon_timed_gain/output/a413/tests.csv").iloc[0]
cf = pd.read_csv(E / "A395_baboon_timed_gain/output/a413/companions.csv")
pf.null_strip(ax["F"], ["outputs"], [tf.value], {"matched": [cf.rho_med.to_numpy()]}, colors=[C.ORANGE])
ax["F"].axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
ax["F"].set_xlabel("outputs follow organ departure [rho]")
ax["F"].set_ylim(-0.9, 0.9)
ax["F"].legend([Line2D([], [], marker="o", ls="", color=C.NULL_MATCHED, ms=3), Line2D([], [], color=C.NULL_RESPONSIVE, lw=1.2)], ["matched sets", "95th percentile"], loc="lower left",
               frameon=False, bbox_to_anchor=(0.0, 1.0), ncol=2, handlelength=1.2, handletextpad=0.2, borderpad=0.1, columnspacing=0.8)
print("F: rho", round(tf.value, 3), "q95", round(tf.companion_q95, 3), "sets", len(cf))

# G  relaxation time constants (post hoc arithmetic) -----------------------------------------------------------------------------------
a201 = pd.read_csv(E / "A201_aorta_jetlag/output/tests.csv").iloc[0]
ns = pd.read_csv(C.PRESENTATION / "output/nightshift/summary.csv", index_col="gene_set")


def tau(moved, total_h, days):
    f = np.clip(np.abs(moved) / total_h, 1e-3, 0.999)
    return -days / np.log1p(-f)


cases = [("aorta, 6 h advance", a201.estimate, a201.lo90, a201.hi90, 6.0, 5.0, C.BROWN),
         ("muscle, core loop, 12 h shift", ns.loc["core loop"].shift_h, ns.loc["core loop"].shift_lo90, ns.loc["core loop"].shift_hi90, 12.0, 3.5, C.BLUE),
         ("muscle, 14 genes, 12 h shift", ns.loc["14 genes"].shift_h, ns.loc["14 genes"].shift_lo90, ns.loc["14 genes"].shift_hi90, 12.0, 3.5, C.BLUE)]
rows_g, est_g, lo_g, hi_g, col_g = [], [], [], [], []
for nm, m, l, h_, tot, d_days, cc in cases:
    lo_m, hi_m = sorted((abs(l), abs(h_)))
    rows_g.append(nm)
    est_g.append(tau(m, tot, d_days))
    lo_g.append(tau(hi_m, tot, d_days))  # the larger shift is the faster one
    hi_g.append(tau(lo_m, tot, d_days))
    col_g.append(cc)
pf.intervals(ax["G"], rows_g, est_g, lo_g, hi_g, colors=col_g, ref=None, filled=[1, 1, 0])
ax["G"].set_xlabel("re-alignment time constant [days]")
ax["G"].set_xlim(0, 25)
print("G: tau", np.round(est_g, 1), "lo", np.round(lo_g, 1), "hi", np.round(hi_g, 1))

# H  estimator limits -----------------------------------------------------------------------------------------------------------------------
m1 = pd.read_csv(E / "A124_night_shift/output/mde.csv").iloc[0].mde_80
m2 = pd.read_csv(E / "A156_forced_desynchrony/output/mde.csv").iloc[0].mde80_h
h = ax["H"]
h.axvspan(12, 14.5, color=C.LIGHT, alpha=0.5, lw=0)
for k, (nm, v) in enumerate((("night shift, muscle", m1), ("forced desynchrony, blood", m2))):
    y = 1 - k
    h.plot([0, v], [y, y], color=C.GREY, lw=5, solid_capstyle="butt", zorder=2)
    h.scatter(v, y, s=16, color=C.INK, zorder=3, linewidths=0)
h.set_yticks([1, 0], ["night shift,\nmuscle", "forced desynchrony,\nblood"])
h.set_ylim(-0.6, 1.6)
h.set_xlim(0, 14.5)
h.set_xticks([0, 4, 8, 12])
h.tick_params(axis="y", length=0)
h.set_xlabel("smallest shift detected, 80 % power [h]")
h.annotate("> 12 h: beyond a half cycle", (13.2, 1.45), ha="center", va="top", fontsize=pf.small(), color=C.GREY, rotation=90)
print("H: MDE", round(m1, 2), round(m2, 2))

# I  blood forced desynchrony ----------------------------------------------------------------------------------------------------------------
pr = pd.read_csv(E / "A262_blood_misalignment/output/programs.csv")
r = pr[(pr.design == "D1 GSE48113") & (pr.program == "ALL_RHYTHMIC")].iloc[0]
i_ = ax["I"]
pf.clockface(i_, rmax=1.0, unit_ring=1.0)
pf.needles(i_, [0.0], [1.0], colors=[C.LIGHT], lw=1.8)
pf.needles(i_, [-r.shift_h], [r.ratio], colors=[C.ORANGE], lw=1.8, hour_lo=-r.shift_hi, hour_hi=-r.shift_lo)
i_.legend([Line2D([], [], color=C.LIGHT, lw=2), Line2D([], [], color=C.ORANGE, lw=2)], ["aligned", "misaligned"], loc="lower left", frameon=False,
          bbox_to_anchor=(0.9, 0.85), handlelength=1.0, borderpad=0.1)
print("I: shift", round(r.shift_h, 2), "ratio", round(r.ratio, 3), "interval", round(r.shift_lo, 2), round(r.shift_hi, 2))

fig = W.finalize()
C.save(fig, "figS3")
