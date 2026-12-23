"""Figure S2. The healthy reference in detail (second drawing, 2026-12-23; plan: SUPPLEMENT_PLAN.md). Words as in the main figures:
"volume" = relative amplitude (gain), drawn as a fold; matched / stress genes = expression-matched / stress-responsive gene sets.
Aggregates only; no GTEx per-donor value is drawn or written. Status R = registered, C = calibration / companion.

 A  blood is the exception: rank of the clock genes' hour-of-death rhythm among all genes, per tissue group; bars = 95 % of matched genes (light)
    and 5 to 95 % of stress genes (dark); open red = leukocyte mix taken out (A376). exploratory/A376_blood_layers/output/tissues.csv. R.
 B  the brain's lower coupling is shared by other genes: brain over other organs, coupling fold, clock diamond over 200 + 200 gene sets
    (A263, A289). exploratory/A263_companions/output/sets_*.csv. R.
 C  volume ratios of post-mortem organs are not shown in the living: two tissues of one person, volume ratio, living 90 % interval (open = too few
    people) against the GTEx ratio (A355). exploratory/A355_living_gain_ratios/output/score_*.csv. R (limit).
 D, E  organs keep their volume rank between species: baboon against sheep, human against baboon (A384). A383_species_organisation/output/gains_a384.csv. C.
 F  the rank correlations against 200 matched gene sets, per pair and their mean (A384). companion_fits.csv, tests_a384.csv. C.
 G  cell classes differ little in volume: class volume over endothelium, 14 genes (filled) and core genes (open) (A293 part 3, A350). R.
 H  cell mix does not move the phase: phase change per SD of the stromal-vascular and lymphocyte score, per tissue and pooled (A295). R.
 I  what the atlases can detect: share of cell types in which a spiked-in shift is seen (A443). C.
 J  a person's volume is not technical: share of the shared-volume agreement kept after each correction (A375). R.
 K  living women (fat and skin of one biopsy, 680 women): shared volume statistics against matched and stress genes; open = the size expected from
    GTEx deaths; dotted = 95 % of what timing alone gives, first statistic only (A366, A368). R (registered FAIL twice).
Not drawn (notes/figS2.md): macrophage and cortex classes (A288, A274, A280), adrenal place (A296, A299), sheep glucocorticoid link (A386).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

import paperfig as pf
import _common as C

sys.path.insert(0, str(C.PRESENTATION / "scripts"))
from _systems import COLOR as SYS, baboon_system  # noqa: E402

pf.use_style("journal")
E = C.EXP
SM = pf.small()
W = pf.Layout("LLL;ABC;DEF;GHI;JKK", width=pf.DOUBLE_COLUMN, row_heights=[9, 42, 50, 40, 40], hgap=7, wgap=7, aspect={"D": 1, "E": 1})
ax = W.axes


def fold_axis(a_, axis, ticks):
    """Log-scaled axis with fold ticks."""
    s = a_.xaxis if axis == "x" else a_.yaxis
    (a_.set_xscale if axis == "x" else a_.set_yscale)("log")
    s.set_major_locator(__import__("matplotlib").ticker.FixedLocator(ticks))
    s.set_major_formatter(lambda v, _: f"{v:g}")
    s.set_minor_locator(__import__("matplotlib").ticker.NullLocator())


# top legend: what repeats ----------------------------------------------------------------------------------------------------
L = ax["L"]
L.axis("off")
h1 = [Line2D([], [], ls="", marker="D", ms=4.5, color=C.BLUE, mew=0), Line2D([], [], ls="", marker="o", ms=3, color=C.NULL_MATCHED, mew=0),
      Line2D([], [], ls="", marker="o", ms=3, color=C.NULL_RESPONSIVE, mew=0), Line2D([], [], ls="", marker="|", ms=7, mew=1.0, color=C.NULL_RESPONSIVE),
      Line2D([], [], ls="", marker="s", ms=3.4, color=C.BLUE, mew=0)]
l1 = ["clock genes", "matched genes", "stress genes", "95 % of gene sets", "core genes only"]
leg1 = L.legend(h1, l1, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=5, frameon=False, columnspacing=1.2, handletextpad=0.2, borderpad=0.1, fontsize=SM)
L.add_artist(leg1)
sys_keys = [k for k in SYS if k != "brain, eye"]
L.legend([Line2D([], [], ls="", marker="o", ms=3, color=SYS[k], mew=0) for k in sys_keys], sys_keys, loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=5,
         frameon=False, columnspacing=1.2, handletextpad=0.2, borderpad=0.1, fontsize=SM)

# A  blood layers ---------------------------------------------------------------------------------------------------------
t = pd.read_csv(E / "A376_blood_layers/output/tissues.csv")
raw = t[t.adjustment == "none"].set_index("tissue")
adj = t[t.adjustment == "composition"].set_index("tissue")
brain = [i for i in raw.index if i.startswith("Brain")]
solid = [i for i in raw.index if i not in brain and i not in ("Whole Blood", "Testis")]
rows = [("blood", ["Whole Blood"]), ("testis", ["Testis"]), ("brain", brain), ("solid tissues", solid)]
a = ax["A"]
X0 = 0  # the bars of the gene sets start at rank 0
for k, (name, members) in enumerate(rows):
    y = len(rows) - 1 - k
    r = raw.loc[members]
    a.plot([X0, r.matched_q95.median()], [y, y], color=C.NULL_MATCHED, lw=6, solid_capstyle="butt", alpha=0.55, zorder=1)
    a.plot([r.responsive_q05.median(), r.responsive_q95.median()], [y, y], color=C.NULL_RESPONSIVE, lw=6, solid_capstyle="butt", alpha=0.7, zorder=2)
    col = C.RED if name == "blood" else C.BLUE
    jit = np.linspace(-0.25, 0.25, len(members)) if len(members) > 1 else [0.0]
    a.scatter(r.clock, y + np.array(jit), s=12, color=col, zorder=4, linewidths=0)
a.scatter(adj.loc["Whole Blood", "clock"], 3, s=16, facecolor="white", edgecolor=C.RED, lw=0.9, zorder=5)
a.annotate("cell mix removed", (adj.loc["Whole Blood", "clock"], 3), xytext=(0, -7), textcoords="offset points", ha="left", va="top", fontsize=SM, color=C.RED)
a.text(8, 0.27, "matched genes", fontsize=SM, color="#8a8a8a", ha="left", va="bottom")
a.text(51, 0.27, "stress genes", fontsize=SM, color=C.NULL_RESPONSIVE, ha="center", va="bottom")
a.set_yticks(range(len(rows)), [r[0] for r in rows][::-1])
a.set_ylim(-0.6, len(rows) - 0.4)
a.set_xlim(0, 104)
a.set_xticks([0, 50, 100])
a.set_xlabel("rank of the daily rhythm\namong all genes [%]")
a.tick_params(axis="y", length=0)
print("A: blood", raw.loc["Whole Blood", ["clock", "responsive_q95", "matched_q95"]].round(1).to_dict(), "after composition", round(adj.loc["Whole Blood", "clock"], 1),
      "| clock above responsive q95 in", int((raw.clock > raw.responsive_q95).drop("Whole Blood").sum()), "of", len(raw) - 1)

# B  brain coupling vs gene sets --------------------------------------------------------------------------------------------
sp = ["human", "baboon", "sheep"]
nulls = {"matched": [], "responsive": []}
obs = []
for s_ in sp:
    d = pd.read_csv(E / f"A263_companions/output/sets_{s_}.csv")
    obs.append(float(d[d.kind == "clock"].L.iloc[0]))
    for fam in nulls:
        nulls[fam].append(d[d.kind == fam].L.to_numpy())
pf.null_strip(ax["B"], sp, np.exp(obs), {k: [np.exp(v) for v in vs] for k, vs in nulls.items()}, colors=[C.BLUE] * 3)
ax["B"].axvline(1, color=C.GREY, lw=0.5, ls="--", zorder=0)
fold_axis(ax["B"], "x", [0.01, 0.1, 1])
ax["B"].set_xlim(0.0015, 13)
ax["B"].set_xlabel("coupling in brain / other organs [fold]")
print("B: clock L", np.round(obs, 2), "pct of matched below clock", [round(100 * np.mean(n < o), 0) for n, o in zip(nulls["matched"], obs)],
      "responsive", [round(100 * np.mean(n < o), 0) for n, o in zip(nulls["responsive"], obs)])

# C  living gain ratios -----------------------------------------------------------------------------------------------------
pr = pd.read_csv(E / "A355_living_gain_ratios/output/score_pairs.csv")
po = pd.read_csv(E / "A355_living_gain_ratios/output/score_pooled.csv").iloc[0]
names = {"GSE119717": "omental / subcut. fat", "GSE39491": "cardia / oesophagus", "wu2020": "exposed / covered skin"}
lab = [names[x] for x in pr.test] + ["all pooled"]
est = list(pr.delta) + [po.delta]
lo, hi = list(pr.lo90) + [po.lo90], list(pr.hi90) + [po.hi90]
gt = list(pr.gtex_log_ratio) + [po.gtex_log_ratio]
dec = [bool(x) for x in list(pr.decidable) + [po.decidable]]
c = ax["C"]
yy = pf.intervals(c, lab, np.exp(est), np.exp(lo), np.exp(hi), colors=[C.BLUE] * 4, ref=1, filled=dec)
for i in range(len(lab)):
    c.plot([np.exp(gt[i])] * 2, [yy[i] - 0.3, yy[i] + 0.3], color=C.INK, lw=1.6, zorder=4)
fold_axis(c, "x", [0.5, 1, 2])
c.set_xlim(0.5, 2.4)
c.set_xlabel("volume ratio of the two tissues [fold]")
c.text(np.exp(est[0]) * 0.9, yy[0] + 0.55, "living", color=C.BLUE, ha="right", va="bottom", fontsize=SM)
c.text(np.exp(gt[0]) * 1.04, yy[0] + 0.55, "post-mortem", color=C.INK, ha="left", va="bottom", fontsize=SM)
c.set_ylim(-0.7, yy.max() + 1.05)
print("C: living delta", np.round(est, 3), "GTEx", np.round(gt, 3), "decidable", dec)

# D, E  cross-species volume ranks ------------------------------------------------------------------------------------------------
g = pd.read_csv(E / "A383_species_organisation/output/gains_a384.csv")
g["system"] = [baboon_system(b) for b in g.baboon]


def pair_panel(a_, x, y, xl, yl):
    d = g.dropna(subset=[x, y])
    a_.scatter(np.exp(d[x]), np.exp(d[y]), s=14, c=[SYS[s] for s in d.system], linewidths=0.4, edgecolors="white", zorder=3)
    m, b0 = np.polyfit(d[x], d[y], 1)
    xs = np.array([d[x].min(), d[x].max()])
    a_.plot(np.exp(xs), np.exp(m * xs + b0), color=C.GREY, lw=0.9, zorder=1)
    fold_axis(a_, "x", [0.5, 1, 2])
    fold_axis(a_, "y", [0.5, 1, 2])
    a_.set_xlim(0.3, 3.1)
    a_.set_ylim(0.3, 3.1)
    a_.set_xlabel(xl)
    a_.set_ylabel(yl)
    return len(d), spearmanr(d[x], d[y]).statistic


nb, rb = pair_panel(ax["D"], "log_gain_baboon", "log_gain_sheep", "volume in baboon [fold]", "volume in sheep [fold]")
nh, rh = pair_panel(ax["E"], "log_gain_human", "log_gain_baboon", "volume in human [fold]", "volume in baboon [fold]")
print("D/E: baboon-sheep n", nb, "rho", round(rb, 3), "| human-baboon n", nh, "rho", round(rh, 3))

# F  rank agreement vs gene sets ---------------------------------------------------------------------------------------------------
cf = pd.read_csv(E / "A383_species_organisation/output/companion_fits.csv")
cf = cf[cf.family == "a384"].dropna(subset=["tissue"])
# organ map of A384: (GTEx tissue, baboon code, sheep organ), as `ORGANS` in A383_species_organisation/scripts/a383_a384.py
ORG = [("Stomach", "STF", "Abomasum"), ("Adipose - Visceral (Omentum)", "OMF", "Caul adipose"), ("Adipose - Subcutaneous", "WAS", "Subcutaneous adipose"),
       ("Adrenal Gland", "ADC", "Adrenal"), ("Artery - Aorta", "AOR", "Artery"), ("Colon - Transverse", "ASC", "Colon"), ("Heart - Left Ventricle", "HEA", "Heart"),
       ("Kidney - Cortex", "KIC", "Kidney"), ("Liver", "LIV", "Liver"), ("Lung", "LUN", "Lung"), ("Muscle - Skeletal", "MUG", "Muscle"),
       ("Skin - Not Sun Exposed (Suprapubic)", "SKI", "Skin"), ("Thyroid", "THR", "Thyroid"), ("Esophagus - Muscularis", "OES", None),
       ("Colon - Sigmoid", "DEC", None), ("Prostate", "PRO", None), ("Testis", "TES", None), (None, "WAR", "Perirenal adipose"), (None, "DUO", "Duodenum"),
       (None, "ILE", "Ileum"), (None, "CEC", "Cecum"), (None, "SPL", "Spleen"), (None, "BOM", "Bone marrow"), (None, "MEL", "Lymph node")]
col_of = {"human": 0, "baboon": 1, "sheep": 2}
PAIRS = (("human", "baboon"), ("human", "sheep"), ("baboon", "sheep"))
vals = {}
for (s_, st), d in cf.groupby(["species", "set"]):
    d = d.set_index("tissue").log_amp_rel
    vals[(s_, st)] = np.array([d.get(o[col_of[s_]], np.nan) if o[col_of[s_]] is not None else np.nan for o in ORG])
sets = sorted({k[1] for k in vals})


def rho_pair(v, a_, b_):
    m = np.isfinite(v[a_]) & np.isfinite(v[b_])
    return spearmanr(v[a_][m], v[b_][m]).statistic if m.sum() >= 4 else np.nan


null_p = [[] for _ in PAIRS] + [[]]
for st in sets:
    if not all((s_, st) in vals for s_ in col_of):
        continue
    v = {s_: vals[(s_, st)] for s_ in col_of}
    r = [rho_pair(v, a_, b_) for a_, b_ in PAIRS]
    for i, x in enumerate(r):
        null_p[i].append(x)
    null_p[3].append(np.nanmean(r))
null_p = [np.array(x) for x in null_p]
obs_p = [spearmanr(*(g[[f"log_gain_{a_}", f"log_gain_{b_}"]].dropna().T.to_numpy())).statistic for a_, b_ in PAIRS]
obs_p.append(float(np.mean(obs_p)))
labs = ["human, baboon", "human, sheep", "baboon, sheep", "mean"]
pf.null_strip(ax["F"], labs, obs_p, {"matched": null_p}, colors=[C.BLUE] * 4)
ax["F"].axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
ax["F"].set_xlabel("rank correlation of organ volumes")
tt = pd.read_csv(E / "A383_species_organisation/output/tests_a384.csv", index_col=0).value
print("F: observed", np.round(obs_p, 3), "stored T", round(float(tt["T"]), 3), "sets", len(null_p[3]), "q95 of T", round(float(np.nanquantile(null_p[3], .95)), 3), "stored", round(float(tt["matched_T_q95"]), 3))

# G  class gains ---------------------------------------------------------------------------------------------------------------------
cg = pd.read_csv(E / "A350_class_gain_core/output/compare.csv").set_index("family")
order = ["fibroblast_stromal", "mural", "parenchyma", "epithelial", "myeloid"]
nice = {"fibroblast_stromal": "fibroblast", "mural": "mural", "parenchyma": "parenchyma", "epithelial": "epithelium", "myeloid": "myeloid"}
colr = {"fibroblast_stromal": C.BROWN, "mural": C.BROWN, "parenchyma": C.PURPLE, "epithelial": C.GREEN, "myeloid": C.ORANGE}
gax = ax["G"]
gax.axvline(1, color=C.GREY, lw=0.5, ls="--", zorder=0)
for k, f in enumerate(order):
    y = len(order) - 1 - k
    r = cg.loc[f]
    for off, suf, filled in ((0.16, "14", True), (-0.16, "core", False)):
        est_, se_ = r[f"pooled_{suf}"], r[f"se_pooled_{suf}"]
        gax.plot(np.exp([est_ - 1.645 * se_, est_ + 1.645 * se_]), [y + off] * 2, color=colr[f], lw=1.0, zorder=2)
        gax.scatter(np.exp(est_), y + off, s=16 if filled else 12, marker="o" if filled else "s", color=colr[f], linewidths=0, zorder=3)
gax.set_yticks(range(len(order)), [nice[f] for f in order][::-1])
gax.set_ylim(-0.6, len(order) - 0.4)
gax.tick_params(axis="y", length=0)
fold_axis(gax, "x", [0.5, 1, 1.5])
gax.set_xlim(0.5, 1.7)
gax.set_xlabel("volume over endothelium [fold]")
print("G: pooled 14", cg.loc[order, "pooled_14"].round(3).to_dict())

# H  composition vs phase ----------------------------------------------------------------------------------------------------------------
ct = pd.read_csv(E / "A295_composition/output/tissues.csv")
tests = pd.read_csv(E / "A295_composition/output/tests.csv").set_index("score")
h = ax["H"]
h.axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
rng = np.random.default_rng(1)
for k, (sc, colr_, nm) in enumerate((("stromal_vascular", C.BROWN, "stromal-vascular"), ("lymphocyte", C.CYAN, "lymphocyte"))):
    y = 1 - k
    d = ct[ct.score == sc]
    h.scatter(d.phase_change_h, y + rng.uniform(-0.22, 0.22, len(d)), s=5, color=colr_, alpha=0.85, linewidths=0, zorder=2)
    r = tests.loc[sc]
    h.plot([r.phase_lo90, r.phase_hi90], [y, y], color=C.INK, lw=1.3, zorder=4)
    h.scatter(r.pooled_phase_change_h, y, s=22, marker="D", color=colr_, edgecolor=C.INK, lw=0.7, zorder=5)
h.set_yticks([1, 0], ["stromal-\nvascular\nscore", "lymphocyte\nscore"])
h.set_ylim(-0.6, 1.6)
h.set_xlim(-1.0, 2.7)
h.set_xticks([-1, 0, 1, 2])
blood = ct[(ct.tissue == "Whole Blood") & (ct.score == "lymphocyte")].phase_change_h.iloc[0]
h.text(blood, -0.32, "blood", ha="center", va="top", fontsize=SM, color=C.CYAN)
h.tick_params(axis="y", length=0)
h.set_xlabel("phase change per SD of score [h]")
print("H: pooled phase", tests.pooled_phase_change_h.round(3).to_dict(), "tissues", ct.groupby("score").size().to_dict())

# I  power --------------------------------------------------------------------------------------------------------------------------------------------
pw = pd.read_csv(E / "celltype_organ_atlas/output/a443_summary.csv")
pw = pw[pw.kind == "phase"]
ia = ax["I"]
orgs = ["lung", "heart", "liver", "kidney", "colon"]
ends = []
for o_ in orgs:
    d = pw[pw.set == o_].sort_values("abs_target")
    ia.plot(d.abs_target, 100 * d.detected, color=C.LIGHT, lw=0.8, zorder=1)
    ends.append(100 * d.detected.iloc[-1])
d = pw[pw.set == "all"].sort_values("abs_target")
ia.plot(d.abs_target, 100 * d.detected, color=C.BLUE, lw=2.0, marker="o", ms=3, zorder=3)
ia.set_xticks([1, 2, 3])
ia.set_xlim(0.85, 3.08)
ia.set_ylim(-3, 100)
pf.end_labels(ia, 3, ends + [100 * d.detected.iloc[-1]], orgs + ["all types"], colors=[C.GREY] * 5 + [C.BLUE], dx=0.03, lead=0.05)
ia.set_xlabel("shift added to a cell type [h]")
ia.set_ylabel("cell types detected [%]")
print("I: all", (100 * d.detected).round(1).tolist())

# J  scale confounds ----------------------------------------------------------------------------------------------------------------------------------
sc = pd.read_csv(E / "A375_scale_confounds/output/tests.csv")
var = ["batch", "centre", "markers", "genome_pcs", "all"]
nm = {"batch": "batch", "centre": "centre", "markers": "cell mix", "genome_pcs": "main axes", "all": "all together"}
j = ax["J"]
j.axvline(100, color=C.GREY, lw=0.5, ls="--", zorder=0)
for k, v in enumerate(var):
    y = len(var) - 1 - k
    for off, gs, filled in ((0.15, "14 genes", True), (-0.15, "core", False)):
        r = sc[(sc.gene_set == gs) & (sc.variant == v)].iloc[0]
        j.scatter(100 * r.ratio_to_none, y + off, s=17 if filled else 13, marker="o" if filled else "s", color=C.BLUE, linewidths=0, zorder=3)
j.set_yticks(range(len(var)), [nm[v] for v in var][::-1])
j.set_ylim(-0.6, len(var) - 0.4)
j.set_xlim(70, 102)
j.tick_params(axis="y", length=0)
j.set_xlabel("volume agreement kept after removing [%]")
print("J: kept (all removed)", sc[sc.variant == "all"][["gene_set", "ratio_to_none"]].round(3).to_dict("records"))

# K  living women ---------------------------------------------------------------------------------------------------------------------------------------------
t66 = pd.read_csv(E / "A366_muther_timing/output/tests.csv").iloc[0]
t68 = pd.read_csv(E / "A368_muther_radial/output/tests.csv").iloc[0]
c66, c68 = pd.read_csv(E / "A366_muther_timing/output/companions.csv"), pd.read_csv(E / "A368_muther_radial/output/companions.csv")
rows_k = ["at any phase", "at the same\nphase"]
nul = {"matched": [c66[c66.kind == "matched"].corrected.to_numpy(), c68[c68.kind == "matched"].Q.to_numpy()],
       "responsive": [c66[c66.kind == "responsive"].corrected.to_numpy(), c68[c68.kind == "responsive"].Q.to_numpy()]}
pf.null_strip(ax["K"], rows_k, [t66.corrected_leverage, t68.Q], nul, colors=[C.BLUE] * 2)
p66, p68 = (pd.read_csv(E / f"{f}/output/power.csv", index_col=0)["value"] for f in ("A366_muther_timing", "A368_muther_radial"))
timing = float(p66["timing_only_corrected_q95"])  # only the first statistic is held back by timing; the bar of the second is the matched genes' (A368)
ax["K"].plot([timing] * 2, [0.62, 1.38], color=C.INK, lw=1.3, ls=":", zorder=6)
ax["K"].text(timing, 1.42, "95 % of what\ntiming alone gives", ha="center", va="bottom", fontsize=SM, color=C.INK)
as_gtex = [float(p66["expected_corrected_gtex"]), float(p68["alt_gtex_median"])]
ax["K"].scatter(as_gtex, [1, 0], marker="D", s=30, facecolor="white", edgecolor=C.BLUE, lw=1.0, zorder=7)
ax["K"].text(as_gtex[0] + 0.012, 1.0, "as large as in\nsudden deaths", ha="left", va="center", fontsize=SM, color=C.BLUE)
print("K: expected as in GTEx", np.round(as_gtex, 3))
ax["K"].set_ylim(-0.6, 1.95)
ax["K"].set_xlabel("volume shared by fat and skin of living women [statistic]")
print("K: leverage", round(t66.corrected_leverage, 3), "threshold", round(t66.threshold, 3), "| Q", round(t68.Q, 3), round(t68.threshold, 3))

fig = W.finalize(skip=("L",))
C.save(fig, "figS2")
