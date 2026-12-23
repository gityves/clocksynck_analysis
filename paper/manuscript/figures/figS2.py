"""Figure S2. The healthy reference, details (free format, one tall page; the main-text Figure 2 carries the headline).

Panels (claim / source / status). Aggregates only; no GTEx per-donor value is drawn or written.
 A  blood is the exception: percentile of the clock genes' hour-of-death rhythm among all genes, with the stress-responsive
    sets (5-95 %) and the matched-set 95th percentile; blood against solid tissues and the 13 brain regions (A376; blood also
    after taking out leukocyte composition, open). exploratory/A376_blood_layers/output/tissues.csv. R.
 B  the brain's lower coupling is not specific to the clock genes: log ratio of median coupling, brain over periphery, clock
    (diamond) over 200 matched and 200 responsive sets (A263, A289). exploratory/A263_companions/output/sets_*.csv. R.
 C  living tissue does not show the GTEx gain ratios: log gain ratio of paired tissues of one person (blue, 90 % interval; open:
    not decidable) against the GTEx ratio (grey tick) (A355). exploratory/A355_living_gain_ratios/output/score_*.csv. R (limit).
 D, E  organ gain ranks agree across species: baboon against sheep (20 organs), human against baboon (17 organs), log gain
    (A384). exploratory/A383_species_organisation/output/gains_a384.csv. C.
 F  the rank agreement against 200 expression-matched gene sets, per species pair and as their mean T (A384). companion_fits.csv, tests_a384.csv. C.
 G  class gain relative to endothelium across organs, pooled over atlases with 90 % interval, 14 genes (filled) and core loop
    (open) (A293 part 3, A350). exploratory/A350_class_gain_core/output/compare.csv. R.
 H  composition does not move the phase of a sample's clock state: phase change per SD of the stromal-vascular and lymphocyte
    marker score, per tissue (dots) and pooled with 90 % interval (A295). exploratory/A295_composition/output/. R.
 I  what the atlases can detect: share of fine cell types in which a spiked-in phase shift is detected, by organ (A443). C (calibration).
 J  person volume is not technical: share of the shared-volume leverage kept after removing batch, centre, marker scores,
    genome PCs and all together (A375), 14 genes and core loop. exploratory/A375_scale_confounds/output/tests.csv. R.
 K  person volume in living women (fat and skin of one biopsy): the leverage and the radial statistic of A366 / A368 against matched
    and responsive sets and the timing-only threshold; GTEx-size volume is excluded, a smaller one not. exploratory/A366_*, A368_*. R.
Not drawn (notes/figS2.md): macrophages and cortex classes (A288, A274, A280), the adrenal's place (A296, A299), sheep GC link (A386).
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
from _systems import COLOR as SYS, baboon_system, gtex_system  # noqa: E402

pf.use_style("journal")
E = C.EXP
W = pf.Layout("ABC;DEF;GHI;JKK", width=pf.DOUBLE_COLUMN, row_heights=[47, 47, 47, 40], hgap=7, wgap=7,
              aspect={"D": 1, "E": 1})
ax = W.axes
BAND = "#e6e6e6"

def null_legend(a_, extra=()):
    """One row above a panel: the two gene-set families and their 95th-percentile tick."""
    h_ = [Line2D([], [], marker="o", ls="", color=C.NULL_MATCHED, ms=3), Line2D([], [], marker="o", ls="", color=C.NULL_RESPONSIVE, ms=3),
          Line2D([], [], color=C.NULL_RESPONSIVE, lw=1.2), *[e[0] for e in extra]]
    l_ = ["matched sets", "responsive sets", "95th percentile", *[e[1] for e in extra]]
    a_.legend(h_, l_, loc="lower left", frameon=False, bbox_to_anchor=(0.0, 1.0), ncol=2, handlelength=1.2, handletextpad=0.2, borderpad=0.1,
              columnspacing=0.8, labelspacing=0.2)


# A  blood layers ---------------------------------------------------------------------------------------------------------
t = pd.read_csv(E / "A376_blood_layers/output/tissues.csv")
raw = t[t.adjustment == "none"].set_index("tissue")
adj = t[t.adjustment == "composition"].set_index("tissue")
brain = [i for i in raw.index if i.startswith("Brain")]
solid = [i for i in raw.index if i not in brain and i not in ("Whole Blood", "Testis")]
rows = [("whole blood", ["Whole Blood"]), ("testis", ["Testis"]), ("brain", brain), ("solid tissues", solid)]
a = ax["A"]
for k, (name, members) in enumerate(rows):
    y = len(rows) - 1 - k
    r = raw.loc[members]
    lo, hi = r.responsive_q05.median(), r.responsive_q95.median()
    a.plot([lo, hi], [y, y], color=C.NULL_RESPONSIVE, lw=4, solid_capstyle="butt", alpha=0.55, zorder=1)
    a.plot([r.matched_q95.median()] * 2, [y - 0.3, y + 0.3], color=C.NULL_MATCHED, lw=1.6, zorder=1)
    col = C.RED if name == "whole blood" else C.BLUE
    jit = np.linspace(-0.22, 0.22, len(members)) if len(members) > 1 else [0.0]
    a.scatter(r.clock, y + np.array(jit), s=10, color=col, zorder=3, linewidths=0)
a.scatter(adj.loc["Whole Blood", "clock"], 3, s=14, facecolor="white", edgecolor=C.RED, lw=0.8, zorder=4)
a.set_yticks(range(len(rows)), [r[0] for r in rows][::-1])
a.set_ylim(-0.6, len(rows) - 0.4)
a.set_xlim(30, 102)
a.set_xlabel("hour-of-death rhythm\n[percentile among genes]")
a.tick_params(axis="y", length=0)
a.legend([Line2D([], [], color=C.NULL_RESPONSIVE, lw=4, alpha=0.55), Line2D([], [], color=C.NULL_MATCHED, lw=1.6), Line2D([], [], marker="o", ls="", mfc="white", mec=C.RED, ms=3)],
         ["responsive sets, 5-95 %", "matched sets, 95 %", "blood, composition out"], loc="lower left", frameon=False, bbox_to_anchor=(0.0, 1.0), ncol=2,
         handlelength=1.3, borderpad=0.1, columnspacing=0.8, labelspacing=0.2)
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
pf.null_strip(ax["B"], sp, obs, nulls, colors=[C.BLUE] * 3, horizontal=True)
ax["B"].axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
ax["B"].set_xlabel("coupling, brain / periphery [log]")
null_legend(ax["B"])
print("B: clock L", np.round(obs, 2), "pct of matched below clock", [round(100 * np.mean(n < o), 0) for n, o in zip(nulls["matched"], obs)],
      "responsive", [round(100 * np.mean(n < o), 0) for n, o in zip(nulls["responsive"], obs)])

# C  living gain ratios -----------------------------------------------------------------------------------------------------
pr = pd.read_csv(E / "A355_living_gain_ratios/output/score_pairs.csv")
po = pd.read_csv(E / "A355_living_gain_ratios/output/score_pooled.csv").iloc[0]
names = {"GSE119717": "omental / subcut. fat", "GSE39491": "cardia / oesophagus", "wu2020": "exposed / covered skin"}
lab = [names[x] for x in pr.test] + ["pooled"]
est = list(pr.delta) + [po.delta]
lo, hi = list(pr.lo90) + [po.lo90], list(pr.hi90) + [po.hi90]
gt = list(pr.gtex_log_ratio) + [po.gtex_log_ratio]
dec = list(pr.decidable) + [po.decidable]
c = ax["C"]
yy = np.arange(len(lab))[::-1]
c.axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
for i in range(len(lab)):
    c.plot([lo[i], hi[i]], [yy[i]] * 2, color=C.BLUE, lw=1.1, zorder=2)
    c.scatter(est[i], yy[i], s=14, color=C.BLUE if dec[i] else "white", edgecolor=C.BLUE, lw=0.9, zorder=3)
    c.plot([gt[i]] * 2, [yy[i] - 0.3, yy[i] + 0.3], color=C.INK, lw=1.4, zorder=4)
c.set_yticks(yy, lab)
c.set_ylim(-0.6, len(lab) - 0.4)
c.tick_params(axis="y", length=0)
c.set_xlabel("log gain ratio of the pair")
c.legend([Line2D([], [], marker="o", color=C.BLUE, lw=1.1, ms=3), Line2D([], [], marker="o", mfc="white", mec=C.BLUE, ls="", ms=3), Line2D([], [], color=C.INK, lw=1.4)],
         ["living, 90 %", "not decidable", "GTEx"], loc="lower left", frameon=False, bbox_to_anchor=(0.0, 1.0), ncol=2, handlelength=1.3, handletextpad=0.2, borderpad=0.1,
         columnspacing=0.8, labelspacing=0.2)
print("C: living delta", np.round(est, 3), "GTEx", np.round(gt, 3))

# D, E  cross-species gain ranks ------------------------------------------------------------------------------------------------
g = pd.read_csv(E / "A383_species_organisation/output/gains_a384.csv")
g["system"] = [baboon_system(b) for b in g.baboon]


def pair_panel(a_, x, y, xl, yl):
    d = g.dropna(subset=[x, y])
    a_.scatter(d[x], d[y], s=14, c=[SYS[s] for s in d.system], linewidths=0.4, edgecolors="white", zorder=3)
    m, b0 = np.polyfit(d[x], d[y], 1)
    xs = np.array([d[x].min(), d[x].max()])
    a_.plot(xs, m * xs + b0, color=C.GREY, lw=0.8, zorder=1)
    a_.set_xlabel(xl)
    a_.set_ylabel(yl)
    return len(d), spearmanr(d[x], d[y]).statistic


nb, rb = pair_panel(ax["D"], "log_gain_baboon", "log_gain_sheep", "baboon gain [log]", "sheep gain [log]")
nh, rh = pair_panel(ax["E"], "log_gain_human", "log_gain_baboon", "human gain [log]", "baboon gain [log]")
ax["D"].legend([Line2D([], [], marker="o", ls="", color=c_, ms=3) for k_, c_ in SYS.items() if k_ != "brain, eye"], [k_ for k_ in SYS if k_ != "brain, eye"],
               loc="lower right", frameon=False, handletextpad=0.1, labelspacing=0.25, borderaxespad=0.1, fontsize=pf.small())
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
labs = ["human, baboon", "human, sheep", "baboon, sheep", "mean of pairs"]
pf.null_strip(ax["F"], labs, obs_p, {"matched": null_p}, colors=[C.BLUE] * 4)
ax["F"].axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
ax["F"].set_xlabel("organ gain rank agreement [Spearman]")
null_legend(ax["F"])
tt = pd.read_csv(E / "A383_species_organisation/output/tests_a384.csv", index_col=0).value
print("F: observed", np.round(obs_p, 3), "stored T", round(float(tt["T"]), 3), "sets", len(null_p[3]), "q95 of T", round(float(np.nanquantile(null_p[3], .95)), 3), "stored", round(float(tt["matched_T_q95"]), 3))

# G  class gains ---------------------------------------------------------------------------------------------------------------------
cg = pd.read_csv(E / "A350_class_gain_core/output/compare.csv").set_index("family")
order = ["fibroblast_stromal", "mural", "parenchyma", "epithelial", "myeloid"]
nice = {"fibroblast_stromal": "fibroblast", "mural": "mural", "parenchyma": "parenchyma", "epithelial": "epithelium", "myeloid": "myeloid"}
colr = {"fibroblast_stromal": C.BROWN, "mural": C.BROWN, "parenchyma": C.PURPLE, "epithelial": C.GREEN, "myeloid": C.ORANGE}
gax = ax["G"]
gax.axvline(0, color=C.GREY, lw=0.5, ls="--", zorder=0)
for k, f in enumerate(order):
    y = len(order) - 1 - k
    r = cg.loc[f]
    for off, suf, filled in ((0.16, "14", True), (-0.16, "core", False)):
        est_, se_ = r[f"pooled_{suf}"], r[f"se_pooled_{suf}"]
        gax.plot([est_ - 1.645 * se_, est_ + 1.645 * se_], [y + off] * 2, color=colr[f], lw=1.0, zorder=2)
        gax.scatter(est_, y + off, s=13, color=colr[f] if filled else "white", edgecolor=colr[f], lw=0.9, zorder=3)
gax.set_yticks(range(len(order)), [nice[f] for f in order][::-1])
gax.set_ylim(-0.6, len(order) - 0.4)
gax.tick_params(axis="y", length=0)
gax.set_xlabel("class gain over endothelium [log]")
gax.legend([Line2D([], [], marker="o", color=C.INK, ls="", ms=3), Line2D([], [], marker="o", mfc="white", mec=C.INK, ls="", ms=3)], ["14 genes", "core loop"],
           loc="lower left", frameon=False, bbox_to_anchor=(0.0, 1.0), ncol=2, handletextpad=0.2, borderpad=0.1, columnspacing=0.8)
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
h.set_yticks([1, 0], ["stromal-\nvascular", "lymphocyte"])
h.set_ylim(-0.6, 1.6)
h.set_xlim(-1.0, 1.0)
h.tick_params(axis="y", length=0)
h.set_xlabel("phase change per SD of score [h]")
print("H: pooled phase", tests.pooled_phase_change_h.round(3).to_dict(), "tissues", ct.groupby("score").size().to_dict())

# I  power --------------------------------------------------------------------------------------------------------------------------------------------
pw = pd.read_csv(E / "celltype_organ_atlas/output/a443_summary.csv")
pw = pw[pw.kind == "phase"]
ia = ax["I"]
orgs = ["lung", "heart", "liver", "kidney", "colon"]
for o_ in orgs:
    d = pw[pw.set == o_].sort_values("abs_target")
    ia.plot(d.abs_target, 100 * d.detected, color=C.LIGHT, lw=0.8, zorder=1)
    ia.annotate(o_, (d.abs_target.iloc[-1], 100 * d.detected.iloc[-1]), xytext=(3, 0), textcoords="offset points", fontsize=pf.small(), color=C.INK, va="center")
d = pw[pw.set == "all"].sort_values("abs_target")
ia.plot(d.abs_target, 100 * d.detected, color=C.BLUE, lw=1.6, marker="o", ms=3, zorder=3)
ia.set_xticks([1, 2, 3])
ia.set_xlim(0.8, 3.9)
ia.annotate("all types", (2, 33.3), xytext=(-4, 7), textcoords="offset points", ha="right", fontsize=pf.small(), color=C.BLUE)
ia.set_xlabel("spiked-in shift of a cell type [h]")
ia.set_ylabel("detected [% of types]")
print("I: all", (100 * d.detected).round(1).tolist())

# J  scale confounds ----------------------------------------------------------------------------------------------------------------------------------
sc = pd.read_csv(E / "A375_scale_confounds/output/tests.csv")
var = ["batch", "centre", "markers", "genome_pcs", "all"]
nm = {"batch": "batch", "centre": "centre", "markers": "composition\nmarkers", "genome_pcs": "genome PCs", "all": "all removed"}
j = ax["J"]
j.axvline(1, color=C.GREY, lw=0.5, ls="--", zorder=0)
for k, v in enumerate(var):
    y = len(var) - 1 - k
    for off, gs, filled in ((0.15, "14 genes", True), (-0.15, "core", False)):
        r = sc[(sc.gene_set == gs) & (sc.variant == v)].iloc[0]
        j.scatter(r.ratio_to_none, y + off, s=14, color=C.BLUE if filled else "white", edgecolor=C.BLUE, lw=0.9, zorder=3)
j.set_yticks(range(len(var)), [nm[v] for v in var][::-1])
j.set_ylim(-0.6, len(var) - 0.4)
j.set_xlim(0.7, 1.02)
j.tick_params(axis="y", length=0)
j.set_xlabel("shared-volume leverage kept [fraction]")
j.legend([Line2D([], [], marker="o", color=C.BLUE, ls="", ms=3), Line2D([], [], marker="o", mfc="white", mec=C.BLUE, ls="", ms=3)], ["14 genes", "core loop"],
         loc="lower left", frameon=False, bbox_to_anchor=(0.0, 1.0), ncol=2, handletextpad=0.2, borderpad=0.1, columnspacing=0.8)
print("J: kept (all removed)", sc[sc.variant == "all"][["gene_set", "ratio_to_none"]].round(3).to_dict("records"))

# K  living women ---------------------------------------------------------------------------------------------------------------------------------------------
t66 = pd.read_csv(E / "A366_muther_timing/output/tests.csv").iloc[0]
t68 = pd.read_csv(E / "A368_muther_radial/output/tests.csv").iloc[0]
c66, c68 = pd.read_csv(E / "A366_muther_timing/output/companions.csv"), pd.read_csv(E / "A368_muther_radial/output/companions.csv")
rows_k = ["volume", "radial"]
nul = {"matched": [c66[c66.kind == "matched"].corrected.to_numpy(), c68[c68.kind == "matched"].Q.to_numpy()],
       "responsive": [c66[c66.kind == "responsive"].corrected.to_numpy(), c68[c68.kind == "responsive"].Q.to_numpy()]}
null_legend(ax["K"], extra=[(Line2D([], [], color=C.INK, lw=1.2, ls=":"), "timing alone")])
pf.null_strip(ax["K"], rows_k, [t66.corrected_leverage, t68.Q], nul, colors=[C.BLUE] * 2)
for k, thr in enumerate((t66.threshold, t68.threshold)):
    ax["K"].plot([thr] * 2, [1 - k - 0.35, 1 - k + 0.35], color=C.INK, lw=1.2, ls=":", zorder=6)
ax["K"].set_xlabel("shared-volume statistic")
print("K: leverage", round(t66.corrected_leverage, 3), "threshold", round(t66.threshold, 3), "| Q", round(t68.Q, 3), round(t68.threshold, 3))

fig = W.finalize()
C.save(fig, "figS2")
