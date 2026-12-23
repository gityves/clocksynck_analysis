"""Figure S6. Tumour bulk and stroma, details. Every panel draws an already scored output table (no new statistic).

All data are public (TCGA, single-cell atlases); per-cancer values only. Sources relative to paper/exploratory.
 a  pairing of tumour and own normal tissue per cancer over gene sets: registered value, PER-free value, permutation null mean,
    expression-matched median and stress-responsive median-to-95th percentile (A138 H138.4, A285, A320); the four cancers added
    blind (A401) as open diamonds. A138_cancer_estimability/output/{score/per_unit,responsive/per_cancer}.csv,
    A401_cancer_timekeeping/output/score/per_cancer.csv. Registered (blind additions: registered, descriptive).
 b  heterogeneity of the pairing excess over matched genes across cancers, random-effects pooled with prediction interval (A427 P1).
    A427_cancer_meta/output/forest_long.csv.
 c  core loop alone: pairing on the 14 clock genes and on the core loop (without PER1, PER2, NR1D1) against the matched 95th
    percentile of the same readout: the core loop sits at the line (A336; not decided: precision or the removed genes).
    A336_two_readouts/output/part1/a138.csv, A138 score/tests.csv.
 d  purity: pairing in low minus high purity tumours per cancer, pooled difference with null 95th percentile and minimum detectable
    effect (A138 H138.8). A138_cancer_estimability/output/h138_8/{per_cancer,tests}.csv.
 f  clock-gene deficits (PER1, PER3, RORA) unadjusted, after stress and copy number (A428), after purity and sampling time (A430), with
    the 5th percentile of the matched sets. A428_clock_levels_stress_cn/output/{tests,a430/tests}.csv.
 h  glucocorticoid responsiveness does not set coupling: slope of coupling on relative glucocorticoid score and on relative NR3C1 in
    tumour cancer cells and in GTEx, with the smallest slope the design could detect (A436, powered). A436_gc_synchronisation/output.
 g  louder stroma, colder tumours: per-cancer slope of phase-free stromal loudness on the immune-hot score after the lung de-duplication
    (A403, A426, A427 P5; A512 rerun, descriptive after the registered FAIL). A512_dedup_audit/output/{p5_per_cancer,p5_per_readout}.csv.
 e  clock readouts do not predict outcome: pooled hazard ratio per SD of off-plane coupling over 9 cancers with its prediction
    interval (A427 descriptive). A427_cancer_meta/output/descriptive_prognosis.csv.

Not drawn: immune compartments (A227, A271, A404), composition-rhythm bound (A402b, A402c), CoFE re-read (A265, A267), disruption
scores (A207), stromal fraction (A440 part A), PER1 against adjacent epithelium (A431, A432): see notes/figS6.md.
Output: output/figS6.{svg,pdf,png}.
    python figS6.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
from _common import (BLUE, EXP, GREY, INK, LIGHT, NULL_MATCHED, NULL_RESPONSIVE, ORANGE, PURPLE, RED, BROWN, csv, save)

OPEN = "white"


def rd(p, **kw):
    return pd.read_csv(EXP / p, **kw)


def diamond(ax, x, y, color, filled=True, s=24):
    ax.scatter([x], [y], marker="D", s=s, facecolor=color if filled else OPEN, edgecolor=color, lw=0.9, zorder=5)


def hline(ax, y, lo, hi, col, lw=1.1):
    ax.plot([lo, hi], [y, y], color=col, lw=lw, solid_capstyle="round", zorder=3)


# ----------------------------------------------------------------------------------------------------------- a
def panel_a(ax):
    per = rd("A138_cancer_estimability/output/responsive/per_cancer.csv")
    pu = rd("A138_cancer_estimability/output/score/per_unit.csv").query("hypothesis == 'H138.4'").set_index("unit")
    add = rd("A401_cancer_timekeeping/output/score/per_cancer.csv").drop_duplicates("cancer").set_index("cancer")
    per = per.sort_values("registered", ascending=False).reset_index(drop=True)
    extra = [(c, add.loc[c, "bulk_pairing"]) for c in ("ESCA", "LUSC", "STAD", "HNSC")]
    extra = sorted(extra, key=lambda t: -t[1])
    n = len(per) + len(extra)
    ys = {}
    for i, r in per.iterrows():
        y = n - 1 - i
        ys[r.cancer] = y
        ax.plot([r.responsive_median, r.responsive_q95], [y, y], color=NULL_RESPONSIVE, lw=3.2, alpha=0.55, solid_capstyle="butt", zorder=1)
        ax.plot([r.matched14_median] * 2, [y - 0.3, y + 0.3], color=NULL_MATCHED, lw=2.0, solid_capstyle="butt", zorder=2)
        ax.plot([pu.loc[r.cancer, "null_mean"]] * 2, [y - 0.3, y + 0.3], color=INK, lw=0.8, zorder=2)
        ax.scatter([r.per_free], [y], s=7, facecolor=OPEN, edgecolor=BLUE, lw=0.7, zorder=4)
        diamond(ax, r.registered, y, BLUE)
    for j, (c, v) in enumerate(extra):
        y = n - 1 - len(per) - j
        ys[c] = y
        diamond(ax, v, y, BLUE, filled=False)
    ax.axhline(len(extra) - 0.5, color=LIGHT, lw=0.5)
    labels = {y: f"{c} ({int(pu.loc[c, 'n'])})" if c in pu.index else c for c, y in ys.items()}
    ax.set_yticks(sorted(labels), [labels[y] for y in sorted(labels)])
    ax.set(xlim=(0, 0.75), ylim=(-0.7, n - 0.3), xlabel="tumour-normal pairing [|r|]")
    ax.tick_params(axis="y", length=0)
    return per[["cancer", "n_pairs", "registered", "per_free", "responsive_median", "responsive_q95", "matched14_median"]]


# ----------------------------------------------------------------------------------------------------------- b
def panel_b(ax):
    f = csv("exploratory/A427_cancer_meta/output/forest_long.csv").query("readout == 'P1_bulk_pairing'")
    c = f[f.row_type == "cancer"].sort_values("effect", ascending=False)
    p = f[f.row_type == "pooled_HKSJ"].iloc[0]
    pi = f[f.row_type == "prediction"].iloc[0]
    n = len(c)
    for i, r in enumerate(c.itertuples()):
        y = n + 1 - i
        hline(ax, y, r.lo95, r.hi95, BLUE, 0.9)
        ax.scatter([r.effect], [y], s=9, color=BLUE, zorder=4, lw=0)
    ax.plot([pi.lo95, pi.hi95], [0.6, 0.6], color=LIGHT, lw=5, solid_capstyle="butt", zorder=1)
    ax.fill([p.lo95, p.effect, p.hi95, p.effect], [0.6, 0.9, 0.6, 0.3], color=INK, zorder=4)
    ax.axvline(0, color=GREY, lw=0.5, ls="--", zorder=0)
    ax.set_yticks([n + 1 - i for i in range(n)] + [0.6], list(c.label) + ["pooled"])
    ax.set(ylim=(-0.2, n + 1.8), xlabel="pairing excess over matched genes")
    ax.tick_params(axis="y", length=0)
    return pd.concat([c, f[f.row_type != "cancer"]])[["label", "effect", "lo95", "hi95"]]


# ----------------------------------------------------------------------------------------------------------- c
def panel_c(ax):
    a = rd("A336_two_readouts/output/part1/a138.csv").set_index("id").loc["A138_H138.4"]
    t = csv("exploratory/A138_cancer_estimability/output/score/tests.csv").set_index("hypothesis").loc["H138.4"]
    q_core = float(str(a.notes).split("matched q95 ")[1].split(",")[0])
    rows = [("14 genes", a.value_14, t.companion_q95, BLUE, True), ("core loop", a.value_core, q_core, BLUE, False)]
    for i, (lab, v, q, col, filled) in enumerate(rows):
        y = 1 - i
        ax.plot([q] * 2, [y - 0.32, y + 0.32], color=NULL_MATCHED, lw=2.2, solid_capstyle="butt", zorder=2)
        ax.plot([0, v], [y, y], color=col, lw=0.5, alpha=0.5)
        diamond(ax, v, y, col, filled)
    ax.set(yticks=[1, 0], yticklabels=[r[0] for r in rows], ylim=(-0.7, 1.7), xlim=(0, 0.45), xlabel="pooled pairing [|r|]")
    ax.tick_params(axis="y", length=0)
    return pd.DataFrame([dict(readout=r[0], value=r[1], matched_q95=r[2]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- d
def panel_d(ax):
    p = rd("A138_cancer_estimability/output/h138_8/per_cancer.csv")
    p = p[p.used_in_pool].sort_values("D", ascending=False).reset_index(drop=True)
    t = rd("A138_cancer_estimability/output/h138_8/tests.csv").iloc[0]
    n = len(p)
    ax.axvspan(-t.null_q95, t.null_q95, color=GREY, alpha=0.12, lw=0)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, r in p.iterrows():
        y = n + 0.8 - i
        ax.plot([0, r.D], [y, y], color=BLUE, lw=0.5, alpha=0.5)
        ax.scatter([r.D], [y], s=9 + 0.18 * r.n_pairs, color=BLUE, zorder=4, lw=0)
    diamond(ax, t.D, 0.0, INK)
    for sgn in (-1, 1):
        ax.plot([sgn * t.mde] * 2, [-0.35, 0.35], color=NULL_RESPONSIVE, lw=1.6, zorder=2)
    ax.set_yticks([n + 0.8 - i for i in range(n)] + [0.0], list(p.cancer) + ["pooled"])
    ax.set(ylim=(-0.8, n + 1.5), xlim=(-0.25, 0.36), xlabel="pairing, low minus high purity")
    ax.tick_params(axis="y", length=0)
    return p[["cancer", "n_pairs", "D"]].assign(pooled=t.D, null_q95=t.null_q95, mde=t.mde)


# ----------------------------------------------------------------------------------------------------------- e
def panel_e(ax):
    a = rd("A428_clock_levels_stress_cn/output/tests.csv").query("hypothesis == 'H428.1'").set_index("gene")
    b = rd("A428_clock_levels_stress_cn/output/a430/tests.csv").set_index("gene")
    genes = [g for g in ("PER1", "PER3", "RORA") if g in a.index]
    rows = []
    for i, g in enumerate(genes):
        y = len(genes) - 1 - i
        ax.plot([a.loc[g, "comp_a_q05"]] * 2, [y - 0.36, y + 0.36], color=NULL_MATCHED, lw=2.2, solid_capstyle="butt", zorder=1)
        ax.scatter([a.loc[g, "delta_unadj"]], [y + 0.22], s=16, marker="o", facecolor=OPEN, edgecolor=GREY, lw=0.8, zorder=4)
        hline(ax, y, a.loc[g, "a_ci_lo"], a.loc[g, "a_ci_hi"], BLUE)
        ax.scatter([a.loc[g, "a"]], [y], s=14, color=BLUE, zorder=4, lw=0)
        row = dict(gene=g, unadjusted=a.loc[g, "delta_unadj"], stress_cn=a.loc[g, "a"], stress_cn_lo=a.loc[g, "a_ci_lo"],
                   stress_cn_hi=a.loc[g, "a_ci_hi"], gene_set_q05=a.loc[g, "comp_a_q05"])
        if g in b.index:
            hline(ax, y - 0.22, b.loc[g, "m_ci_lo"], b.loc[g, "m_ci_hi"], PURPLE)
            ax.scatter([b.loc[g, "m"]], [y - 0.22], s=14, color=PURPLE, zorder=4, lw=0)
            row |= dict(purity_sampling=b.loc[g, "m"], purity_sampling_lo=b.loc[g, "m_ci_lo"], purity_sampling_hi=b.loc[g, "m_ci_hi"])
        rows.append(row)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    ax.set(yticks=range(len(genes)), yticklabels=genes[::-1], ylim=(-0.7, len(genes) - 0.3), xlabel="tumour minus adjacent [log2]")
    ax.tick_params(axis="y", length=0)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------- f
def panel_f(ax):
    tt = rd("A436_gc_synchronisation/output/tests.csv").set_index("hypothesis")
    pw = rd("A436_gc_synchronisation/output/power.csv")
    gt = rd("A436_gc_synchronisation/output/gtex_tests.csv").set_index("hypothesis")
    rows = [("glucocorticoid score,\ntumours", tt.loc["H436.1", "slope"], tt.loc["H436.1", "null_sd"], pw.iloc[0].mde, BLUE),
            ("NR3C1, tumours", tt.loc["H436.2", "slope"], tt.loc["H436.2", "null_sd"], pw.iloc[1].mde, BLUE),
            ("glucocorticoid score,\nGTEx", gt.loc["H436.3", "slope"], gt.loc["H436.3", "null_sd"], 2.49 * gt.loc["H436.3", "null_sd"], GREY),
            ("NR3C1, GTEx", gt.loc["H436.4", "slope"], gt.loc["H436.4", "null_sd"], 2.49 * gt.loc["H436.4", "null_sd"], GREY)]
    n = len(rows)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, s, sd, mde, col) in enumerate(rows):
        y = n - 1 - i
        ax.fill_between([-mde, mde], y - 0.3, y + 0.3, color=NULL_RESPONSIVE, alpha=0.25, lw=0, zorder=1)
        hline(ax, y, s - 1.96 * sd, s + 1.96 * sd, col)
        ax.scatter([s], [y], s=14, color=col, zorder=4, lw=0)
    ax.set_yticks(range(n), [r[0] for r in rows][::-1])
    ax.set(ylim=(-0.7, n - 0.3), xlabel="slope of coupling on responsiveness")
    ax.tick_params(axis="y", length=0)
    return pd.DataFrame([dict(row=r[0].replace("\n", " "), slope=r[1], null_sd=r[2], smallest_detectable=r[3]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- g
def panel_g(ax):
    c = rd("A512_dedup_audit/output/p5_per_cancer.csv").query("in_pool and readout == 'P5_colder_louder'").sort_values("effect")
    r = rd("A512_dedup_audit/output/p5_per_readout.csv").iloc[0]
    n = len(c)
    for i, x in enumerate(c.itertuples()):
        y = n + 1 - i
        hline(ax, y, x.effect - 1.96 * x.se, x.effect + 1.96 * x.se, BROWN, 0.9)
        ax.scatter([x.effect], [y], s=9, color=BROWN, zorder=4, lw=0)
    ax.plot([r.pi_lo, r.pi_hi], [0.6, 0.6], color=LIGHT, lw=5, solid_capstyle="butt", zorder=1)
    ax.fill([r.ci_lo, r.pooled, r.ci_hi, r.pooled], [0.6, 0.9, 0.6, 0.3], color=INK, zorder=4)
    ax.axvline(0, color=GREY, lw=0.5, ls="--", zorder=0)
    ax.set_yticks([n + 1 - i for i in range(n)] + [0.6], list(c.cancer) + ["pooled"])
    ax.set(ylim=(-0.2, n + 1.8), xlabel="stromal loudness on immune-hot\n[slope, SD units]")
    ax.tick_params(axis="y", length=0)
    return c[["cancer", "n", "effect", "se"]].assign(pooled=r.pooled, p=r.p_hksj)


# ----------------------------------------------------------------------------------------------------------- h
def panel_h(ax):
    d = csv("exploratory/A427_cancer_meta/output/descriptive_prognosis.csv")
    d = d[d.readout == "survival_logHR_off_c"].iloc[0]
    ax.plot(np.exp([d.pi_lo, d.pi_hi]), [0, 0], color=LIGHT, lw=5, solid_capstyle="butt", zorder=1)
    hline(ax, 0, np.exp(d.ci_lo), np.exp(d.ci_hi), RED, 1.4)
    diamond(ax, np.exp(d.pooled_logHR), 0, RED)
    ax.axvline(1, color=GREY, lw=0.5, ls="--")
    ax.set(yticks=[0], yticklabels=["9 cancers"], ylim=(-1, 1), xlim=(0.8, 1.25), xlabel="hazard ratio per SD of coupling")
    ax.tick_params(axis="y", length=0)
    return pd.Series(dict(k=d.k, HR=np.exp(d.pooled_logHR), lo=np.exp(d.ci_lo), hi=np.exp(d.ci_hi), pi_lo=np.exp(d.pi_lo), pi_hi=np.exp(d.pi_hi), I2=d.I2)).to_frame("value")


def main():
    pf.use_style("journal")
    lay = pf.Layout("abc;ade;fgh", width=pf.DOUBLE_COLUMN, row_heights=[36, 36, 50], align=None)
    ax = lay.axes
    out = {"a": panel_a(ax["a"]), "b": panel_b(ax["b"]), "c": panel_c(ax["c"]), "d": panel_d(ax["d"]),
           "e": panel_h(ax["e"]), "f": panel_e(ax["f"]), "g": panel_g(ax["g"]), "h": panel_f(ax["h"])}
    h = [Line2D([], [], ls="", marker="D", ms=4, color=BLUE, label="clock genes, registered"),
         Line2D([], [], ls="", marker="D", ms=4, mfc=OPEN, mec=BLUE, label="added blind / core loop"),
         Line2D([], [], ls="", marker="o", ms=3, mfc=OPEN, mec=BLUE, label="A: without PER genes"),
         Line2D([], [], color=INK, lw=0.8, label="A: permutation null mean"),
         Line2D([], [], color=NULL_MATCHED, lw=2.2, label="matched genes (A: median; C, F: 95th / 5th pct)"),
         Line2D([], [], color=NULL_RESPONSIVE, lw=3, alpha=0.55, label="A: responsive genes, median to 95th pct"),
         Line2D([], [], color=NULL_RESPONSIVE, lw=1.8, label="D, H: minimum detectable effect, +/- (D: also grey band = null 95 %)"),
         Line2D([], [], ls="", marker="D", ms=4, color=INK, label="B, G: pooled, 95 % interval"),
         Line2D([], [], color=LIGHT, lw=4, label="B, G, E: 95 % prediction interval"),
         Line2D([], [], ls="", marker="o", ms=4, mfc=OPEN, mec=GREY, label="F: unadjusted (no interval)"),
         Line2D([], [], ls="", marker="o", ms=4, color=BLUE, label="F: after stress, copy number"),
         Line2D([], [], ls="", marker="o", ms=4, color=PURPLE, label="F: after purity, sampling time")]
    lay.shared_legend("fgh", h, [x.get_label() for x in h], side="bottom", ncol=3, fontsize=5.5)
    fig = lay.finalize(labels={k: k.upper() for k in "abcdefgh"})
    pd.set_option("display.width", 200)
    for k, v in out.items():
        print(k)
        print(v.round(3).to_string())
    save(fig, "figS6")


if __name__ == "__main__":
    main()
