"""Figure S6. Tumour bulk and stroma, details. Every panel draws an already scored output table (no new statistic).

All data are public (TCGA, single-cell atlases); per-cancer values only. Sources relative to paper/exploratory.
 A  tumour and normal tissue of one patient agree: pairing per cancer (clock genes diamond; light bar to the median of matched genes; dark
    tick = 95 % of stress genes; four cancers added blind below the line open). A138 H138.4, A285, A320, A401. Registered; blind additions
    registered, descriptive. A138_cancer_estimability/output/{score/per_unit,responsive/per_cancer}.csv, A401.../score/per_cancer.csv.
 B  pooled pairing, all clock genes and core genes, against 95 % of matched genes (A336 / A138). Not decided: precision or removed genes.
 C  clock readouts do not predict survival: pooled hazard ratio with prediction interval (A427, descriptive).
 D  purity: pairing in low minus high purity tumours per cancer, pooled, band = null 95 %, ticks = smallest change seen (A138 H138.8).
 E  louder stroma, colder tumours: slope of stromal volume on immune-hot score, per cancer and pooled (A403, A426, A427 P5; A512 rerun,
    descriptive after the registered FAIL).
 F  deficits of PER1, PER3, RORA in tumours after each correction (A428, A430).
 G  glucocorticoid responsiveness does not set coupling: slopes with the smallest slope the design could detect (A436, powered).
The heterogeneity of the pairing across cancers is Figure 6B.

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
VIOLET = PURPLE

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
        ax.plot([0, r.matched14_median], [y, y], color=NULL_MATCHED, lw=4.5, alpha=0.8, solid_capstyle="butt", zorder=1)
        ax.plot([r.responsive_q95] * 2, [y - 0.32, y + 0.32], color=NULL_RESPONSIVE, lw=1.8, solid_capstyle="butt", zorder=2)
        diamond(ax, r.registered, y, BLUE)
    for j, (c, v) in enumerate(extra):
        y = n - 1 - len(per) - j
        ys[c] = y
        diamond(ax, v, y, BLUE, filled=False)
    ax.axhline(len(extra) - 0.5, color=LIGHT, lw=0.5)
    labels = {y: f"{c} ({int(pu.loc[c, 'n'])})" if c in pu.index else c for c, y in ys.items()}
    ax.set_yticks(sorted(labels), [labels[y] for y in sorted(labels)])
    ax.set(xlim=(0, 0.75), ylim=(-0.7, n - 0.3), xlabel="agreement of tumour and normal tissue [|r|]")
    ax.tick_params(axis="y", length=0)
    ax.legend([Line2D([], [], marker="D", ls="", ms=4, color=BLUE), Line2D([], [], marker="D", ls="", ms=4, mfc=OPEN, mec=BLUE),
               Line2D([], [], color=NULL_MATCHED, lw=4.5, solid_capstyle="butt"), Line2D([], [], color=NULL_RESPONSIVE, ls="", marker="|", ms=7, mew=1.8)],
              ["clock genes", "added blind", "matched genes (median)", "stress genes (95 %)"], frameon=False, loc="lower right",
              fontsize=pf.small(), handletextpad=0.5, handlelength=1.4, labelspacing=0.3, bbox_to_anchor=(1.0, 0.0))
    return per[["cancer", "n_pairs", "registered", "per_free", "responsive_median", "responsive_q95", "matched14_median"]]


# ----------------------------------------------------------------------------------------------------------- b
# ----------------------------------------------------------------------------------------------------------- c
def panel_b(ax):
    a = rd("A336_two_readouts/output/part1/a138.csv").set_index("id").loc["A138_H138.4"]
    t = csv("exploratory/A138_cancer_estimability/output/score/tests.csv").set_index("hypothesis").loc["H138.4"]
    q_core = float(str(a.notes).split("matched q95 ")[1].split(",")[0])
    rows = [("all clock genes", a.value_14, t.companion_q95, BLUE, True), ("core genes", a.value_core, q_core, BLUE, False)]
    for i, (lab, v, q, col, filled) in enumerate(rows):
        y = 1 - i
        ax.plot([0, q], [y, y], color=NULL_MATCHED, lw=5, alpha=0.8, solid_capstyle="butt", zorder=1)
        ax.plot([0, v], [y, y], color=col, lw=0.5, alpha=0.5)
        ax.scatter([v], [y], marker="o" if filled else "s", s=30 if filled else 22, facecolor=col if filled else OPEN, edgecolor=col, lw=1.0, zorder=5)
    ax.set(yticks=[1, 0], yticklabels=[r[0] for r in rows], ylim=(-0.7, 1.7), xlim=(0, 0.45), xlabel="pooled agreement [|r|]")
    ax.tick_params(axis="y", length=0)
    return pd.DataFrame([dict(readout=r[0], value=r[1], matched_q95=r[2]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- d
def panel_c(ax):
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
    ax.set(ylim=(-0.8, n + 1.5), xlim=(-0.25, 0.36), xlabel="agreement, low minus high purity [|r|]")
    ax.tick_params(axis="y", length=0)
    return p[["cancer", "n_pairs", "D"]].assign(pooled=t.D, null_q95=t.null_q95, mde=t.mde)


# ----------------------------------------------------------------------------------------------------------- e
def panel_e(ax):
    a = rd("A428_clock_levels_stress_cn/output/tests.csv").query("hypothesis == 'H428.1'").set_index("gene")
    b = rd("A428_clock_levels_stress_cn/output/a430/tests.csv").set_index("gene")
    genes = [g for g in ("PER1", "PER3", "RORA") if g in a.index]
    f = lambda v: 2.0 ** v  # noqa: E731  (log2 tables to folds)
    rows = []
    for i, g in enumerate(genes):
        y = len(genes) - 1 - i
        ax.plot([f(a.loc[g, "comp_a_q05"]), 1], [y, y], color=NULL_MATCHED, lw=6, alpha=0.8, solid_capstyle="butt", zorder=0)
        if i == 1:
            ax.text(f(a.loc[g, "comp_a_q05"]), y + 0.24, "matched\ngenes", color=GREY, ha="left", va="bottom", fontsize=pf.small(), linespacing=0.9)
        ax.scatter([f(a.loc[g, "delta_unadj"])], [y + 0.24], s=16, marker="o", facecolor=OPEN, edgecolor=GREY, lw=0.8, zorder=4)
        hline(ax, y, f(a.loc[g, "a_ci_lo"]), f(a.loc[g, "a_ci_hi"]), BLUE)
        ax.scatter([f(a.loc[g, "a"])], [y], s=14, color=BLUE, zorder=4, lw=0)
        row = dict(gene=g, unadjusted=a.loc[g, "delta_unadj"], stress_cn=a.loc[g, "a"], stress_cn_lo=a.loc[g, "a_ci_lo"],
                   stress_cn_hi=a.loc[g, "a_ci_hi"], gene_set_q05=a.loc[g, "comp_a_q05"])
        if g in b.index:
            hline(ax, y - 0.24, f(b.loc[g, "m_ci_lo"]), f(b.loc[g, "m_ci_hi"]), PURPLE)
            ax.scatter([f(b.loc[g, "m"])], [y - 0.24], s=14, color=PURPLE, zorder=4, lw=0)
            row |= dict(purity_sampling=b.loc[g, "m"], purity_sampling_lo=b.loc[g, "m_ci_lo"], purity_sampling_hi=b.loc[g, "m_ci_hi"])
        rows.append(row)
    ax.axvline(1, color=GREY, lw=0.5, ls="--")
    ax.set(xscale="log", xticks=[0.5, 0.75, 1], yticks=range(len(genes)), yticklabels=genes[::-1], ylim=(-0.7, len(genes) + 0.55),
           xlabel="tumour over adjacent tissue [fold]")
    ax.set_xticklabels(["0.5", "0.75", "1"]); ax.minorticks_off()
    ax.tick_params(axis="y", length=0)
    ax.legend([Line2D([], [], ls="", marker="o", ms=3.5, mfc=OPEN, mec=GREY), Line2D([], [], ls="", marker="o", ms=3.5, color=BLUE),
               Line2D([], [], ls="", marker="o", ms=3.5, color=PURPLE)], ["none", "stress, copy number", "purity, timing"], title="corrected for",
              frameon=False, loc="upper left", fontsize=pf.small(), title_fontsize=pf.small(), handletextpad=0.1, labelspacing=0.2,
              bbox_to_anchor=(0.0, 1.0))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------- f
def panel_f(ax):
    tt = rd("A436_gc_synchronisation/output/tests.csv").set_index("hypothesis")
    pw = rd("A436_gc_synchronisation/output/power.csv")
    gt = rd("A436_gc_synchronisation/output/gtex_tests.csv").set_index("hypothesis")
    rows = [("cortisol score,\ntumours", tt.loc["H436.1", "slope"], tt.loc["H436.1", "null_sd"], pw.iloc[0].mde, BLUE),
            ("cortisol receptor,\ntumours", tt.loc["H436.2", "slope"], tt.loc["H436.2", "null_sd"], pw.iloc[1].mde, BLUE),
            ("cortisol score,\nhealthy organs", gt.loc["H436.3", "slope"], gt.loc["H436.3", "null_sd"], 2.49 * gt.loc["H436.3", "null_sd"], GREY),
            ("cortisol receptor,\nhealthy organs", gt.loc["H436.4", "slope"], gt.loc["H436.4", "null_sd"], 2.49 * gt.loc["H436.4", "null_sd"], GREY)]
    n = len(rows)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, s, sd, mde, col) in enumerate(rows):
        y = n - 1 - i
        ax.fill_between([-mde, mde], y - 0.3, y + 0.3, color=NULL_RESPONSIVE, alpha=0.25, lw=0, zorder=1)
        hline(ax, y, s - 1.96 * sd, s + 1.96 * sd, col)
        ax.scatter([s], [y], s=14, color=col, zorder=4, lw=0)
    ax.set_yticks(range(n), [r[0] for r in rows][::-1])
    ax.set(ylim=(-0.7, n - 0.3), xlabel="slope of coupling on cortisol responsiveness")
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
    ax.set(ylim=(-0.2, n + 1.8), xlabel="stromal volume on immune-hot score\n[slope, SD units]")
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
    ax.set(yticks=[0], yticklabels=["nine cancers"], ylim=(-1, 1), xlim=(0.8, 1.25), xlabel="hazard ratio per SD of coupling")
    ax.tick_params(axis="y", length=0)
    return pd.Series(dict(k=d.k, HR=np.exp(d.pooled_logHR), lo=np.exp(d.ci_lo), hi=np.exp(d.ci_hi), pi_lo=np.exp(d.pi_lo), pi_hi=np.exp(d.pi_hi), I2=d.I2)).to_frame("value")


def main():
    pf.use_style("journal")
    lay = pf.Layout("aabbcc;aadddd;eeffgg", width=pf.DOUBLE_COLUMN, row_heights=[26, 50, 52], align=None)
    ax = lay.axes
    out = {"a": panel_a(ax["a"]), "b": panel_b(ax["b"]), "c": panel_h(ax["c"]), "d": panel_c(ax["d"]),
           "e": panel_g(ax["e"]), "f": panel_e(ax["f"]), "g": panel_f(ax["g"])}
    fig = lay.finalize(labels={"a": "A", "b": "B", "c": "C", "d": "D", "e": "E", "f": "F", "g": "G"})
    pd.set_option("display.width", 200)
    for k, v in out.items():
        print(k)
        print(v.round(3).to_string())
    save(fig, "figS6")


if __name__ == "__main__":
    main()
