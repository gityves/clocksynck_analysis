"""Figure S7. Cancer cells, details. Every panel draws an already scored output table (no new statistic). Public data only.
Sources relative to paper/exploratory.
 a  coherence C of the 14 clock genes between patients, cancer cells and fibroblasts per cancer, with the matched-gene 95th percentile
    of the cancer cells (A447; A441). A401_cancer_timekeeping/output/a447/score/matrix.csv.
 b  coupling of the purified cancer cells per cancer: purified estimate with 90 % interval (A423) and the compass reading's upper
    half-sample bound (A478 E3, A509); colour = registered class (A513); dashed line = detached threshold 0.30.
    A513_cancer_classes/output/classes.csv. Classes are the registered A513 readings; unresolved and not-beyond-gene-sets are open.
 c  robustness of the coherence deficit: cancer-cell C as stratified, after ambient RNA, after the host state is partialled out, and on
    the core loop, over the matched 95th percentile of the same readout (A441); fibroblast reference. A441 score/tests.csv, resid/tests.csv.
 d  labels: coupling excess of loosely labelled over purified cancer cells (A423 H423.1) and of purified halves (H423.2, later dropped as
    clock-specific, A463c) against the matched gene sets. A423 score/h423.csv.
 e  what does not set cancer-cell clock organisation: effect over the 95th percentile of the gene sets for proliferation (A410), lineage
    retention (A411), division history (A444), hypoxia, mTORC1 and Wnt activity (A495). A410/A411/A444/A495 tests.csv. All beyond-band
    readings are < 1.
 f  bulk coherence against cancer-cell coherence across cancer types: Spearman rho with 90 % bootstrap interval, cancer cells and
    fibroblasts (A448, not beyond gene sets). A428_clock_levels_stress_cn/output/a448/estimates.csv.
 g  a running clock without a patient: coherence C of 1,175 cancer lines per lineage over gene-set q95, and reference lines (A529).
    A529_cell_lines/output/score/{per_lineage,reference}.csv. Descriptive (power rule not met).
 h  the lines' state lies mostly along one axis (post hoc, A529): ratio of the second to the first principal axis against 200 matched and
    200 responsive gene sets. A529 posthoc_shape/{plane,companions}.csv.
 i  pre-mRNA runs ahead of mRNA: lead [h] with 95 % interval in the lines, in skin (control) and in fibroblast lines, over the lead of
    200 expression-matched gene sets (A532). A532_ccle_lead/output/score/{leads,companion_summary}.csv.
 j  outputs: strength with which clock-output programmes follow the cancer cells' own clock state and the patient's time (A488),
    the healthy cell of origin's outputs (A491) and the independent breast replication (A523), over the 95th percentile of companions.
    A488_cancer_outputs/output/{score,a491/score,a523/score}/tests.csv.
Not drawn: copy-number dosage (A531), principal-component follower screen (A498), mouse outputs (A496), A446 / A490 / A499 (not decided),
A522 / A525 (bulk against classes), amplitude-profile robustness (A460), E3 flips (A510). See notes/figS7.md.
Output: output/figS7.{svg,pdf,png}.
    python figS7.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
from _common import (BLUE, BROWN, CELL, DGREY, EXP, GREY, INK, LIGHT, MANIFESTATION, NULL_MATCHED, NULL_RESPONSIVE, ORANGE, PURPLE,
                     RED, csv, save)

OPEN = "white"
FIB = BROWN


def rd(p, **kw):
    return pd.read_csv(EXP / p, **kw)


def diamond(ax, x, y, color, filled=True, s=24):
    ax.scatter([x], [y], marker="D", s=s, facecolor=color if filled else OPEN, edgecolor=color, lw=0.9, zorder=5)


def hline(ax, y, lo, hi, col, lw=1.1):
    ax.plot([lo, hi], [y, y], color=col, lw=lw, solid_capstyle="round", zorder=3)


def tick(ax, x, y, col=NULL_MATCHED, h=0.32, lw=2.0):
    ax.plot([x] * 2, [y - h, y + h], color=col, lw=lw, solid_capstyle="butt", zorder=2)


def rows_axis(ax, labels, xlabel):
    n = len(labels)
    ax.set_yticks(range(n), labels[::-1])
    ax.set(ylim=(-0.7, n - 0.3), xlabel=xlabel)
    ax.tick_params(axis="y", length=0)


CLASS = {"detached": (PURPLE, True), "coupled": (DGREY, True), "unpatterned": (LIGHT, True)}
A447 = "A401_cancer_timekeeping/output/a447/score/"
NAME = {"lung_mixed": "lung, mixed"}


def order():
    m = rd(A447 + "matrix.csv").query("readout == '14' and unit == 'cancer_cells'").dropna(subset=["C"])
    return list(m.sort_values("C", ascending=False).cancer)


# ----------------------------------------------------------------------------------------------------------- a, b
def panel_a(ax, cancers):
    m = rd(A447 + "matrix.csv").query("readout == '14'")
    cc, fb = (m[m.unit == u].set_index("cancer") for u in ("cancer_cells", "fibroblast"))
    n = len(cancers)
    for i, c in enumerate(cancers):
        y = n - 1 - i
        if c in fb.index and np.isfinite(fb.loc[c, "C"]):
            ax.plot([cc.loc[c, "C"], fb.loc[c, "C"]], [y, y], color=LIGHT, lw=0.8, zorder=1)
            ax.scatter([fb.loc[c, "C"]], [y], s=14, color=FIB, zorder=3, lw=0)
        tick(ax, cc.loc[c, "matched_q95"], y)
        diamond(ax, cc.loc[c, "C"], y, PURPLE, bool(cc.loc[c, "clock_specific"]), 20)
    ax.set_yticks(range(n), [NAME.get(c, c) for c in cancers][::-1])
    ax.set(ylim=(-0.7, n - 0.3), xlim=(-0.15, 1.0), xlabel="clock-gene coherence [C]")
    ax.tick_params(axis="y", length=0)
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    return pd.DataFrame({"cancer": cancers, "C_cancer": [cc.loc[c, "C"] for c in cancers],
                         "C_fibroblast": [fb.loc[c, "C"] if c in fb.index else np.nan for c in cancers],
                         "matched_q95": [cc.loc[c, "matched_q95"] for c in cancers]})


def panel_b(ax, cancers):
    k = csv("exploratory/A513_cancer_classes/output/classes.csv").set_index("cancer")
    n = len(cancers)
    ax.axvline(0.30, color=GREY, lw=0.6, ls="--", zorder=0)
    for i, c in enumerate(cancers):
        y = n - 1 - i
        if c not in k.index:
            continue
        r = k.loc[c]
        col, filled = CLASS.get(r["class"], (GREY, False))
        if np.isfinite(r.a423_c):
            hline(ax, y + 0.12, r.a423_lo90, r.a423_hi90, col if filled else GREY, 1.0)
            ax.scatter([r.a423_c], [y + 0.12], s=14, marker="o", facecolor=col if filled else OPEN, edgecolor=col if filled else GREY, lw=0.8, zorder=4)
        if np.isfinite(r.e3_c):
            ax.plot([r.e3_hi] * 2, [y - 0.38, y - 0.02], color=INK, lw=1.0, zorder=4)
    ax.set(ylim=(-0.7, n - 0.3), xlim=(-0.03, 1.0), xlabel="coupling to the stromal host [c]", yticks=range(n), yticklabels=[NAME.get(c, c) for c in cancers][::-1])
    ax.tick_params(axis="y", length=0)
    return k.reindex(cancers)[["class", "a423_c", "a423_lo90", "a423_hi90", "e3_c", "e3_hi"]]


# ----------------------------------------------------------------------------------------------------------- c
def panel_c(ax):
    t = rd("A401_cancer_timekeeping/output/a441/score/tests.csv")
    r = rd("A401_cancer_timekeeping/output/a441/resid/tests.csv")
    g = lambda h: t[t.hypothesis == h].iloc[0]
    cc_plain = g("H441.1")
    rows = [("cancer cells, stratified", cc_plain.C, cc_plain.matched_q95, PURPLE),
            ("after ambient RNA", g("cancer_cells 14 ambient (descriptive)").C, g("cancer_cells 14 ambient (descriptive)").matched_q95, PURPLE),
            ("host state removed", r[(r.unit == "cancer_cells") & r.covariate.str.startswith("host")].iloc[0].C,
             r[(r.unit == "cancer_cells") & r.covariate.str.startswith("host")].iloc[0].matched_q95, PURPLE),
            ("core loop only", g("cancer_cells core plain (descriptive)").C, g("cancer_cells core plain (descriptive)").matched_q95, PURPLE),
            ("fibroblasts, stratified", g("H441.0").C, g("H441.0").matched_q95, FIB),
            ("host state removed", r[(r.unit == "fibroblast") & r.covariate.str.startswith("host")].iloc[0].C,
             r[(r.unit == "fibroblast") & r.covariate.str.startswith("host")].iloc[0].matched_q95, FIB)]
    for i, (lab, v, q, col) in enumerate(rows):
        y = len(rows) - 1 - i
        tick(ax, q, y)
        ax.plot([0, v], [y, y], color=col, lw=0.5, alpha=0.5)
        diamond(ax, v, y, col)
    ax.axhline(1.5, color=LIGHT, lw=0.5)
    rows_axis(ax, [r[0] for r in rows], "coherence [C]")
    ax.set_xlim(0, 0.95)
    return pd.DataFrame([dict(row=r[0], C=r[1], matched_q95=r[2]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- d
def panel_d(ax):
    h = rd(A447.replace("a447/score/", "a423/score/") + "h423.csv").query("readout == '14'").set_index("hypothesis")
    a, b = h.loc["H423.1"], h.loc["H423.2"]
    rows = [("loose minus purified labels", a.delta, a.matched_q95, a.swap_q95, BLUE),
            ("purified halves, 3 cancers", b.weighted_mean_c_high, b.matched_q95, np.nan, GREY)]
    for i, (lab, v, q, s, col) in enumerate(rows):
        y = 1 - i
        tick(ax, q, y)
        if np.isfinite(s):
            tick(ax, s, y, NULL_RESPONSIVE)
        ax.plot([0, v], [y, y], color=col, lw=0.5, alpha=0.5)
        diamond(ax, v, y, col, i == 0)
    rows_axis(ax, [r[0] for r in rows], "coupling excess")
    ax.set_xlim(0, 0.5)
    return pd.DataFrame([dict(row=r[0], value=r[1], matched_q95=r[2], swap_q95=r[3]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- e
def panel_e(ax):
    c = EXP / "A401_cancer_timekeeping/output"
    a410, a411 = (pd.read_csv(c / f"{k}/tests.csv").iloc[0] for k in ("a410", "a411"))
    a444 = pd.read_csv(c / "a444/score/tests.csv").iloc[0]
    a495 = rd("A495_cancer_clock_cues/output/score/tests.csv").set_index("cue")
    rows = [("proliferation", a410.slope, a410.matched_q95), ("lineage retention", a411.slope, a411.matched_q95),
            ("division history", a444.Delta, a444.matched_q95), ("hypoxia", a495.loc["hypoxia", "dC"], a495.loc["hypoxia", "matched_absq95"]),
            ("mTORC1", a495.loc["mtorc1", "dC"], a495.loc["mtorc1", "matched_absq95"]),
            ("Wnt", a495.loc["wnt", "dC"], a495.loc["wnt", "matched_absq95"])]
    ax.axvspan(-1, 1, color=GREY, alpha=0.12, lw=0)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, v, q) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.plot([0, v / q], [y, y], color=BLUE, lw=0.5, alpha=0.5)
        diamond(ax, v / q, y, BLUE, False)
    rows_axis(ax, [r[0] for r in rows], "effect / gene-set 95th percentile")
    ax.set_xlim(-2, 2)
    return pd.DataFrame([dict(row=r[0], estimate=r[1], q95=r[2], ratio=r[1] / r[2]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- f
def panel_f(ax):
    e = rd("A428_clock_levels_stress_cn/output/a448/estimates.csv")
    rows = [("cancer cells", e[(e.estimate == "E1") & (e.bulk == "TCGA main") & (e.single_cell == "C_cancer")].iloc[0], PURPLE),
            ("fibroblasts", e[(e.estimate == "E1") & (e.bulk == "TCGA main") & (e.single_cell == "C_fib")].iloc[0], FIB)]
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, r, col) in enumerate(rows):
        y = 1 - i
        hline(ax, y, r.lo90, r.hi90, col)
        diamond(ax, r.rho, y, col)
    rows_axis(ax, [r[0] for r in rows], "rho, bulk with single-cell coherence")
    ax.set_xlim(-0.8, 0.9)
    return pd.DataFrame([dict(row=r[0], n_types=r[1].n_types, rho=r[1].rho, lo90=r[1].lo90, hi90=r[1].hi90) for r in rows])


# ----------------------------------------------------------------------------------------------------------- g
def panel_g(ax):
    l = rd("A529_cell_lines/output/score/per_lineage.csv").sort_values("C", ascending=False)
    ref = rd("A529_cell_lines/output/score/reference.csv").set_index("unit")
    rows = [(f"{r.lineage} ({int(r.n)})", r.C, r.matched_q95, r.responsive_q95, PURPLE) for r in l.itertuples()]
    rows += [(f"{u.lower()} lines ({int(ref.loc[u, 'n'])})", ref.loc[u, "C"], ref.loc[u, "matched_q95"], ref.loc[u, "responsive_q95"],
              FIB if u == "Fibroblast" else CELL["lymphocyte"] if u == "Lymphoid" else CELL["macrophage"]) for u in ("Fibroblast", "Lymphoid", "Myeloid")]
    n = len(rows)
    for i, (lab, v, qm, qr, col) in enumerate(rows):
        y = n - 1 - i
        tick(ax, qm, y, NULL_MATCHED, 0.34)
        tick(ax, qr, y, NULL_RESPONSIVE, 0.34)
        ax.plot([0, v], [y, y], color=col, lw=0.5, alpha=0.5)
        diamond(ax, v, y, col, v > max(qm, qr), 18)
    ax.axhline(2.5, color=LIGHT, lw=0.5)
    rows_axis(ax, [r[0] for r in rows], "clock-gene coherence [C]")
    ax.set_xlim(-0.3, 0.9)
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    return pd.DataFrame([dict(row=r[0], C=r[1], matched_q95=r[2], responsive_q95=r[3]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- h
def panel_h(ax):
    p = rd("A529_cell_lines/output/posthoc_shape/plane.csv").iloc[0]
    c = rd("A529_cell_lines/output/posthoc_shape/companions.csv")
    nulls = {"matched": [c[c.kind == "matched"].ratio.to_numpy()], "responsive": [c[c.kind == "responsive"].ratio.to_numpy()]}
    pf.null_strip(ax, ["1,175 lines"], [p.ratio_l2_over_l1], nulls, colors=[PURPLE], ms=5)
    ax.set(xlabel="second over first principal axis", xlim=(0, 0.8), yticks=[])
    return pd.Series(dict(observed=p.ratio_l2_over_l1, matched_median=np.median(nulls["matched"][0]), responsive_median=np.median(nulls["responsive"][0])))


# ----------------------------------------------------------------------------------------------------------- i
def panel_i(ax):
    l = rd("A532_ccle_lead/output/score/leads.csv").set_index("unit")
    cs = rd("A532_ccle_lead/output/score/companion_summary.csv").set_index(["unit", "kind"])
    rows = [("cancer lines", "ccle_pooled", PURPLE), ("fibroblast lines", "fibroblast", FIB), ("skin, timed", "gtex_skin", GREY)]
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    out = []
    for i, (lab, u, col) in enumerate(rows):
        y = len(rows) - 1 - i
        r = l.loc[u]
        if (u, "matched") in cs.index:
            q = cs.loc[(u, "matched")]
            ax.plot([q.delta_q05, q.delta_q95], [y, y], color=NULL_MATCHED, lw=5, solid_capstyle="butt", alpha=0.7, zorder=1)
        hline(ax, y, r.split_lo, r.split_hi, col)
        diamond(ax, r.split_delta, y, col)
        out.append(dict(row=lab, lead_h=r.split_delta, lo=r.split_lo, hi=r.split_hi))
    rows_axis(ax, [r[0] for r in rows], "pre-mRNA lead over mRNA [h]")
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------------------------------------- j
def panel_j(ax):
    a488 = rd("A488_cancer_outputs/output/score/tests.csv").set_index("unit")
    a491 = rd("A488_cancer_outputs/output/a491/score/tests.csv").query("programme == 'healthy' and scope == 'gated'").iloc[0]
    a523 = rd("A488_cancer_outputs/output/a523/score/tests.csv").set_index("unit")
    rows = [("cancer cells: own clock", a488.loc["cancer", "own_abs"], a488.loc["cancer", "own_comp_q95"], PURPLE),
            ("cancer cells: patient's time", a488.loc["cancer", "host_abs"], a488.loc["cancer", "host_comp_q95"], PURPLE),
            ("fibroblasts: own clock", a488.loc["fibroblast", "own_abs"], a488.loc["fibroblast", "own_comp_q95"], FIB),
            ("fibroblasts: patient's time", a488.loc["fibroblast", "host_abs"], a488.loc["fibroblast", "host_comp_q95"], FIB),
            ("cell of origin: own clock", a491.own_given_host, a491.own_given_host_comp_q95, PURPLE),
            ("breast replication: own clock", a523.loc["cancer", "own_abs"], a523.loc["cancer", "own_comp_q95"], PURPLE)]
    for i, (lab, v, q, col) in enumerate(rows):
        y = len(rows) - 1 - i
        tick(ax, q, y, NULL_RESPONSIVE)
        ax.plot([0, v], [y, y], color=col, lw=0.5, alpha=0.5)
        diamond(ax, v, y, col, v > q)
    ax.axhline(3.5, color=LIGHT, lw=0.5)
    ax.axhline(1.5, color=LIGHT, lw=0.5)
    rows_axis(ax, [r[0] for r in rows], "programmes following the state [strength]")
    ax.set_xlim(0, 0.5)
    return pd.DataFrame([dict(row=r[0], value=r[1], companion_q95=r[2]) for r in rows])


def main():
    pf.use_style("journal")
    lay = pf.Layout("abc;def;ghi;gjj", width=pf.DOUBLE_COLUMN, row_heights=[46, 30, 36, 50], align=None)
    ax = lay.axes
    cancers = order()
    out = {"a": panel_a(ax["a"], cancers), "b": panel_b(ax["b"], cancers), "c": panel_c(ax["c"]), "d": panel_d(ax["d"]),
           "e": panel_e(ax["e"]), "f": panel_f(ax["f"]), "g": panel_g(ax["g"]), "h": panel_h(ax["h"]), "i": panel_i(ax["i"]),
           "j": panel_j(ax["j"])}
    h = [Line2D([], [], ls="", marker="D", ms=4, color=PURPLE, label="cancer cells, beyond gene sets"),
         Line2D([], [], ls="", marker="D", ms=4, mfc=OPEN, mec=PURPLE, label="not beyond gene sets"),
         Line2D([], [], ls="", marker="o", ms=3.5, color=FIB, label="fibroblasts"),
         Line2D([], [], color=NULL_MATCHED, lw=2.2, label="matched genes, 95th pct"),
         Line2D([], [], color=NULL_RESPONSIVE, lw=2.2, label="responsive genes, companions or swap null, 95th pct"),
         Line2D([], [], ls="", marker="o", ms=3.5, color=PURPLE, label="B: detached"),
         Line2D([], [], ls="", marker="o", ms=3.5, color=DGREY, label="B: coupled"),
         Line2D([], [], ls="", marker="o", ms=3.5, color=LIGHT, label="B: unpatterned"),
         Line2D([], [], ls="", marker="o", ms=3.5, mfc=OPEN, mec=GREY, label="B: unresolved, not read"),
         Line2D([], [], color=INK, lw=1.0, label="B: compass upper bound"),
         Line2D([], [], color=GREY, lw=0.6, ls="--", label="B: detached threshold 0.30"),
         Line2D([], [], ls="", marker="D", ms=4, color=CELL["lymphocyte"], label="G: lymphoid lines"),
         Line2D([], [], ls="", marker="D", ms=4, mfc=OPEN, mec=CELL["macrophage"], label="G: myeloid lines"),
         Line2D([], [], color=GREY, lw=5, alpha=0.2, label="E: inside gene-set 95th pct; I: 5th-95th pct of matched genes")]
    lay.shared_legend("gjj", h, [x.get_label() for x in h], side="bottom", ncol=3, fontsize=5.5)
    fig = lay.finalize(labels={k: k.upper() for k in "abcdefghij"})
    pd.set_option("display.width", 200)
    for k, v in out.items():
        print(k)
        print(v.round(3).to_string())
    save(fig, "figS7")


if __name__ == "__main__":
    main()
