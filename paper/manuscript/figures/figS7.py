"""Figure S7. Cancer cells, in detail. Second drawing (2026-12-23): fewer words, one message per panel; every panel draws an
already scored output table (no new statistic), public data only. Sources relative to paper/exploratory. Diamond = observed
value, filled when beyond both gene-set families; light bar = 95 % of gene sets (the higher of the matched and stress families;
only the 95 % value is stored); cancer cells purple, fibroblasts brown.
 A  clock pattern C per cancer, cancer cells and fibroblasts of the same tumours (A447; A441):
    A401_cancer_timekeeping/output/a447/score/matrix.csv.
 B  coupling of the cancer cells to the patient's time with its interval, colour = registered class, the numbers of Figure 7A and C (A513
    classes.csv, compass runs). The purified estimate of A423 and the half-sample bound (A478 E3) are in the caption.
 C  the pattern after each correction (ambient RNA, patient's time, core genes): A441 score/tests.csv, resid/tests.csv.
 D  cell lines per lineage and reference lines (A529 per_lineage.csv, reference.csv). Descriptive (power rule not met).
 E  what does not set the pattern: effect over the 95 % range of gene sets for proliferation (A410), lineage retention
    (A411), division history (A444), hypoxia, mTORC1 and Wnt (A495). All inside the band.
 F  bulk against single-cell pattern across cancers: Spearman rho, 90 % bootstrap interval (A448, not beyond gene sets).
 G  the lines' states lie mostly along one axis (post hoc, A529 posthoc_shape): second over first principal axis against
    200 matched and 200 stress gene sets.
 H  pre-mRNA lead over mRNA [h], 95 % interval, over the 5th to 95th percentile of matched genes (A532).
 I  clock outputs follow the cancer cells' own clock state and the patient's time (A488), the cell of origin (A491) and the
    independent breast replication (A523), over the 95 % value of companions.
Dropped from the first drawing: old d (loosely labelled against purified cells, and purified halves dropped as clock-specific in
A463c) goes to the caption. Not drawn: A531, A498, A496, A446 / A490 / A499, A522 / A525, A460, A510. See notes/figS7.md.
Output: output/figS7.{svg,pdf,png}.
    python figS7.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
from _common import (BLUE, BROWN, CELL, DGREY, EXP, GREY, INK, LIGHT, NULL_MATCHED, PURPLE, csv, save)

OPEN = "white"
FIB = BROWN
GREY_CLASS = "#9a9a9a"
# registered classes, colours as in Figure 7C: follow the patient blue, do not follow purple, undecided open purple, pattern not shown grey
CLASS = {"coupled": (BLUE, True), "detached": (PURPLE, True), "unresolved": (PURPLE, False), "unpatterned": (GREY_CLASS, True),
         "not beyond gene sets": (GREY_CLASS, True)}
A447 = "A401_cancer_timekeeping/output/a447/score/"
NAME = {"lung_mixed": "lung, mixed"}
LINEAGE = {"CNS/Brain": "Brain", "Head and Neck": "Head and neck", "Ovary/Fallopian Tube": "Ovary", "Bowel": "Bowel",
           "Esophagus/Stomach": "Oesophagus, stomach", "Bladder/Urinary Tract": "Bladder", "Peripheral Nervous System": "Peripheral nerve",
           "Biliary Tract": "Bile duct", "Soft Tissue": "Soft tissue", "Pleura": "Pleura"}
SYM = 5.8  # pf.small() once the style is set


def rd(p, **kw):
    return pd.read_csv(EXP / p, **kw)


def diamond(ax, x, y, color, filled=True, s=22):
    ax.scatter([x], [y], marker="D", s=s, facecolor=color if filled else OPEN, edgecolor=color, lw=0.9, zorder=5)


def bar95(ax, y, q, h=0.22):
    ax.barh(y, q, height=2 * h, color=LIGHT, alpha=0.55, lw=0, zorder=1)


def hline(ax, y, lo, hi, col, lw=1.1):
    ax.plot([lo, hi], [y, y], color=col, lw=lw, solid_capstyle="round", zorder=3)


def rows_axis(ax, ys, labels, xlabel, xlim=None, zero=True):
    ax.set_yticks(ys, labels)
    ax.set_ylim(min(ys) - 0.7, max(ys) + 0.7)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    if xlim:
        ax.set_xlim(*xlim)
    if zero:
        ax.axvline(0, color=GREY, lw=0.4, zorder=0)


def order():
    m = rd(A447 + "matrix.csv").query("readout == '14' and unit == 'cancer_cells'").dropna(subset=["C"])
    return list(m.sort_values("C", ascending=False).cancer)


# ----------------------------------------------------------------------------------------------------------- A, B
def panel_a(ax, cancers):
    m = rd(A447 + "matrix.csv").query("readout == '14'")
    cc, fb = (m[m.unit == u].set_index("cancer") for u in ("cancer_cells", "fibroblast"))
    n = len(cancers)
    for i, c in enumerate(cancers):
        y = n - 1 - i
        bar95(ax, y, cc.loc[c, "matched_q95"], 0.3)
        if c in fb.index and np.isfinite(fb.loc[c, "C"]):
            ax.plot([cc.loc[c, "C"], fb.loc[c, "C"]], [y, y], color=GREY, lw=0.7, zorder=2)
            ax.scatter([fb.loc[c, "C"]], [y], s=14, color=FIB, zorder=4, lw=0)
        diamond(ax, cc.loc[c, "C"], y, PURPLE, bool(cc.loc[c, "clock_specific"]), 20)
    rows_axis(ax, list(range(n)), [NAME.get(c, c) for c in cancers][::-1], "clock pattern [C]", (-0.15, 1.0))
    return pd.DataFrame({"cancer": cancers, "C_cancer": [cc.loc[c, "C"] for c in cancers],
                         "C_fibroblast": [fb.loc[c, "C"] if c in fb.index else np.nan for c in cancers],
                         "matched_q95": [cc.loc[c, "matched_q95"] for c in cancers]})


def panel_b(ax, cancers):
    k = csv("exploratory/A513_cancer_classes/output/classes.csv").set_index("cancer")
    n = len(cancers)
    for i, c in enumerate(cancers):
        y = n - 1 - i
        if c not in k.index or not np.isfinite(k.loc[c, "coupling"]) or k.loc[c, "class"] == "not readable":
            ax.text(0.01, y, "not readable", fontsize=SYM, color=GREY, va="center")
            continue
        r = k.loc[c]
        col, filled = CLASS.get(r["class"], (GREY_CLASS, False))
        hline(ax, y, r.coupling_lo, r.coupling_hi, col, 1.1)
        ax.scatter([r.coupling], [y], s=18, marker="o", facecolor=col if filled else OPEN, edgecolor=col, lw=0.9, zorder=4)
    rows_axis(ax, list(range(n)), [NAME.get(c, c) for c in cancers][::-1], "coupling to the patient's time", (-0.03, 1.0), zero=False)
    ax.axvline(0.30, color=GREY, lw=0.6, ls="--", zorder=0)
    return k.reindex(cancers)[["class", "coupling", "coupling_lo", "coupling_hi", "a423_c", "e3_hi"]]


# ----------------------------------------------------------------------------------------------------------- C
def panel_c(ax):
    t = rd("A401_cancer_timekeeping/output/a441/score/tests.csv")
    r = rd("A401_cancer_timekeeping/output/a441/resid/tests.csv")
    g = lambda h: t[t.hypothesis == h].iloc[0]
    host = lambda u: r[(r.unit == u) & r.covariate.str.startswith("host")].iloc[0]
    amb, core = g("cancer_cells 14 ambient (descriptive)"), g("cancer_cells core plain (descriptive)")
    rows = [("no correction", g("H441.1"), PURPLE), ("ambient RNA removed", amb, PURPLE), ("patient's time removed", host("cancer_cells"), PURPLE),
            ("core genes only", core, PURPLE), ("no correction", g("H441.0"), FIB), ("patient's time removed", host("fibroblast"), FIB)]
    ys = [8, 7, 6, 5, 3, 2]
    for y, (lab, x, col) in zip(ys, rows):
        bar95(ax, y, x.matched_q95)
        diamond(ax, x.C, y, col, True)
    ax.text(0.94, 9, "cancer cells", color=PURPLE, ha="right", va="center", fontsize=SYM)
    ax.text(0.94, 4, "fibroblasts", color=FIB, ha="right", va="center", fontsize=SYM)
    rows_axis(ax, ys, [x[0] for x in rows], "clock pattern [C]", (0, 0.95))
    ax.set_ylim(1.3, 9.7)
    return pd.DataFrame([dict(row=x[0], C=x[1].C, matched_q95=x[1].matched_q95) for x in rows])


# ----------------------------------------------------------------------------------------------------------- D
def programmes(ax):
    c = EXP / "A401_cancer_timekeeping/output"
    a410, a411 = (pd.read_csv(c / f"{k}/tests.csv").iloc[0] for k in ("a410", "a411"))
    a444 = pd.read_csv(c / "a444/score/tests.csv").iloc[0]
    a495 = rd("A495_cancer_clock_cues/output/score/tests.csv").set_index("cue")
    rows = [("proliferation", a410.slope, a410.matched_q95), ("lineage identity", a411.slope, a411.matched_q95),
            ("division history", a444.Delta, a444.matched_q95), ("hypoxia", a495.loc["hypoxia", "dC"], a495.loc["hypoxia", "matched_absq95"]),
            ("mTORC1", a495.loc["mtorc1", "dC"], a495.loc["mtorc1", "matched_absq95"]),
            ("Wnt", a495.loc["wnt", "dC"], a495.loc["wnt", "matched_absq95"])]
    n = len(rows)
    ax.axvspan(-1, 1, color=GREY, alpha=0.18, lw=0, zorder=0)
    for i, (lab, v, q) in enumerate(rows):
        diamond(ax, v / q, n - 1 - i, PURPLE, False, 20)
    rows_axis(ax, list(range(n)), [r[0] for r in rows][::-1], "effect [fold of what gene sets reach]", (-2, 2))
    ax.set_xticks([-2, -1, 0, 1, 2])
    return pd.DataFrame([dict(row=r[0], estimate=r[1], q95=r[2], ratio=r[1] / r[2]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- E
def lineages(ax):
    l = rd("A529_cell_lines/output/score/per_lineage.csv").sort_values("C", ascending=False)
    ref = rd("A529_cell_lines/output/score/reference.csv").set_index("unit")
    rows = [(LINEAGE.get(r.lineage, r.lineage).lower(), r.C, max(r.matched_q95, r.responsive_q95), r.C > max(r.matched_q95, r.responsive_q95), PURPLE) for r in l.itertuples()]
    refs = [("fibroblast lines", "Fibroblast", FIB), ("lymphoid lines", "Lymphoid", CELL["lymphocyte"]), ("myeloid lines", "Myeloid", CELL["macrophage"])]
    rows += [(lab, ref.loc[u, "C"], max(ref.loc[u, "matched_q95"], ref.loc[u, "responsive_q95"]),
              ref.loc[u, "C"] > max(ref.loc[u, "matched_q95"], ref.loc[u, "responsive_q95"]), col) for lab, u, col in refs]
    n = len(rows)
    ys = [n - 1 - i + (0 if i < len(l) else -0.8) for i in range(n)]
    for y, (lab, v, q, ok, col) in zip(ys, rows):
        bar95(ax, y, q, 0.3)
        diamond(ax, v, y, col, ok, 18)
    rows_axis(ax, ys, [r[0] for r in rows], "clock pattern [C]", (-0.3, 0.9))
    for t, r in zip(ax.get_yticklabels(), rows):
        t.set_color(r[4] if r[4] != PURPLE else INK)
    return pd.DataFrame([dict(row=r[0], C=r[1], q95=r[2], beyond=r[3]) for r in rows])


# ----------------------------------------------------------------------------------------------------------- F
def one_axis(ax):
    p = rd("A529_cell_lines/output/posthoc_shape/plane.csv").iloc[0]
    c = rd("A529_cell_lines/output/posthoc_shape/companions.csv")
    nulls = {"matched": [c[c.kind == "matched"].ratio.to_numpy()], "stress": [c[c.kind == "responsive"].ratio.to_numpy()]}
    pf.null_strip(ax, ["cancer lines"], [p.ratio_l2_over_l1], nulls, colors=[PURPLE], ms=5, q=0.05)  # low = more on one axis: the lower tail
    ax.set(xlabel="second axis over first axis", xlim=(0, 0.8))
    ax.set_ylim(-0.7, 0.7)
    ax.text(0.79, 0.22, "matched genes", fontsize=SYM, color=GREY, ha="right", va="bottom")
    ax.text(0.79, -0.5, "stress genes", fontsize=SYM, color=GREY, ha="right", va="bottom")
    ax.text(0.02, 0.62, "more on one axis", fontsize=SYM, color=GREY, ha="left", va="top")
    return pd.Series(dict(observed=p.ratio_l2_over_l1, matched_median=np.median(nulls["matched"][0]), stress_median=np.median(nulls["stress"][0])))


# ----------------------------------------------------------------------------------------------------------- G
def lead(ax):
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
            ax.plot([q.delta_q05, q.delta_q95], [y, y], color=LIGHT, lw=7, solid_capstyle="butt", alpha=0.6, zorder=1)
        hline(ax, y, r.split_lo, r.split_hi, col)
        inside = (u, "matched") in cs.index and cs.loc[(u, "matched")].delta_q05 <= r.split_delta <= cs.loc[(u, "matched")].delta_q95
        diamond(ax, r.split_delta, y, col, not (inside or r.split_lo <= 0 <= r.split_hi))
        out.append(dict(row=lab, lead_h=r.split_delta, lo=r.split_lo, hi=r.split_hi))
    rows_axis(ax, [2, 1, 0], [r[0] for r in rows], "pre-mRNA lead over mRNA [h]", None, zero=False)
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------------------------------------- H
def outputs(ax):
    a488 = rd("A488_cancer_outputs/output/score/tests.csv").set_index("unit")
    a491 = rd("A488_cancer_outputs/output/a491/score/tests.csv").query("programme == 'healthy' and scope == 'gated'").iloc[0]
    a523 = rd("A488_cancer_outputs/output/a523/score/tests.csv").set_index("unit")
    own, host = "own clock", "patient's time"
    groups = [("cancer cells", PURPLE, [(own, a488.loc["cancer", "own_abs"], a488.loc["cancer", "own_comp_q95"]),
                                        (host, a488.loc["cancer", "host_abs"], a488.loc["cancer", "host_comp_q95"])]),
              ("fibroblasts", FIB, [(own, a488.loc["fibroblast", "own_abs"], a488.loc["fibroblast", "own_comp_q95"]),
                                    (host, a488.loc["fibroblast", "host_abs"], a488.loc["fibroblast", "host_comp_q95"])]),
              ("cell of origin", PURPLE, [(own, a491.own_given_host, a491.own_given_host_comp_q95)]),
              ("breast replication", PURPLE, [(own, a523.loc["cancer", "own_abs"], a523.loc["cancer", "own_comp_q95"])])]
    y, ys, labs, out = 0, [], [], []
    for g, col, rows in groups[::-1]:
        for lab, v, q in rows[::-1]:
            bar95(ax, y, q, 0.3)
            diamond(ax, v, y, col, v > q)
            ys.append(y)
            labs.append(lab)
            out.append(dict(group=g, row=lab, value=v, companion_q95=q))
            y += 1
        ax.text(0.5, y - 0.1, g, color=col, ha="right", va="bottom", fontsize=SYM)
        y += 1.1
    rows_axis(ax, ys, labs, "clock outputs following the state [strength]", (0, 0.5))
    ax.set_ylim(-0.7, y - 0.7)
    return pd.DataFrame(out[::-1])


# ----------------------------------------------------------------------------------------------------------- I
def bulk(ax):
    e = rd("A428_clock_levels_stress_cn/output/a448/estimates.csv")
    rows = [("cancer cells", e[(e.estimate == "E1") & (e.bulk == "TCGA main") & (e.single_cell == "C_cancer")].iloc[0], PURPLE),
            ("fibroblasts", e[(e.estimate == "E1") & (e.bulk == "TCGA main") & (e.single_cell == "C_fib")].iloc[0], FIB)]
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, r, col) in enumerate(rows):
        y = 1 - i
        hline(ax, y, r.lo90, r.hi90, col)
        diamond(ax, r.rho, y, col, False)
    rows_axis(ax, [1, 0], [r[0] for r in rows], "bulk follows single cells [rank correlation]", (-0.8, 0.9), zero=False)
    ax.set_ylim(-0.6, 1.6)
    return pd.DataFrame([dict(row=r[0], n_types=r[1].n_types, rho=r[1].rho, lo90=r[1].lo90, hi90=r[1].hi90) for r in rows])


def main():
    pf.use_style("journal")
    lay = pf.Layout("ABC;DEF;DGH;DII", width=pf.DOUBLE_COLUMN, row_heights=[50, 32, 32, 38], align=None)
    ax, cancers = lay.axes, order()
    out = {"A": panel_a(ax["A"], cancers), "B": panel_b(ax["B"], cancers), "C": panel_c(ax["C"]), "D": lineages(ax["D"]), "E": programmes(ax["E"]),
           "F": bulk(ax["F"]), "G": one_axis(ax["G"]), "H": lead(ax["H"]), "I": outputs(ax["I"])}
    d = lambda c, f=True: Line2D([], [], ls="", marker="o", ms=3.6, mfc=c if f else OPEN, mec=c)
    ax["A"].legend([Line2D([], [], ls="", marker="D", ms=4, color=PURPLE), Line2D([], [], ls="", marker="D", ms=4, mfc=OPEN, mec=PURPLE),
                    Line2D([], [], color=LIGHT, lw=5, alpha=0.7, solid_capstyle="butt"), d(FIB)],
                   ["beyond gene sets", "not beyond", "95 % of gene sets", "fibroblasts"], loc="lower left", bbox_to_anchor=(-0.17, 1.0), ncol=2, fontsize=SYM, handletextpad=0.4,
                   handlelength=1.3, columnspacing=0.8, labelspacing=0.25, borderpad=0)
    ax["B"].legend([d(BLUE), d(PURPLE), d(PURPLE, False), d(GREY_CLASS)], ["follow the patient", "do not follow", "undecided", "pattern not shown"], loc="lower left",
                   bbox_to_anchor=(-0.1, 1.0), ncol=2, fontsize=SYM, handletextpad=0.1, columnspacing=0.8, labelspacing=0.25, borderpad=0)
    fig = lay.finalize()
    pd.set_option("display.width", 200)
    for k, v in out.items():
        print(k)
        print(v.round(3).to_string())
    save(fig, "figS7")


if __name__ == "__main__":
    main()
