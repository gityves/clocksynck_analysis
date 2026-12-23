"""Figure S4: clocks before birth, in detail. Every panel draws an already scored table (no new statistic). Second drawing
(2026-12-23): fewer words, one message per panel. Diamond = observed value, filled when beyond both gene-set families; light
grey bar = 95 % of gene sets (the higher of the matched and stress families; only the 95 % value is stored, except in C).

A  the adrenal pattern survives removal of the cell mix, the liver's does not always: clock pattern C against the correction
   (none, cell markers, main axes, all cell scores, five axes). A438_fetal_composition/output/score/c.csv (registered, blind
   for the adrenal). The liver's likelihood-ratio version (A516 calls.csv) is in the caption.
B  fewer genes or the cortisol score removed: core genes alone (blind adrenal A328 dv:core, adrenal cortex A266, lung and
   liver A269) and, below the line, C of lung and liver after the cortisol-target score is regressed out (A243 before, A269
   after). Registered.
C  cortisol-responsive clock genes follow the core: first statistic (W) per organ over 200 matched gene sets. A307 tests.csv,
   companions.csv. Registered.
D  what a clock would have given: fetal C against an adult clock subsampled to the same design at half, three quarters and
   full strength (A243 feasibility, A240 curve; registered calibration).
E  the same organs after birth: A243/A237 l1.csv (registered postnatal controls).
F  brain by age, arrays only (A239 l1.csv; Kang, 12 genes). Forebrain and hindbrain by age are in E.
G  mouse embryo: A309 l1.csv, power_passrates.csv (registered, not blind for the earlier fetal results).
H  pre-mRNA lead over mRNA with 90 % interval, against the lead a daily input and an input of period <= 6 h would give (mRNA
   lifetime 1 h, an assumption): presentation/output/fetal_clock/lead_bounds.csv (A328 b, A339).
I  volume of the clock genes by age, as a fold over matched genes: two_axis_map d4_development.csv (A332 D4, descriptive).
J  one fetus carries the heart-kidney agreement: A505 loo_heart_kidney.csv (post hoc).

Status: aggregates of public data only. Output: output/figS4.{svg,pdf,png}.
    python figS4.py
"""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
from _common import (BLUE, BROWN, EXP, GREEN, GREY, INK, LIGHT, NULL_MATCHED, NULL_RESPONSIVE, ORANGE, PINK, PURPLE,
                     RED, OLIVE, PAPER, save)

ORGAN = {"adrenal": PURPLE, "cortex": PURPLE, "lung": OLIVE, "liver": GREEN, "heart": RED, "kidney": BROWN,
         "forebrain": PINK, "hindbrain": PINK, "ovary": ORANGE, "testis": ORANGE}


def read(folder, name, idx="test"):
    return pd.read_csv(EXP / folder / "output" / name).set_index(idx)


def diamond(ax, x, y, color, filled=True, s=24):
    ax.scatter([x], [y], marker="D", s=s, facecolor=color if filled else "white", edgecolor=color, lw=0.9, zorder=4)


def hbar(ax, y, q, h=0.3):
    """Light bar from the axis start to the 95 % value of gene sets (only that value is stored)."""
    ax.barh(y, q, height=2 * h, color=LIGHT, alpha=0.55, lw=0, zorder=1)


def rows_axis(ax, labels, xlabel, xlim, xticks=None):
    n = len(labels)
    ax.set_yticks(range(n), labels[::-1])
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlim(*xlim)
    if xticks is not None:
        ax.set_xticks(xticks)
    ax.set_xlabel(xlabel)
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    ax.tick_params(axis="y", length=0)


def bar_rows(ax, rows, xlabel, xlim, xticks=None, sep=None, ys=None):
    """rows: dicts (label, v, q, ok, color): bar to the gene-set 95 % value, diamond over it, first row on top."""
    n = len(rows)
    ys = ys if ys is not None else [n - 1 - i for i in range(n)]
    for y, r in zip(ys, rows):
        hbar(ax, y, r["q"], 0.22)
        diamond(ax, r["v"], y, r["color"], r["ok"])
    rows_axis(ax, [r["label"] for r in rows], xlabel, xlim, xticks)
    ax.set_yticks(ys, [r["label"] for r in rows])


def row(label, t, color, test=None):
    r = t.loc[test or label]
    return dict(label=label, v=r.C, q=max(r.matched_q95, r.responsive_q95), ok=bool(r.clock_specific), color=color)


# ---------------------------------------------------------------------------------------------------------- A
def panel_a(ax):
    c = pd.read_csv(EXP / "A438_fetal_composition/output/score/c.csv").query("test in ['dv:all', 'liver:all']")
    var = ["unadj", "primary", "s2", "s1", "s3"]
    lab = ["none", "cell\nmarkers", "main\naxes", "all cell\nscores", "five\naxes"]
    out = []
    for t, col, dx in (("dv:all", PURPLE, -0.19), ("liver:all", GREEN, 0.19)):
        r = c[c.test == t].set_index("variant").loc[var]
        ax.bar(np.arange(len(var)) + dx, np.maximum(r.matched_q95, r.responsive_q95), width=0.3, color=LIGHT, alpha=0.5, lw=0, zorder=0)
        ax.plot(np.arange(len(var)) + dx, r.C, color=col, lw=0.7, alpha=0.6, zorder=2)
        for i, (k, s) in enumerate(r.iterrows()):
            diamond(ax, i + dx, s.C, col, bool(s.clock_specific))
        out.append(r.assign(test=t)[["test", "n_comp", "C", "matched_q95", "responsive_q95", "clock_specific"]])
    ax.set_xticks(range(len(var)), lab)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(var) - 0.4)
    ax.set_ylim(0, 0.8)
    ax.set_ylabel("clock pattern [C]")
    ax.set_xlabel("cell mix removed by")
    ax.text(3.0, 0.745, "adrenal", color=PURPLE, ha="center", fontsize=pf.small())
    ax.text(1.95, 0.27, "liver", color=GREEN, ha="right", va="center", fontsize=pf.small())
    return pd.concat(out)


# ---------------------------------------------------------------------------------------------------------- B
def panel_b(ax):
    a328 = read("A328_fetal_running_loop", "score_a/l1.csv")
    a266 = read("A266_fetal_adrenal_drive", "l1.csv")
    a269 = read("A269_fetal_organs_drive", "l1.csv")
    a243 = read("A243_fetal_organs_pooled", "l1.csv")
    rows = [row("adrenal", a328, PURPLE, "dv:core"), row("adrenal cortex", a266, PURPLE, "cortex:core"),
            row("lung", a269, ORGAN["lung"], "lung:core"), row("liver", a269, GREEN, "liver:core"),
            row("lung", a269, ORGAN["lung"], "lung:gc"), row("liver", a269, GREEN, "liver:gc")]
    rows[4]["label"], rows[5]["label"] = "lung", "liver"
    bar_rows(ax, rows, "clock pattern [C]", (-0.05, 1.0), (0, 0.5, 1), ys=[7, 6, 5, 4, 2, 1])
    ax.text(0.99, 8, "core genes only", ha="right", va="center", fontsize=pf.small(), color=GREY)
    ax.text(0.99, 3, "cortisol score removed", ha="right", va="center", fontsize=pf.small(), color=GREY)
    ax.set_ylim(0.3, 8.6)
    out = pd.DataFrame(rows)
    out["before_cortisol_removal"] = [np.nan] * 4 + [a243.loc["lung:all"].C, a243.loc["liver:all"].C]
    return out


# ---------------------------------------------------------------------------------------------------------- C
def panel_c(ax):
    t = pd.read_csv(EXP / "A307_fetal_gc_pattern/output/tests.csv")
    comp = pd.read_csv(EXP / "A307_fetal_gc_pattern/output/companions.csv")
    organs = ["cortex", "lung", "liver"]
    names, color = ["adrenal\ncortex", "lung", "liver"], [ORGAN["adrenal"], ORGAN["lung"], ORGAN["liver"]]
    obs = [t[(t.organ == o) & (t.statistic == "W")].value.iloc[0] for o in organs]
    nulls = [comp[(comp.organ == o) & (comp.statistic == "W")].value.to_numpy() for o in organs]
    pf.null_strip(ax, names, obs, {"matched": nulls}, colors=color, ms=5)
    for y, v, null, c in zip((2, 1, 0), obs, nulls, color):
        if v <= np.quantile(null, 0.95):  # not beyond the matched genes: open
            ax.scatter([v], [y], marker="D", s=24, facecolor="white", edgecolor=c, lw=0.9, zorder=9)
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_xlabel("agreement with the core genes")
    return t[t.statistic == "W"].set_index("organ")[["value", "matched_q95", "matched_pct", "clock_specific"]]


# ---------------------------------------------------------------------------------------------------------- D
def panel_d(ax):
    """Fetal organ against draws of adult tissue at its design (200 subsamples), the adult clock at half and at full strength."""
    one = pd.read_csv(EXP / "A243_fetal_organs_pooled/output/feasibility_subsamples.csv")
    two = pd.read_csv(EXP / "A240_fetal_amplitude/output/subsamples_cm.csv").query("adjust == 'adjusted'")
    l243, l237 = read("A243_fetal_organs_pooled", "l1.csv"), read("A237_fetal_organs", "l1.csv")
    cases = [("heart", l243.loc["heart:all"], {k: one[(one.test == "heart:all") & (one.setting == k)].C for k in ("a0.5", "a1")}),
             ("kidney", l243.loc["kidney:all"], {k: one[(one.test == "kidney:all") & (one.setting == k)].C for k in ("a0.5", "a1")})]
    for o in ("forebrain", "hindbrain", "ovary"):
        d = two[two.label == f"{o}:4-20wpc"]
        cases.append((o, l237.loc[f"{o}:4-20wpc"], {"a0.5": d[d.setting == 0.5].stat, "a1": d[d.setting == 1.0].stat}))
    n = len(cases)
    pf.null_strip(ax, [c[0] for c in cases], [c[1].C for c in cases], {"half": [c[2]["a0.5"].to_numpy() for c in cases], "full": [c[2]["a1"].to_numpy() for c in cases]},
                  colors=["none"] * n, q=0.05, ms=0.1, s=1.6)
    rows = []
    for i, (o, c, d) in enumerate(cases):
        diamond(ax, c.C, n - 1 - i, ORGAN[o], bool(c.clock_specific))
        rows.append(dict(organ=o, fetal_C=c.C, half_median=d["a0.5"].median(), half_q05=d["a0.5"].quantile(0.05), full_median=d["a1"].median(), full_q05=d["a1"].quantile(0.05),
                         share_half_below=float((d["a0.5"] <= c.C).mean())))
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    ax.set(xlim=(-0.75, 1.02), ylim=(-0.6, n - 0.1), xlabel="clock pattern [C]")
    ax.legend([Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[0], mew=0), Line2D([], [], ls="", marker="o", ms=3, color=pf.NULL_GREYS[1], mew=0),
               Line2D([], [], ls="", marker="|", ms=6, mew=1.1, color=pf.NULL_GREYS[1])], ["adult clock at half strength", "at full strength", "5 %"], loc="lower left",
              bbox_to_anchor=(-0.02, 1.0), ncol=3, fontsize=pf.small(), handletextpad=0.1, columnspacing=0.8, borderpad=0)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------- E
def panel_e(ax):
    pre = {"heart": ("A243_fetal_organs_pooled", "heart:all"), "kidney": ("A243_fetal_organs_pooled", "kidney:all"),
           "liver": ("A243_fetal_organs_pooled", "liver:all"), "forebrain": ("A237_fetal_organs", "forebrain:4-20wpc"),
           "hindbrain": ("A237_fetal_organs", "hindbrain:4-20wpc")}
    p237 = read("A237_fetal_organs", "l1.csv")
    rows = []
    for o, (f, t) in pre.items():
        b, a = read(f, "l1.csv").loc[t], p237.loc[f"{o}:postnatal"]
        rows.append(dict(organ=o, before=b.C, after=a.C, before_ok=bool(b.clock_specific), after_ok=bool(a.clock_specific)))
    d = pd.DataFrame(rows)
    pf.slope(ax, d.before, d.after, labels=list(d.organ), colors=[ORGAN[o] for o in d.organ], names=("before\nbirth", "after\nbirth"), ms=4.2, lw=1.1, filled=list(zip(d.before_ok, d.after_ok)))
    ax.axhline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_ylabel("clock pattern [C]")
    return d


# ---------------------------------------------------------------------------------------------------------- F
def panel_f(ax):
    a239 = read("A239_fetal_brain", "l1.csv")
    rows = [row("before birth", a239, PINK, "brain_mean:prenatal"), row("of these,\n13 to 22 weeks", a239, PINK, "brain_mean:pcw13-22"),
            row("infancy, childhood", a239, PINK, "brain_mean:infant+child"), row("adult", a239, PINK, "brain_mean:adult")]
    bar_rows(ax, rows, "clock pattern [C]", (-0.3, 1.0), (0, 0.5, 1))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------- G
def panel_g(ax):
    m = pd.read_csv(EXP / "A309_mouse_embryo_organs/output/l1.csv").set_index("readout")
    pw = pd.read_csv(EXP / "A309_mouse_embryo_organs/output/power_passrates.csv").query("setting == 'a1'").set_index("readout")
    order = ["liver", "adrenal", "heart", "lung", "kidney"]
    col = {"liver": GREEN, "adrenal": PURPLE, "heart": RED, "lung": OLIVE, "kidney": BROWN}
    rows = []
    for i, o in enumerate(order):
        r, y = m.loc[o], len(order) - 1 - i
        hbar(ax, y, max(r.matched_q95, r.responsive_q95))
        ax.scatter([pw.loc[o, "median_C"]], [y], marker="o", s=12, facecolor="white", edgecolor=GREY, lw=0.8, zorder=3)
        diamond(ax, r.C, y, col[o], bool(r.clock_specific))
        rows.append(dict(readout=o, C=r.C, q95=max(r.matched_q95, r.responsive_q95), adult_size=pw.loc[o, "median_C"]))
    rows_axis(ax, order, "clock pattern [C]", (-0.6, 1.0), (-0.5, 0, 0.5, 1))
    ax.text(pw.loc["liver", "median_C"], len(order) - 0.45, "adult clock", ha="center", fontsize=pf.small(), color=GREY)
    ax.set_ylim(-0.7, len(order) + 0.1)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------- H
def panel_h(ax):
    t = pd.read_csv(PAPER / "presentation/output/fetal_clock/lead_bounds.csv")
    lab = {("delvalle", "all"): "adrenal", ("delvalle", "core"): "adrenal, core genes", ("liver", "all"): "liver, fetal",
           ("postnatal_liver", "all"): "liver, after birth"}
    n = len(t)
    ax.axvspan(t.lead_fast_h.iloc[0], 4.5, color=RED, alpha=0.12, lw=0)
    ax.axvline(t.lead_daily_h.iloc[0], color=GREY, lw=0.7, ls="--")
    ax.axvline(0, color=GREY, lw=0.4)
    for i, r in enumerate(t.itertuples()):
        y, c = n - 1 - i, GREY if r.unit.startswith("postnatal") else INK
        ax.plot([r.lo_h, r.hi_h], [y, y], color=c, lw=1.1)
        ax.scatter([r.lead_h], [y], s=16, color=c, zorder=3)
    ax.set_yticks(range(n), [lab[u, w] for u, w in zip(t.unit, t.waveform)][::-1])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-1.6, 4.5)
    ax.set_ylim(-0.7, n + 0.5)
    ax.set_xlabel("pre-mRNA lead over mRNA [h]")
    ax.text(t.lead_daily_h.iloc[0] + 0.08, n + 0.1, "daily input", ha="left", va="center", fontsize=pf.small(), color=GREY)
    ax.text(4.4, n + 0.1, "period\n<= 6 h", ha="right", va="center", fontsize=pf.small(), color=RED, linespacing=0.9)
    return t


# ---------------------------------------------------------------------------------------------------------- I
def panel_i(ax):
    d = pd.read_csv(EXP / "two_axis_map/output/d4_development.csv")
    bins = ["prenatal<12wpc", "prenatal>=12wpc", "birth-12y", ">=13y"]
    series = {"kidney": BROWN, "hindbrain": PINK, "forebrain": PINK}
    ends, names, cols, out = [], [], [], []
    for org, col in series.items():
        s = d[(d.dataset == "CardosoMoreira2019") & (d.organ == org)].set_index("bin").reindex(bins)
        x, v = np.arange(len(bins)), np.exp(s.log_V_ratio.to_numpy())
        ax.plot(x, v, color=col, lw=0.9, zorder=2)
        ax.scatter(x, v, s=14, facecolor=[col if p < 0.05 else "white" for p in s.p.fillna(1)], edgecolor=col, lw=0.9, zorder=3)
        k = 1 if org == "kidney" else int(np.nanargmax(np.where(np.isfinite(v), x, -1)))  # kidney: label the peak, the end is crowded
        ends.append((x[k], v[k]))
        names.append(org)
        cols.append(col)
        out.append(s.assign(organ=org, fold=v)[["organ", "log_V_ratio", "fold", "p"]])
    ax.axhline(1, color=GREY, lw=0.4, zorder=0)
    ax.set_yscale("log", base=2)
    ax.set_yticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"])
    ax.set_ylim(0.6, 9.5)
    ax.minorticks_off()
    ax.set_xticks(range(len(bins)), ["early\nfetal", "late\nfetal", "birth to\n12 y", "13 y\nand up"])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.3, 4.0)
    ax.set_ylabel("volume [fold over\nmatched genes]")
    for (x, v), n, c in zip(ends, names, cols):
        below = n == "kidney"
        ax.annotate(n, (x, v), xytext=(0, 7) if below else (4, 0), textcoords="offset points", fontsize=pf.small(), color=c,
                    va="center", ha="center" if below else "left")
    return pd.concat(out)


# ---------------------------------------------------------------------------------------------------------- J
def panel_j(ax):
    d = pd.read_csv(EXP / "A505_fetal_liver_lung_gate/output/loo_heart_kidney.csv")
    full = d[d.left_out == "none"].iloc[0]
    loo = d[d.left_out != "none"].sort_values("pairing_z", ascending=False).reset_index(drop=True)
    ax.axhline(full.pairing_z, color=INK, lw=0.6, zorder=1)
    ax.axhline(0, color=GREY, lw=0.4, zorder=0)
    ax.scatter(range(len(loo)), loo.pairing_z, s=18, color=[RED if not p else BLUE for p in loo.passes], zorder=3)
    ax.text(len(loo) - 0.55, full.pairing_z + 1.2, "all fetuses", ha="right", fontsize=pf.small(), color=GREY)
    ax.annotate("without this\nfetus", (len(loo) - 1, loo.pairing_z.iloc[-1]), xytext=(-5, 11), textcoords="offset points",
                ha="right", fontsize=pf.small(), color=RED)
    ax.set_xticks([])
    ax.set_xlabel("one fetus left out")
    ax.set_ylabel("agreement of clock states [z]")
    ax.set_xlim(-0.6, len(loo) - 0.4)
    ax.set_ylim(-2, 38)
    return loo


def main():
    pf.use_style("journal")
    lay = pf.Layout("AABC;DDEF;GHIJ", width=pf.DOUBLE_COLUMN, row_heights=[50, 46, 50])
    ax = lay.axes
    out = {"A": panel_a(ax["A"]), "B": panel_b(ax["B"]), "C": panel_c(ax["C"]), "D": panel_d(ax["D"]), "E": panel_e(ax["E"]),
           "F": panel_f(ax["F"]), "G": panel_g(ax["G"]), "H": panel_h(ax["H"]), "I": panel_i(ax["I"]), "J": panel_j(ax["J"])}
    h = [Line2D([], [], ls="", marker="D", ms=4, color=INK, label="beyond gene sets"),
         Line2D([], [], ls="", marker="D", ms=4, mfc="white", mec=INK, label="not beyond gene sets"),
         Line2D([], [], color=LIGHT, lw=5, alpha=0.7, label="95 % of gene sets"),
         Line2D([], [], ls="", marker="o", ms=2.5, color=NULL_MATCHED, label="matched genes (C)")]
    lay.shared_legend("GHIJ", h, [x.get_label() for x in h], side="bottom", ncol=4, fontsize=pf.small())
    fig = lay.finalize()
    pd.set_option("display.width", 200)
    for k, v in out.items():
        print(k)
        print(v.round(3).to_string())
    save(fig, "figS4")


if __name__ == "__main__":
    main()
