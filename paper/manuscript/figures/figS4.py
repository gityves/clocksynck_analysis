"""Figure S4: fetal details and limits. Every panel draws an already scored table (no new statistic).

a  liver after removing cell composition: LR' of the pooled fetal liver per adjustment (A516), over the 95th percentile
   of 200 matched and 200 responsive gene sets. Source exploratory/A516_fetal_liver/output/calls.csv. Registered, blind.
b  core loop alone (without PER1, PER2, NR1D1), C over gene-set q95: whole adrenal blind (A328 dv:core), adrenal cortex
   cells (A266), lung and liver (A269). Registered (A328 blind; A266/A269 not blind for the earlier results).
c  glucocorticoid adjustment: C of lung and liver before (A243) and after the glucocorticoid-target score is regressed
   out (A269 `:gc`). Registered.
d  the negatives with what would have been seen: fetal C of heart, kidney and the brain / gonad readouts against the
   median C of adult tissue subsampled to the same design at full, three-quarter and half size (A243 feasibility,
   A240 curve). Registered (A240/A243 calibration).
e  postnatal controls: C of the same organ before and after birth (A237, A239). Registered.
f  mouse embryo: C per organ with gene-set q95 and the median expected for an adult-size clock (A309). Registered,
   not blind for the earlier fetal results.
g  limits of the four-organ gate: the heart-kidney gate with each shared fetus left out (A505, post hoc, E).
h  pre-mRNA lead over mRNA [h] with its 90 % interval, against the lead of a daily input and of an input of period
   <= 6 h (mRNA lifetime 1 h; A328 part b, A339). The lifetime is an assumption: conditional (E).
i  developmental loudness: clock-plane variance relative to matched genes by developmental window in brain and kidney
   (A332 D4, descriptive, not blind).

Status: aggregates of public data only. Output: output/figS4.{svg,pdf,png}.
    python figS4.py
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
from _common import (BLUE, BROWN, EXP, GREEN, GREY, INK, LIGHT, NULL_MATCHED, NULL_RESPONSIVE, ORANGE, PINK, PURPLE,
                     RED, OLIVE, PAPER, save)

ORGAN = {"adrenal": PURPLE, "cortex": PURPLE, "lung": OLIVE, "liver": GREEN, "heart": RED, "kidney": OLIVE,
         "brain": PINK, "forebrain": PINK, "hindbrain": PINK, "ovary": ORANGE, "testis": ORANGE}


def read(folder, name, idx="test"):
    return pd.read_csv(EXP / folder / "output" / name).set_index(idx)


def ticks(ax, y, matched, responsive, h=0.34):
    ax.plot([matched] * 2, [y - h, y + h], color=NULL_MATCHED, lw=1.6, solid_capstyle="butt", zorder=2)
    ax.plot([responsive] * 2, [y - h, y + h], color=NULL_RESPONSIVE, lw=1.6, solid_capstyle="butt", zorder=2)


def diamond(ax, x, y, color, filled=True, s=22):
    ax.scatter([x], [y], marker="D", s=s, facecolor=color if filled else "white", edgecolor=color, lw=0.9, zorder=4)


def rows_panel(ax, rows, xlabel, xlim, xticks=None):
    """rows: dicts (label, v, m, r, ok, color); value diamond over the gene-set q95 ticks, one row each."""
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        ticks(ax, y, r["m"], r["r"])
        ax.plot([0, r["v"]], [y, y], color=r["color"], lw=0.5, alpha=0.5, zorder=1)
        diamond(ax, r["v"], y, r["color"], r["ok"])
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_yticks(range(len(rows)), [r["label"] for r in rows][::-1])
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlim(*xlim)
    if xticks is not None:
        ax.set_xticks(xticks)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)


def row(label, t, color, test=None):
    r = t.loc[test or label]
    return dict(label=label, v=r.C, m=r.matched_q95, r=r.responsive_q95, ok=bool(r.clock_specific), color=color)


def panel_a(ax):
    c = pd.read_csv(EXP / "A516_fetal_liver/output/calls.csv")
    lab = {"reference": "none", "primary": "marker PCs", "s2": "genome PCs", "s1": "all classes", "s3": "5 genome PCs"}
    c = c.set_index("variant").loc[list(lab)]
    for i, (k, r) in enumerate(c.iterrows()):
        y = len(c) - 1 - i
        ticks(ax, y, r.LR_matched_q95, r.LR_responsive_q95)
        ax.plot([0, r.LR], [y, y], color=GREEN, lw=0.5, alpha=0.5)
        diamond(ax, r.LR, y, GREEN)
    ax.set_yticks(range(len(c)), [lab[k] for k in c.index][::-1])
    ax.set_ylim(-0.7, len(c) - 0.3)
    ax.set_xlim(0, 15)
    ax.set_xlabel("likelihood-ratio LR'")
    ax.set_title("liver, LR' per adjustment", loc="left")
    ax.tick_params(axis="y", length=0)
    return c


def panel_b(ax):
    a328 = read("A328_fetal_running_loop", "score_a/l1.csv")
    a266 = read("A266_fetal_adrenal_drive", "l1.csv")
    a269 = read("A269_fetal_organs_drive", "l1.csv")
    rows = [dict(row("adrenal (blind)", a328, PURPLE, "dv:core")), dict(row("adrenal cortex", a266, PURPLE, "cortex:core")),
            row("lung", a269, ORGAN["lung"], "lung:core"), row("liver", a269, GREEN, "liver:core")]
    rows_panel(ax, rows, "C (core loop, 11 genes)", (-0.1, 1.0), (0, 0.5, 1))
    ax.set_title("core loop, blind adrenal first", loc="left")
    return rows


def panel_c(ax):
    a243 = read("A243_fetal_organs_pooled", "l1.csv")
    a269 = read("A269_fetal_organs_drive", "l1.csv")
    ys, out = {"lung": 1.0, "liver": 0.0}, []
    for o, col in (("lung", ORGAN["lung"]), ("liver", GREEN)):
        before, after = a243.loc[f"{o}:all"], a269.loc[f"{o}:gc"]
        for dy, r, filled in ((0.17, before, True), (-0.17, after, True)):
            y = ys[o] + dy
            ticks(ax, y, r.matched_q95, r.responsive_q95, 0.14)
            diamond(ax, r.C, y, col, bool(r.clock_specific))
        ax.plot([before.C, after.C], [ys[o] + 0.17, ys[o] - 0.17], color=col, lw=0.6, alpha=0.6, zorder=1)
        out.append(dict(organ=o, before=before.C, after=after.C, after_ok=bool(after.clock_specific)))
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_yticks([1.17, 0.83, 0.17, -0.17], ["lung before", "lung after", "liver before", "liver after"])
    ax.set_ylim(-0.6, 1.6)
    ax.set_xlim(0.3, 0.7)
    ax.set_xlabel("C (14 genes)")
    ax.set_title("glucocorticoid score removed", loc="left")
    ax.tick_params(axis="y", length=0)
    return out


def panel_d(ax):
    """Fetal C against the adult median C at the same design, at full / three-quarter / half size."""
    a243 = pd.read_csv(EXP / "A243_fetal_organs_pooled/output/feasibility_passrates.csv").set_index(["test", "setting"])
    a240 = pd.read_csv(EXP / "A240_fetal_amplitude/output/curve.csv").query("arm == 'cm'")
    a240 = a240.assign(setting=pd.to_numeric(a240.setting, errors="coerce")).dropna(subset=["setting"])
    a240 = a240.set_index(["label", "setting"])
    l237 = read("A237_fetal_organs", "l1.csv")
    cases = [("heart", "heart:all", a243, ORGAN["heart"], read("A243_fetal_organs_pooled", "l1.csv").loc["heart:all"].C),
             ("kidney", "kidney:all", a243, ORGAN["kidney"], read("A243_fetal_organs_pooled", "l1.csv").loc["kidney:all"].C)]
    for o in ("forebrain", "hindbrain", "ovary", "testis"):
        lab = f"{o}:4-20wpc"
        if any(l == lab for l, _ in a240.index):
            cases.append((o, lab, a240, ORGAN[o], l237.loc[lab].C))
    sizes = {1.0: ("a1", 1.0), 0.75: ("a0.75", 0.75), 0.5: ("a0.5", 0.5)}
    rows = []
    for i, (name, key, tab, col, c) in enumerate(cases):
        x = i
        med = {}
        for s, (k, _) in sizes.items():
            med[s] = tab.loc[(key, k if tab is a243 else s), "median_stat"]
        ax.plot([x, x], [med[0.5], med[1.0]], color=LIGHT, lw=3, solid_capstyle="round", zorder=1)
        for s, mk in ((1.0, "o"), (0.75, "s"), (0.5, "^")):
            ax.scatter([x], [med[s]], marker=mk, s=11, facecolor="white", edgecolor=GREY, lw=0.8, zorder=3)
        ax.scatter([x], [c], marker="D", s=24, color=col, zorder=4)
        rows.append(dict(organ=name, fetal_C=c, adult_full=med[1.0], adult_075=med[0.75], adult_half=med[0.5]))
    ax.axhline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_xticks(range(len(cases)), [c[0] for c in cases])
    ax.tick_params(axis="x", length=0, rotation=30)
    ax.set_xlim(-0.6, len(cases) - 0.4)
    ax.set_ylabel("C (14 genes)")
    ax.set_ylim(-0.3, 1.1)
    ax.set_title("fetal C vs adult-size clock", loc="left")
    ax.legend(handles=[Line2D([], [], ls="", marker="D", ms=4, color=GREY, label="fetal"), Line2D([], [], ls="", marker="o", ms=3.5, mfc="white", mec=GREY, label="adult, full"), Line2D([], [], ls="", marker="s", ms=3.5, mfc="white", mec=GREY, label="three quarters"), Line2D([], [], ls="", marker="^", ms=3.5, mfc="white", mec=GREY, label="half")], fontsize=5.5, frameon=False, loc="upper right", ncol=2, handletextpad=0.2, columnspacing=0.6)
    return pd.DataFrame(rows)


def panel_e(ax):
    pre = {"heart": ("A243_fetal_organs_pooled", "l1.csv", "heart:all"), "kidney": ("A243_fetal_organs_pooled", "l1.csv", "kidney:all"),
           "liver": ("A243_fetal_organs_pooled", "l1.csv", "liver:all"),
           "forebrain": ("A237_fetal_organs", "l1.csv", "forebrain:4-20wpc"),
           "hindbrain": ("A237_fetal_organs", "l1.csv", "hindbrain:4-20wpc")}
    post = {k: f"{k}:postnatal" for k in pre}
    p237 = read("A237_fetal_organs", "l1.csv")
    rows = []
    for i, (o, (f, n, t)) in enumerate(pre.items()):
        b, a = read(f, n).loc[t], p237.loc[post[o]]
        ax.plot([0, 1], [b.C, a.C], color=ORGAN[o], lw=0.9, zorder=2)
        ax.scatter([0], [b.C], s=16, facecolor=ORGAN[o] if bool(b.clock_specific) else "white", edgecolor=ORGAN[o], lw=0.9, zorder=3)
        ax.scatter([1], [a.C], s=16, facecolor=ORGAN[o] if bool(a.clock_specific) else "white", edgecolor=ORGAN[o], lw=0.9, zorder=3)
        rows.append(dict(organ=o, before=b.C, after=a.C, after_ok=bool(a.clock_specific)))
    d = pd.DataFrame(rows).sort_values("after")
    ax.set_xticks([0, 1], ["before\nbirth", "after\nbirth"])
    ax.set_xlim(-0.35, 1.35)
    ax.axhline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_ylabel("C (14 genes)")
    ax.set_title("same organs after birth", loc="left")
    ypos = d.after.to_numpy().copy()
    for _ in range(200):  # spread the labels symmetrically until they are 0.075 apart
        for k in range(1, len(ypos)):
            gap = ypos[k] - ypos[k - 1]
            if gap < 0.075:
                ypos[k - 1] -= (0.075 - gap) / 2
                ypos[k] += (0.075 - gap) / 2
    for r, yy in zip(d.itertuples(), ypos):
        ax.annotate(r.organ, (1.03, yy), va="center", fontsize=6, color=ORGAN[r.organ])
    ax.set_xlim(-0.35, 1.9)
    ax.set_ylim(-0.05, 1.0)
    return d


def panel_f(ax):
    m = pd.read_csv(EXP / "A309_mouse_embryo_organs/output/l1.csv").set_index("readout")
    pw = pd.read_csv(EXP / "A309_mouse_embryo_organs/output/power_passrates.csv").query("setting == 'a1'").set_index("readout")
    order = ["liver", "adrenal", "heart", "lung", "kidney"]
    for i, o in enumerate(order):
        y = len(order) - 1 - i
        r = m.loc[o]
        ticks(ax, y, r.matched_q95, r.responsive_q95)
        ax.scatter([pw.loc[o, "median_C"]], [y], marker="o", s=14, facecolor="white", edgecolor=GREY, lw=0.8, zorder=3)
        diamond(ax, r.C, y, GREEN if o == "liver" else ORGAN.get(o, OLIVE), bool(r.clock_specific))
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_yticks(range(len(order)), order[::-1])
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlim(-0.6, 1.0)
    ax.set_xlabel("C (14 genes); circle: adult-size clock")
    ax.set_title("mouse embryo", loc="left")
    ax.tick_params(axis="y", length=0)
    return m.loc[order, ["C", "matched_q95", "responsive_q95", "clock_specific"]]


def panel_g(ax):
    d = pd.read_csv(EXP / "A505_fetal_liver_lung_gate/output/loo_heart_kidney.csv")
    full = d[d.left_out == "none"].iloc[0]
    loo = d[d.left_out != "none"].sort_values("pairing_z", ascending=False).reset_index(drop=True)
    ax.axhline(full.pairing_z, color=INK, lw=0.5, zorder=1)
    ax.axhline(0, color=GREY, lw=0.4, zorder=0)
    ax.scatter(range(len(loo)), loo.pairing_z, s=16, color=[RED if not p else INK for p in loo.passes], zorder=3)
    ax.text(len(loo) - 0.5, full.pairing_z + 1, "all fetuses", ha="right", fontsize=6, color=GREY)
    ax.annotate("gate lost without\nthis fetus", (len(loo) - 1, loo.pairing_z.iloc[-1]), xytext=(-4, 12), textcoords="offset points",
                ha="right", fontsize=6, color=RED)
    ax.set_xticks([])
    ax.set_xlabel("each shared fetus left out in turn")
    ax.set_ylabel("organs paired, z")
    ax.set_title("heart-kidney organs paired", loc="left")
    ax.set_xlim(-0.6, len(loo) - 0.4)
    return loo


def panel_h(ax):
    t = pd.read_csv(PAPER / "presentation/output/fetal_clock/lead_bounds.csv")
    lab = {("delvalle", "all"): "adrenal", ("delvalle", "core"): "adrenal\ncore", ("liver", "all"): "liver fetal",
           ("postnatal_liver", "all"): "liver\nafter birth"}
    ax.axhspan(t.lead_fast_h.iloc[0], 4.5, color=RED, alpha=0.12, lw=0)
    ax.axhline(t.lead_daily_h.iloc[0], color=GREY, lw=0.7, ls="--")
    ax.axhline(0, color=GREY, lw=0.4)
    for i, r in enumerate(t.itertuples()):
        c = GREY if r.unit.startswith("postnatal") else INK
        ax.plot([i, i], [r.lo_h, r.hi_h], color=c, lw=1.1)
        ax.scatter([i], [r.lead_h], s=16, color=c, zorder=3)
    ax.set_xticks(range(len(t)), [lab[u, w] for u, w in zip(t.unit, t.waveform)])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(t) - 0.4)
    ax.set_ylim(-1.6, 4.5)
    ax.set_ylabel("lead [h]")
    ax.text(3.45, 1.15, "daily input", ha="right", fontsize=6, color=GREY)
    ax.text(3.45, 3.3, "input period <= 6 h", ha="right", fontsize=6, color=RED)
    ax.set_title("pre-mRNA lead over mRNA", loc="left")
    return t


def panel_i(ax):
    d = pd.read_csv(EXP / "two_axis_map/output/d4_development.csv")
    bins = ["prenatal<12wpc", "prenatal>=12wpc", "birth-12y", ">=13y"]
    series = {"kidney": ("CardosoMoreira2019", "kidney", RED if False else OLIVE), "hindbrain": ("CardosoMoreira2019", "hindbrain", PINK),
              "forebrain": ("CardosoMoreira2019", "forebrain", PINK)}
    for name, (ds, org, col) in series.items():
        s = d[(d.dataset == ds) & (d.organ == org)].set_index("bin").reindex(bins)
        x = np.arange(len(bins))
        ax.plot(x, s.log_V_ratio, color=col, lw=0.9, ls="-", zorder=2)
        ax.scatter(x, s.log_V_ratio, s=15, facecolor=[col if p < 0.05 else "white" for p in s.p.fillna(1)],
                   edgecolor=col, lw=0.9, zorder=3)
        last = s.log_V_ratio.dropna()
        ax.annotate(name, (x[bins.index(s.log_V_ratio.last_valid_index())], last.iloc[-1]), xytext=(3, 0),
                    textcoords="offset points", fontsize=6, color=col, va="center")
    ax.axhline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_xticks(range(len(bins)), ["< 12\nwpc", ">= 12\nwpc", "birth to\n12 y", ">= 13 y"])
    ax.set_xlim(-0.3, 4.0)
    ax.set_ylabel("clock-plane variance,\nlog ratio to matched genes")
    ax.set_title("loudness by age", loc="left")
    return d


def panel_comp(ax):
    c = pd.read_csv(EXP / "A438_fetal_composition/output/score/c.csv").query("test in ['dv:all', 'liver:all']")
    var = ["unadj", "primary", "s2", "s1", "s3"]
    lab = ["none", "marker\nPCs", "genome\nPCs", "all\nclasses", "5 genome\nPCs"]
    out = []
    for t, col, dx in (("dv:all", PURPLE, -0.17), ("liver:all", GREEN, 0.17)):
        r = c[c.test == t].set_index("variant").loc[var]
        for i, (k, q) in enumerate(r.iterrows()):
            x = i + dx
            ax.plot([x - 0.14, x + 0.14], [q.matched_q95] * 2, color=NULL_MATCHED, lw=1.6, zorder=2)
            ax.plot([x - 0.14, x + 0.14], [q.responsive_q95] * 2, color=NULL_RESPONSIVE, lw=1.6, zorder=2)
            diamond(ax, x, q.C, col, bool(q.clock_specific))
        ax.plot(np.arange(len(var)) + dx, r.C, color=col, lw=0.6, alpha=0.6, zorder=1)
        out.append(r.assign(test=t)[["test", "n_comp", "C", "matched_q95", "responsive_q95", "clock_specific"]])
    ax.set_xticks(range(len(var)), lab)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(var) - 0.4)
    ax.set_ylim(0.2, 0.8)
    ax.set_ylabel("C (14 genes)")
    ax.set_title("composition removed, C", loc="left")
    ax.text(3.0, 0.745, "adrenal", color=PURPLE, ha="center", fontsize=6)
    ax.text(2.0, 0.27, "liver", color=GREEN, ha="center", fontsize=6)
    ax.set_xlabel("composition removed by")
    return pd.concat(out)


def panel_signal(ax):
    t = pd.read_csv(EXP / "A307_fetal_gc_pattern/output/tests.csv")
    comp = pd.read_csv(EXP / "A307_fetal_gc_pattern/output/companions.csv")
    keys = [("cortex", "W"), ("lung", "W"), ("liver", "W"), ("lung", "L"), ("cortex", "L"), ("liver", "L")]
    rows = [f"{'adrenal' if o == 'cortex' else o} {s}" for o, s in keys]
    obs = [t[(t.organ == o) & (t.statistic == s)].value.iloc[0] for o, s in keys]
    nulls = [comp[(comp.organ == o) & (comp.statistic == s)].value.to_numpy() for o, s in keys]
    cols = [ORGAN["adrenal" if o == "cortex" else o] for o, _ in keys]
    pf.null_strip(ax, rows, obs, {"matched": nulls}, colors=cols, ms=5)
    ax.axvline(0, color=GREY, lw=0.4, zorder=0)
    ax.set_xlabel("signal-layer statistic")
    ax.set_title("signal layer, W and L", loc="left")
    return t.set_index(["organ", "statistic"])[["value", "matched_q95", "matched_pct", "clock_specific"]]


def panel_brain(ax):
    a239 = read("A239_fetal_brain", "l1.csv")
    a237 = read("A237_fetal_organs", "l1.csv")
    rows = [row("Kang prenatal", a239, PINK, "brain_mean:prenatal"), row("Kang 13-22 wpc", a239, PINK, "brain_mean:pcw13-22"),
            row("Kang infant, child", a239, PINK, "brain_mean:infant+child"), row("Kang adult", a239, PINK, "brain_mean:adult"),
            row("forebrain prenatal", a237, PINK, "forebrain:4-20wpc"), row("forebrain after birth", a237, PINK, "forebrain:postnatal"),
            row("hindbrain prenatal", a237, PINK, "hindbrain:4-20wpc"), row("hindbrain after birth", a237, PINK, "hindbrain:postnatal")]
    rows_panel(ax, rows, "C (12 or 14 genes)", (-0.3, 1.0), (0, 0.5, 1))
    ax.axhline(3.5, color=LIGHT, lw=0.5)
    ax.set_title("brain by developmental window", loc="left")
    return pd.DataFrame(rows)


def main():
    pf.use_style("journal")
    lay = pf.Layout("ABC;DEF;GHI;JKL", width=pf.DOUBLE_COLUMN, default_row_height=42)
    ax = lay.axes
    out = {"a": panel_a(ax["A"]), "composition": panel_comp(ax["B"]), "signal layer": panel_signal(ax["C"]),
           "core loop": pd.DataFrame(panel_b(ax["D"])), "glucocorticoid": pd.DataFrame(panel_c(ax["E"])),
           "brain": panel_brain(ax["F"]), "negatives": panel_d(ax["G"]), "postnatal": panel_e(ax["H"]),
           "mouse": panel_f(ax["I"]), "gate": panel_g(ax["J"]), "lead": panel_h(ax["K"]), "loudness": panel_i(ax["L"])}
    h = [Line2D([], [], ls="", marker="D", ms=4, color=INK, label="observed, clock-specific"),
         Line2D([], [], ls="", marker="D", ms=4, mfc="white", mec=INK, label="not clock-specific"),
         Line2D([], [], color=NULL_MATCHED, lw=1.6, label="matched genes, 95th pct"),
         Line2D([], [], color=NULL_RESPONSIVE, lw=1.6, label="responsive genes, 95th pct"),
         Line2D([], [], ls="", marker="o", ms=3.5, color=GREY, label="filled: clock-specific (h, l: C p < 0.05)")]
    lay.shared_legend("JKL", h, [x.get_label() for x in h], side="bottom", ncol=3, fontsize=6)
    fig = lay.finalize()
    pd.set_option("display.width", 200)
    for k, v in out.items():
        print(k)
        print(v.round(3).to_string() if hasattr(v, "round") else v)
    save(fig, "figS4")


if __name__ == "__main__":
    main()
