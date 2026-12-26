"""Figure S5. Systemic states and lesions, details (two pages: figS5a states, figS5b chronic disease and lesions).

Every value is read from a scored output table (paths below, relative to paper/exploratory). GTEx: aggregates only (per organ pair or per
organ; no donor row). Peak-time sign: + = later (clocksync offsets are negated).

Page a, sudden death, slow death, intensive care, brain death (second drawing 2026-12-23, see SUPPLEMENT_PLAN.md)
 A  how far organs may have moved (A374, 14 genes), band = median pair offset in sudden deaths. A374_order_interval/output/intervals.csv
 B  loud organs lose most in intensive care: clock variance lost [fold] against organ volume (A349 descriptive; A104 table).
 C  agreement of body time with the hour of death, six groups (A554, A314).
 D  order kept against sudden deaths beyond matched and stress genes (A293 part 1).
 E  brain death keeps its volume: volume beyond matched genes with the equivalence band (A315, A335).
 F  brain death, order lost whatever organ is left out (A564 post hoc for brain death; registered test A317).
    A564_order_null/output/brain_death.csv
 G  SIMULATION, post hoc: false calls when only the strength of the clocks differs (A564 rates.csv; names from scripts/sim.py).
 H  mice without a central clock, phase shift without and with timed food (A319).
Page b, chronic disease and psoriasis
 I  volume and own noise of the diseased organs against the person's other organs [fold] (A306), band = smallest change seen.
 J  obesity and overweight, coupling change (A546; own group baselines, A558).
 K  COPD in the lungs of living patients (A555), clock variance [fold].
 L  coupling change of the body in every design read (A558 details/body.csv).
 M  the psoriatic delay under every check: blind cohort (A183), new cohort (A623), composition (A518), pre-mRNA (A345), the lesion's own profile (A521), treatment (A541).
 N  other lesions against the person's own tissue (A542, A254).
Peak-time sign: + = later. GTEx: aggregates only.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import paperfig as pf
import _common as C

sys.path.insert(0, str(C.PRESENTATION / "scripts"))
from _systems import COLOR, gtex_system  # noqa: E402

E = C.EXP
AF = E / "A558_group_baselines/output/after"
SUDDEN, SLOW, ICU, BD, LIVING = "#6E6E6E", "#0b5a66", "#17becf", C.RED, C.CYAN
GREYS = (C.NULL_MATCHED, C.NULL_RESPONSIVE)
INK, GREY = C.INK, C.GREY
KEY = [Line2D([], [], ls="", marker="o", ms=2.5, color=C.NULL_MATCHED, label="matched genes"),
       Line2D([], [], ls="", marker="o", ms=2.5, color=C.NULL_RESPONSIVE, label="stress genes"),
       Line2D([], [], color=C.NULL_RESPONSIVE, lw=1.2, label="95 %")]


def rd(p, **kw):
    return pd.read_csv(E / p, **kw)


def hline(ax, y, lo, hi, col, lw=1.1, **kw):
    ax.plot([lo, hi], [y, y], color=col, lw=lw, solid_capstyle="round", zorder=2, **kw)


# ---------------------------------------------------------------- page a
def order_intervals(ax):
    t = rd("A374_order_interval/output/intervals.csv").query("gene_set == '14 genes'")
    order = [("slow deaths (Hardy 4)", "slow death", SLOW), ("ventilated, living brain", "intensive care", ICU),
             ("brain-dead organ donors", "brain death", BD)]
    sp = float(t.median_abs_pair_offset_fast_h.iloc[0])
    ax.axvspan(0, sp, color=GREY, alpha=0.4 * 0.5, lw=0, zorder=0)
    ax.text(sp + 0.12, 2.52, "distance between organs\nin sudden death", color=GREY, va="top", fontsize=pf.small())
    for i, (g, _, c) in enumerate(order):
        r = t[t.group == g].iloc[0]
        y = len(order) - 1 - i
        hline(ax, y, r.lower_h, r.upper_h, c, lw=3.0)
        if r.upper_at_grid_edge:
            ax.annotate("", xy=(r.upper_h + 0.6, y), xytext=(r.upper_h, y), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.8))
    ax.set(yticks=range(3), yticklabels=[n for _, n, _ in order][::-1], xlim=(0, 7.2), ylim=(-0.6, 2.6), xlabel="organs may have moved by [h]")
    ax.tick_params(axis="y", length=0)
    return t


def loudest_lose_most(ax):
    """x: untimed volume of the A104 table (all donors, independent of the fast-vs-ventilated contrast on y)."""
    from figdata import gain_table
    from scipy.stats import spearmanr
    t = rd("A349_icu_limits/output/part2_tissues.csv").query("gene_set == '14 genes' and design == 'pooled'")
    t = t[t.tissue != "Whole Blood"].copy()
    t["gain"] = gain_table()["gain"].reindex(t.tissue).values
    cols = [COLOR[gtex_system(k)] for k in t.tissue]
    ax.axhline(1, color=GREY, lw=0.5, ls="--")
    for x, lo, hi, c in zip(t.gain, np.exp(t.lz2_lo90), np.exp(t.lz2_hi90), cols):
        ax.plot([x, x], [lo, hi], color=c, lw=0.6, alpha=0.5)
    ax.scatter(t.gain, np.exp(t.log_z2_ratio), s=14, c=cols, edgecolor="white", lw=0.3, zorder=3)
    ax.set(xscale="log", yscale="log", xticks=[1, 1.5, 2, 3], yticks=[0.5, 1, 2, 4], xlabel="organ volume",
           ylabel="clock variance lost in\nintensive care [fold]")
    ax.set_xticklabels(["1", "1.5", "2", "3"]); ax.set_yticklabels(["0.5", "1", "2", "4"])
    ax.minorticks_off()
    rho = spearmanr(t.gain, t.log_z2_ratio)
    print("S5a B: Spearman volume vs loss", rho, "n", len(t))
    return t


def alignment(ax):
    a = rd("A554_slow_deaths/output/alignment.csv").set_index("group")
    b = rd("A314_vent_walltime/output/groups.csv").set_index("group")
    rows = [("sudden", a.loc["sudden", "R"], None, SUDDEN), ("intermediate", a.loc["intermediate", "R"], None, GREY),
            ("slow death", a.loc["slow", "R"], None, SLOW), ("intensive care", b.loc["ventilated_postmortem", "R"], b.loc["ventilated_postmortem", "null_q95_R"], ICU),
            ("brain death", b.loc["organ_donor", "R"], b.loc["organ_donor", "null_q95_R"], BD)]
    n = len(rows)
    for i, (lab, r, q, c) in enumerate(rows):
        y = n - 1 - i
        ax.plot([0, r], [y, y], color=c, lw=0.6, alpha=0.5)
        ax.plot(r, y, "o", color=c, ms=4.5)
        if q is not None:
            ax.plot([q, q], [y - 0.3, y + 0.3], color=C.NULL_RESPONSIVE, lw=1.4)
    ax.set(yticks=range(n), yticklabels=[r[0] for r in rows][::-1], xlim=(0, 0.75), ylim=(-0.6, n - 0.4), xlabel="agreement with hour of death [R]")
    ax.tick_params(axis="y", length=0)
    return rows


def arrangement_sets(ax):
    g = rd("A293_organisation_levels/output/part1/groups.csv").set_index("group")
    s = rd("A293_organisation_levels/output/part1/sets.csv")
    order = [("slow_hardy4", "slow death", SLOW), ("ventilated_postmortem", "intensive care", ICU), ("organ_donor", "brain death", BD)]
    obs = [g.loc[k, "rho_clock"] for k, _, _ in order]
    nulls = {f: [s[(s.group == k) & (s.family == f)].rho.to_numpy() for k, _, _ in order] for f in ("matched", "responsive")}
    pf.null_strip(ax, [n for _, n, _ in order], obs, nulls, colors=[c for _, _, c in order], ms=4.5)
    ax.set(xlabel="order kept [rank correlation\nwith sudden deaths]", xlim=(-0.12, 0.95))
    ax.legend(handles=KEY, frameon=False, loc="lower right", fontsize=pf.small(), handletextpad=0.2, labelspacing=0.25, borderaxespad=0.1)
    return g


def volume_contrasts(ax):
    d = rd("A315_braindeath_gain/output/descriptive.csv").set_index("contrast")
    eq = rd("A335_review_batch/output/equivalence.csv").query("gene_set == '14 genes' and donors == 'pooled'").iloc[0]
    # stored as log(sudden / intensive care): the sign is turned so that every row reads "second state over first"
    rows = [("intensive care /\nsudden death", -d.loc["fast_vs_postmortem", "Q_star"], None, None, ICU),
            ("brain death /\nintensive care", eq.Q_star, eq.lo90, eq.hi90, BD),
            ("long / short\nventilation", d.loc["od_top_vs_bottom_tertile", "Q_star"], None, None, GREY)]
    ax.fill_between(np.exp([-eq.margin, eq.margin]), 0.62, 1.38, color=GREY, alpha=0.18, lw=0, zorder=0)
    ax.text(np.exp(eq.margin), 1.42, "no change", color=GREY, ha="right", va="bottom", fontsize=pf.small())
    ax.axvline(1, color=GREY, lw=0.5, ls="--")
    for i, (_, q, lo, hi, c) in enumerate(rows):
        y = 2 - i
        if lo is not None:
            hline(ax, y, np.exp(lo), np.exp(hi), c, lw=1.4)
        ax.plot(np.exp(q), y, "D", color=c, ms=5, mec="white", mew=0.4, zorder=4)
    ax.set(xscale="log", yticks=range(3), yticklabels=[r[0] for r in rows][::-1], ylim=(-0.6, 2.6), xlim=(0.55, 1.6), xticks=[0.6, 0.8, 1, 1.25],
           xlabel="clock variance beyond\nmatched genes [fold]")
    ax.set_xticklabels(["0.6", "0.8", "1", "1.25"]); ax.minorticks_off()
    print("S5a E:", [(r[0].replace(chr(10), " "), round(float(np.exp(r[1])), 2)) for r in rows], "band", np.exp([-eq.margin, eq.margin]).round(2), "interval", np.exp([eq.lo90, eq.hi90]).round(2))
    ax.tick_params(axis="y", length=0)
    return rows, eq


def brain_death_order(ax):
    """A564 (post hoc for brain death): order lost when organs are left out; per row the mean 95 % of the strength-kept null."""
    t = pd.read_csv(E / "A564_order_null/output/brain_death.csv")
    rows = [("all organs", t[t.tissues == "all"]), ("without blood", t[t.tissues == "without blood"]),
            ("without one\norgan", t[~t.tissues.isin(["all", "without blood"])])]
    for i, (lab, d) in enumerate(rows):
        y = 2 - i
        ax.plot([0, d.null_q95.mean()], [y, y], color=C.LIGHT, lw=6, solid_capstyle="butt", zorder=0)
        if i == 0:
            ax.text(0, y + 0.3, "95 % if the order were kept", color=GREY, va="center", fontsize=pf.small())
        ax.scatter(d.D_rho, y + np.random.default_rng(1).uniform(-0.14, 0.14, len(d)), s=11, color=BD, edgecolor="white", lw=0.3, zorder=3)
    ax.set(yticks=range(3), yticklabels=[r[0] for r in rows][::-1], ylim=(-0.6, 2.6), xlim=(0, 0.85), xlabel="loss of order [rank\ncorrelation lost]")
    ax.tick_params(axis="y", length=0)
    return rows


def false_calls(ax):
    """A564 simulation (only the strength of the second group's clocks, or its order, differs); share of 200 cohorts called."""
    r = rd("A564_order_null/output/rates.csv").set_index("scenario")
    names = {"same": "same clocks", "quieter_0.7": "quieter (0.7)", "quieter_0.5": "quieter (0.5)", "noisier_2": "noisier",
             "reorder_half": "half reordered", "reorder_full": "all reordered"}
    n = len(names)
    ax.axvline(5, color=GREY, lw=0.7, ls="--", zorder=0)
    for i, k in enumerate(names):
        y = n - 1 - i
        a, b = 100 * r.loc[k, "reject_raw"], 100 * r.loc[k, "reject_strength"]
        ax.plot([a, b], [y, y], color=C.LIGHT, lw=2, zorder=1)
        ax.plot(a, y, "o", ms=4.5, color=C.NULL_RESPONSIVE, mew=0, zorder=3)
        ax.plot(b, y, "o", ms=4.5, color=C.BLUE, mew=0, zorder=3)
    ax.legend([Line2D([], [], ls="", marker="o", ms=4, color=C.NULL_RESPONSIVE), Line2D([], [], ls="", marker="o", ms=4, color=C.BLUE)],
              ["donors exchanged between groups", "strength of the clocks kept"], frameon=False, loc="upper right", fontsize=pf.small(), handletextpad=0.2,
              bbox_to_anchor=(1.0, 0.98))
    ax.text(6.5, n - 0.55, "5 %", color=GREY, ha="left", va="center", fontsize=pf.small())
    ax.set(yticks=range(n), yticklabels=list(names.values())[::-1], ylim=(-0.6, n - 0.2), xlim=(-3, 104),
           xlabel="simulated cohorts called reordered [%]")
    ax.tick_params(axis="y", length=0)
    return r


def mouse_shift(ax_without, ax_with):
    """Phase of each organ relative to wild type on a clock face: a shift is circular (+10 h and -10 h are 4 h apart)."""
    o = rd("A319_izumo_mouse/output/organs.csv")
    o = o[o.condition.isin(["DD", "FR"])].pivot_table(index="organ", columns=["condition", "genotype"], values="mu_deg")
    sh = {c: (((o[(c, "BKO")] - o[(c, "WT")] + 180) % 360) - 180) / 15 for c in ("DD", "FR")}
    cols = {"Liver": C.GREEN, "Heart": C.RED, "Kidney": C.OLIVE, "Lung": C.CYAN, "Spleen": C.PURPLE, "Pituitary": C.PINK}
    for ax, c, title in ((ax_without, "DD", "without timed food"), (ax_with, "FR", "with timed food")):
        pf.clockface(ax, rmax=1.0, ticks=(0, 6, 12, 18), labels=False)
        h = sh[c].sort_values()
        spots = pf.spread(h.to_numpy(), 1.6)
        for (organ, v), t in zip(h.items(), spots):
            x, y = pf.on_clock(v, 1.0)
            ax.plot([0, x], [0, y], color=cols[organ], lw=1.6, solid_capstyle="round", zorder=3)
            ax.plot([x], [y], "o", ms=4.2, color=cols[organ], mec="white", mew=0.4, zorder=4)
            tx, ty = pf.on_clock(t, 1.17)
            ax.text(tx, ty, organ.lower(), color=cols[organ], ha="left" if tx > 0.12 else "right" if tx < -0.12 else "center", va="center", fontsize=pf.small())
        pf.compass_origin(ax, ms=3.2)
        ax.set(xlim=(-1.75, 1.75), ylim=(-1.4, 1.45))
        ax.set_title(title, pad=1)
    ax_without.text(0, -1.33, "top: as in wild type", color=GREY, ha="center", va="center", fontsize=pf.small())
    return sh


# ---------------------------------------------------------------- page b
def gain_departure(ax):
    t = rd("A306_disease_gain_departure/output/score_tests.csv")
    names = {"t2d": "diabetes", "htn": "hypertension", "smoking": "smoking"}
    rows = [(k, ro, t[(t.condition == k) & (t.readout == ro)].iloc[0]) for k in names for ro in ("gain", "departure")]
    n = len(rows)
    ax.axvline(1, color=GREY, lw=0.5, ls="--")
    for i, (k, ro, r) in enumerate(rows):
        y = n - 1 - i
        h = 1.645 * r.null_sd
        c = C.BLUE if ro == "gain" else C.GREEN
        ax.plot(np.exp([-r.mde_80, r.mde_80]), [y, y], color=C.LIGHT, lw=4.5, alpha=0.7, solid_capstyle="butt", zorder=0)
        hline(ax, y, np.exp(r.delta - h), np.exp(r.delta + h), c)
        ax.plot(np.exp(r.delta), y, "o", ms=3.8, mfc=c if r.scored else "white", mec=c, mew=0.9, zorder=3)
    ax.set(xscale="log", xticks=[0.5, 1, 2], yticks=range(n), yticklabels=[f"{names[k]}: {'volume' if ro == 'gain' else 'own noise'}" for k, ro, _ in rows][::-1],
           ylim=(-0.6, n - 0.4), xlim=(0.3, 4.2), xlabel="diseased organs over the person's\nother organs [fold]")
    ax.set_xticklabels(["0.5", "1", "2"]); ax.minorticks_off()
    ax.tick_params(axis="y", length=0)
    return rows


def obesity(ax):
    t = rd("A558_group_baselines/output/matched/a546/score/tests.csv")
    t = t[t.readout == "d_star"]
    names = {"module": "metabolic organs", "bodywide": "whole body", "muscle": "skeletal muscle"}
    rows = [(f"{'obesity' if d == 'obese' else 'overweight'}: {names[s]}", t[(t.design == d) & (t.selection == s)].iloc[0])
            for d in ("obese", "overweight") for s in ("module", "bodywide", "muscle")]
    est, lo, hi = [r.estimate for _, r in rows], [r.lo90 for _, r in rows], [r.hi90 for _, r in rows]
    cols = [C.BLUE if "muscle" not in n else C.ORANGE for n, _ in rows]
    pf.intervals(ax, [n for n, _ in rows], est, lo, hi, colors=cols, margin=0.15)
    ax.set_xlabel("coupling change")
    return rows


def copd_living(ax):
    t = rd("A555_copd_second_cohort/output/score/tests.csv")
    names = {"primary": "two cohorts", "matched": "matched", "ever_smokers": "ever smokers", "only_GSE57148": "first cohort",
             "only_GSE47460_GPL14550": "second cohort, array 1"}
    t = t[t.design.isin(names)]
    rows = [names[d] for d in t.design]
    pf.intervals(ax, rows, np.exp(t.L.to_numpy()), np.exp(t.lo90.to_numpy()), np.exp(t.hi90.to_numpy()), colors=[C.BLUE] + [GREY] * (len(t) - 1), ref=1.0)
    for y, m in zip(np.arange(len(t))[::-1], t.mde80):
        ax.plot(np.exp([-m, m]), [y, y], color=C.LIGHT, lw=4.5, alpha=0.7, solid_capstyle="butt", zorder=0)
    ax.set(xscale="log", xticks=[0.7, 1, 1.4], xlim=(0.65, 1.7), xlabel="clock variance, COPD over\ncontrols [fold]")
    ax.set_xticklabels(["0.7", "1", "1.4"]); ax.minorticks_off()
    return t


def all_designs(ax):
    names = {"gtex_t2d": "diabetes", "gtex_obese": "obesity", "gtex_htn": "hypertension", "gtex_ihd": "ischaemic heart", "gtex_copd": "COPD",
             "gtex_smoking": "smoking", "gtex_depression": "depression", "age": "ageing", "slow_deaths": "slow death",
             "intensive_care": "intensive care", "brain_death": "brain death", "crohn_all": "Crohn's", "taurus_groups": "inflamed gut",
             "skin_ad": "atopic skin", "heart_dcm": "dilated heart", "heart_myocarditis": "myocarditis", "masld_d2": "fatty liver",
             "ckd_kpmp": "kidney disease", "islets_t2d": "islets, diabetes", "lung_natri_ild": "lung fibrosis", "endometriosis": "endometriosis",
             "ia_crohn": "Crohn's, second atlas", "gse266616": "gut, third atlas"}
    rows = []
    for k, n in names.items():
        f = AF / k / "details/body.csv"
        if not f.exists():
            continue
        b = pd.read_csv(f, index_col=0)
        if "coupling (d*)" not in b.index:
            continue
        r = b.loc["coupling (d*)"]
        rows.append((n, r.estimate, r.lo, r.hi, r["mde"], k))
    t = pd.DataFrame(rows, columns=["name", "est", "lo", "hi", "mde", "design"])
    kind = t.design.map(lambda k: 0 if k.startswith(("gtex", "age")) else 1 if k in ("slow_deaths", "intensive_care", "brain_death") else 2)
    t = t.assign(kind=kind).sort_values(["kind"], kind="stable").reset_index(drop=True)
    colmap = {0: C.BLUE, 1: C.RED, 2: C.GREEN}
    scol = {"slow death": SLOW, "intensive care": ICU, "brain death": BD}
    y = pf.intervals(ax, t.name.tolist(), t.est.to_numpy(), t.lo.to_numpy(), t.hi.to_numpy(), groups=t.kind.tolist(),
                     colors=[scol.get(n, colmap[k]) for n, k in zip(t.name, t.kind)], margin=0.15)
    ax.set_xlabel("coupling change")
    return t


def psoriasis_checks(ax):
    f = rd("A347_inflamed_skin/output/score/families.csv").query("disease == 'psoriasis' and family == 'matched'").set_index("readout")
    h = rd("A347_inflamed_skin/output/a451/score/families.csv").query("family == 'matched'").set_index("readout")
    a518 = rd("A518_psoriasis_composition/output/score/adjusted.csv").query("covariates == 'primary'").set_index("readout")
    p345 = rd("A345_tsoi_premrna/output/score/results.csv").query("disease == 'PSO'").set_index("waveform")
    a521 = rd("A521_lesion_profile/output/score/tests.csv").query("disease == 'psoriasis'").set_index("readout")
    a541 = rd("A541_psoriasis_treatment/output/score/main.csv").set_index("readout")
    a183 = pd.read_csv(E / "A336_two_readouts/output/part1/a183.csv").set_index("id").loc["A183_H183.1"]
    a623 = rd("A623_delay_replication/output/delay.csv").query("biopsies == 'both sets'").set_index("genes")
    z = 1.645
    # (label, {readout: (later h, lo, hi or None)})
    R = [("nine series", {"core": (-f.loc["core", "clock_offset_h"], f.loc["core", "clock_placebo_sd_h"] * z),
                                       "14": (-f.loc["14", "clock_offset_h"], f.loc["14", "clock_placebo_sd_h"] * z)}),
         ("held-out series", {"core": (-h.loc["core", "clock_offset_h"], h.loc["core", "clock_placebo_sd_h"] * z),
                              "14": (-h.loc["14", "clock_offset_h"], h.loc["14", "clock_placebo_sd_h"] * z)}),
         ("blind cohort", {"core": (-float(a183.value_core), None), "14": (-float(a183.value_14), None)}),
         ("new cohort", {k: (a623.later_h[k], ("ci", a623.lo90[k], a623.hi90[k])) for k in ("core", "14")}),
         ("cell mix adjusted", {"core": (-a518.loc["core", "offset_h"], a518.loc["core", "null_sd_h"] * z),
                                   "14": (-a518.loc["14", "offset_h"], a518.loc["14", "null_sd_h"] * z)}),
         ("pre-mRNA", {"core": (-p345.loc["core", "u_offset_h"], ("ci", -p345.loc["core", "u_hi"], -p345.loc["core", "u_lo"])),
                       "14": (-p345.loc["all", "u_offset_h"], ("ci", -p345.loc["all", "u_hi"], -p345.loc["all", "u_lo"]))}),
         ("lesion's own amplitudes", {"core": (-a521.loc["core", "offset_measured S_amp"], None), "14": (-a521.loc["14", "offset_measured S_amp"], None)}),
         ("cleared plaques, week 12", {"core": (-a541.loc["core", "o_week12_resp_h"], ("ci", -a541.loc["core", "o_week12_resp_hi90"],
                                                                                   -a541.loc["core", "o_week12_resp_lo90"])),
                                       "14": (-a541.loc["14", "o_week12_resp_h"], ("ci", -a541.loc["14", "o_week12_resp_hi90"],
                                                                                    -a541.loc["14", "o_week12_resp_lo90"]))}),
         ("not cleared, week 12", {"core": (-a541.loc["core", "o_week12_nonresp_h"], None), "14": (-a541.loc["14", "o_week12_nonresp_h"], None)})]
    n = len(R)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, d) in enumerate(R):
        y = n - 1 - i
        for ro, off, c, m in (("core", -0.14, C.BLUE, "s"), ("14", 0.14, C.BLUE, "o")):
            v, w = d[ro]
            if w is not None:
                lo, hi = (v - w, v + w) if not isinstance(w, tuple) else (w[1], w[2])
                hline(ax, y + off, lo, hi, c, lw=0.9)
            ax.plot(v, y + off, m, ms=4 if m == "o" else 3.4, color=c, mew=0, zorder=3)
    ax.set(yticks=range(n), yticklabels=[r[0] for r in R][::-1], ylim=(-0.6, n - 0.4), xlabel="lesion peaks later than\nuninvolved skin [h]")
    ax.tick_params(axis="y", length=0)
    ax.legend([Line2D([], [], marker="o", color=C.BLUE, ls="", ms=3.5), Line2D([], [], marker="s", color=C.BLUE, ls="", ms=3.2)],
              ["all clock genes", "core genes"], frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=pf.small(), handletextpad=0.1, columnspacing=1.0, borderpad=0)
    return R


def other_lesions(ax):
    m = rd("A542_other_skin_lesions/output/score/main.csv").query("readout == 'core'").set_index("group")
    a = rd("A254_paired_lesions/output/score_datasets.csv")
    pairs = lambda r: (-r.offset_h, -r.hi90, -r.lo90)  # noqa: E731  (later +)
    rows = [("psoriasis", *pairs(m.loc["psoriasis"]), C.BLUE, 465), ("seven other skin\ndiseases", *pairs(m.loc["others"]), GREY, 191),
            ("hidradenitis", *pairs(m.loc["hidradenitis_suppurativa"]), GREY, 83), ("acne", *pairs(m.loc["acne"]), GREY, 30),
            ("vitiligo", *pairs(m.loc["vitiligo"]), GREY, 23)]
    for _, r in a.iterrows():
        if r.disease != "uterine fibroid" and r.disease != "hidradenitis":
            rows.append((r.disease, *pairs(r), GREY, r.pairs))
    n = len(rows)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, v, lo, hi, c, k) in enumerate(rows):
        y = n - 1 - i
        hline(ax, y, lo, hi, c)
        ax.plot(v, y, "s" if i < 5 else "o", ms=3 + 2.2 * np.sqrt(k / 465), color=c, mec="white", mew=0.3, zorder=3)  # skin on the core genes, the rest on all
    ax.set(yticks=range(n), yticklabels=[r[0] for r in rows][::-1], ylim=(-0.6, n - 0.4), xlabel="lesion peaks later than\nown tissue [h]")
    ax.tick_params(axis="y", length=0)
    return rows


def main():
    pf.use_style("journal")
    la = pf.Layout("aaaabbbbcccc;ddddeeeeffff;gggggghhhyyy", width=pf.DOUBLE_COLUMN, row_heights=[42, 42, 44], align=None)
    A = la.axes
    order_intervals(A["a"]); loudest_lose_most(A["b"]); alignment(A["c"]); arrangement_sets(A["d"]); volume_contrasts(A["e"])
    brain_death_order(A["f"]); rates = false_calls(A["g"]); sh = mouse_shift(A["h"], A["y"])
    figa = la.finalize(labels={k: k.upper() for k in "abcdefgh"}, skip=("y",))
    C.save(figa, "figS5a")
    lb = pf.Layout("ijk;lmn", width=pf.DOUBLE_COLUMN, row_heights=[60, 70])
    B = lb.axes
    gain_departure(B["i"]); obesity(B["j"]); copd_living(B["k"]); t = all_designs(B["l"]); psoriasis_checks(B["m"]); other_lesions(B["n"])
    figb = lb.finalize(labels={k: k.upper() for k in "ijklmn"})
    C.save(figb, "figS5b")
    pd.set_option("display.width", 200)
    print("mouse shifts [h]", {k: v.round(1).to_dict() for k, v in sh.items()})
    print(t[["name", "est", "lo", "hi", "mde"]].round(3).to_string())


if __name__ == "__main__":
    main()
