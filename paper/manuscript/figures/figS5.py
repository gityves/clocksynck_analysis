"""Figure S5. Systemic states and lesions, details (two pages: figS5a states, figS5b chronic disease and lesions).

Every value is read from a scored output table (paths below, relative to paper/exploratory). GTEx: aggregates only (per organ pair or per
organ; no donor row). Peak-time sign: + = later (clocksync offsets are negated).

Page a, intensive care and brain death
 a  pair phases of fast, ventilated and brain-dead donors folded on the day: ventilated pairs pile up at 0 / +-12 h (A109; descriptive).
    presentation/output/pair_phases/pairs.csv
 b  order intervals: how far organs may have moved given the arrangement correlation (A374, 14 genes); brain death at least 1.6 h.
    A374_order_interval/output/intervals.csv
 c  the loudest organs lose most: loss of loudness in intensive care against the organ's loudness on the reference map (A349, descriptive).
    A349_icu_limits/output/part2_tissues.csv (14 genes, pooled; whole blood left out)
 d  clock volume Q* against matched sets: ventilated vs fast, brain death vs ventilated (equivalence band), long vs short ventilation.
    A315_braindeath_gain/output/descriptive.csv, A335_review_batch/output/equivalence.csv
 e  alignment of internal time to the hour of death (R) per group, with the null q95 where stored (A554 alignment, A314).
 f  slow deaths and ventilated donors keep the arrangement (rho) beyond matched and responsive sets (A293 part 1); brain death does not.
    A293_organisation_levels/output/part1/{groups,sets}.csv
 g  brain-death arrangement change D_rho without one organ at a time (A317 post hoc) and adjusted for ischaemic time and RIN (A318).
    A317_braindeath_confirm/output/{posthoc_loto,a318_tests}.csv
 h  mice without a central clock: shift of each organ's phase from wild type, constant darkness without and with timed food (A319).
    A319_izumo_mouse/output/organs.csv
Page b, chronic disease and psoriasis
 i  gain and departure of the diseased organ against companion organs (A306): estimate, 90 % compatibility, detection limit.
 j  obesity coupling after ventilated donors and diabetes leave (A546; own group baselines, A558).
 k  COPD in the lungs of living patients (A555).
 l  coupling d* of the body in every scanned design, own group baselines (A558 details/body.csv).
 m  the psoriatic delay under every check: composition (A518), pre-mRNA (A345), the lesion's own profile (A521), treatment (A541).
 n  other lesions against the person's own tissue (A542, A254).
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
SUDDEN, SLOW, ICU, BD, LIVING = "#6E6E6E", C.ORANGE, C.BLUE, C.RED, C.CYAN
GREYS = (C.NULL_MATCHED, C.NULL_RESPONSIVE)
INK, GREY = C.INK, C.GREY


def rd(p, **kw):
    return pd.read_csv(E / p, **kw)


def hline(ax, y, lo, hi, col, lw=1.1, **kw):
    ax.plot([lo, hi], [y, y], color=col, lw=lw, solid_capstyle="round", zorder=2, **kw)


# ---------------------------------------------------------------- page a
def pair_phase_hist(ax):
    t = pd.read_csv(C.PRESENTATION / "output/pair_phases/pairs.csv")
    bins = np.arange(-6, 6.1, 1)
    for col, lab, c in (("fast", "sudden", SUDDEN), ("ventilated", "ventilated", ICU), ("brain_death", "brain death", BD)):
        h, _ = np.histogram(t[col], bins)
        ax.stairs(h / h.sum(), bins, color=c, lw=1.1, label=lab)
    ax.set(xlabel="organ-pair phase difference [h]", ylabel="share of pairs", xticks=[-6, -3, 0, 3, 6])
    ax.legend(frameon=False, loc="upper left", handlelength=1.0, fontsize=6)
    return t


def order_intervals(ax):
    t = rd("A374_order_interval/output/intervals.csv").query("gene_set == '14 genes'")
    t = t[t.group.isin(["slow deaths (Hardy 4)", "ventilated, living brain", "brain-dead organ donors"])]
    order = [("slow deaths (Hardy 4)", SLOW), ("ventilated, living brain", ICU), ("brain-dead organ donors", BD)]
    for i, (g, c) in enumerate(order):
        r = t[t.group == g].iloc[0]
        y = len(order) - 1 - i
        hline(ax, y, r.lower_h, r.upper_h, c, lw=3.0)
        if r.upper_at_grid_edge:
            ax.annotate("", xy=(r.upper_h + 0.5, y), xytext=(r.upper_h, y), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.8))
    sp = float(t.median_abs_pair_offset_fast_h.iloc[0])
    ax.axvline(sp, color=GREY, lw=0.7, ls=":")
    ax.set(yticks=range(3), yticklabels=["brain death", "ventilated", "slow death"], xlim=(0, 7), ylim=(-0.6, 2.6),
           xlabel="organs moved at most [h]")
    ax.tick_params(axis="y", length=0)
    return t


def loudest_lose_most(ax):
    """x: untimed gain of the A104 table (all donors, independent of the fast-vs-ventilated contrast on y)."""
    from figdata import gain_table
    t = rd("A349_icu_limits/output/part2_tissues.csv").query("gene_set == '14 genes' and design == 'pooled'")
    t = t[t.tissue != "Whole Blood"].copy()
    t["gain"] = gain_table()["gain"].reindex(t.tissue).values
    cols = [COLOR[gtex_system(k)] for k in t.tissue]
    ax.axhline(0, color=GREY, lw=0.5, ls="--")
    for x, lo, hi, c in zip(t.gain, t.lz2_lo90, t.lz2_hi90, cols):
        ax.plot([x, x], [lo, hi], color=c, lw=0.6, alpha=0.5)
    ax.scatter(t.gain, t.log_z2_ratio, s=12, c=cols, edgecolor="white", lw=0.3, zorder=3)
    ax.set(xlabel="organ loudness, untimed\n[gain, A104 table]", ylabel="loudness lost, ventilated\n[log ratio]")
    from scipy.stats import spearmanr
    print("S5a C: Spearman gain vs log_z2_ratio", spearmanr(t.gain, t.log_z2_ratio), "n", len(t))
    return t


def volume_contrasts(ax):
    d = rd("A315_braindeath_gain/output/descriptive.csv").set_index("contrast")
    eq = rd("A335_review_batch/output/equivalence.csv").query("gene_set == '14 genes' and donors == 'pooled'").iloc[0]
    rows = [("ventilated vs fast", d.loc["fast_vs_postmortem", "Q_star"], None, None, ICU),
            ("brain death vs ventilated", eq.Q_star, eq.lo90, eq.hi90, BD),
            ("long vs short ventilation", d.loc["od_top_vs_bottom_tertile", "Q_star"], None, None, GREY)]
    ax.axvspan(-eq.margin, eq.margin, color=GREY, alpha=0.12, lw=0, zorder=0)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (_, q, lo, hi, c) in enumerate(rows):
        y = 2 - i
        if lo is not None:
            hline(ax, y, lo, hi, c)
        ax.plot(q, y, "D", color=c, ms=4, mec="white", mew=0.4, zorder=4)
    ax.set(yticks=range(3), yticklabels=[r[0] for r in rows][::-1], ylim=(-0.6, 2.6), xlabel="clock volume beyond\nmatched sets [Q*]")
    ax.tick_params(axis="y", length=0)
    return rows, eq


def alignment(ax):
    a = rd("A554_slow_deaths/output/alignment.csv").set_index("group")
    b = rd("A314_vent_walltime/output/groups.csv").set_index("group")
    rows = [("sudden", a.loc["sudden", "R"], None, SUDDEN), ("intermediate", a.loc["intermediate", "R"], None, GREY),
            ("slow death", a.loc["slow", "R"], None, SLOW), ("intensive care", a.loc["intensive care", "R"], None, ICU),
            ("living brain", b.loc["ventilated_postmortem", "R"], b.loc["ventilated_postmortem", "null_q95_R"], LIVING),
            ("brain death", b.loc["organ_donor", "R"], b.loc["organ_donor", "null_q95_R"], BD)]
    n = len(rows)
    for i, (lab, r, q, c) in enumerate(rows):
        y = n - 1 - i
        ax.plot([0, r], [y, y], color=c, lw=0.6, alpha=0.5)
        ax.plot(r, y, "o", color=c, ms=4)
        if q is not None:
            ax.plot([q, q], [y - 0.3, y + 0.3], color=C.NULL_RESPONSIVE, lw=1.4)
    ax.set(yticks=range(n), yticklabels=[r[0] for r in rows][::-1], xlim=(0, 0.75), xlabel="internal time follows\nthe hour of death [R]")
    ax.tick_params(axis="y", length=0)
    return rows


def arrangement_sets(ax):
    g = rd("A293_organisation_levels/output/part1/groups.csv").set_index("group")
    s = rd("A293_organisation_levels/output/part1/sets.csv")
    order = [("slow_hardy4", "slow death", SLOW), ("ventilated_postmortem", "ventilated", ICU), ("organ_donor", "brain death", BD)]
    obs = [g.loc[k, "rho_clock"] for k, _, _ in order]
    nulls = {f: [s[(s.group == k) & (s.family == f)].rho.to_numpy() for k, _, _ in order] for f in ("matched", "responsive")}
    pf.null_strip(ax, [n for _, n, _ in order], obs, nulls, colors=[c for _, _, c in order], ms=4.5)
    ax.set_xlabel("arrangement kept [rho with fast deaths]")
    return g


def brain_death_robust(ax):
    l = rd("A317_braindeath_confirm/output/posthoc_loto.csv")
    adj = rd("A317_braindeath_confirm/output/a318_tests.csv").set_index("test").loc["H318.1", "D_rho"]
    base = l[l.dropped == "none"].iloc[0]
    one = l[l.dropped != "none"]
    ax.axvspan(0, base.responsive_q95, color=GREYS[1], alpha=0.18, lw=0)
    ax.axvline(0, color=GREY, lw=0.5)
    ax.scatter(one.D_rho, [1] * len(one), s=9, color=BD, alpha=0.7, edgecolor="none", zorder=3)
    ax.plot(base.D_rho, 2, "D", color=BD, ms=4.5, mec="white", mew=0.4, zorder=4)
    ax.plot(adj, 0, "D", color=BD, ms=4.5, mec="white", mew=0.4, zorder=4)
    ax.set(yticks=[0, 1, 2], yticklabels=["adjusted for\nischaemia, RIN", "without one\norgan", "all organs"], ylim=(-0.6, 2.6),
           xlim=(-0.05, 0.85), xlabel="arrangement change [D rho]")
    ax.tick_params(axis="y", length=0)
    return base, adj, one


def mouse_shift(ax):
    o = rd("A319_izumo_mouse/output/organs.csv")
    o = o[o.condition.isin(["DD", "FR"])].pivot_table(index="organ", columns=["condition", "genotype"], values="mu_deg")
    sh = {c: (((o[(c, "BKO")] - o[(c, "WT")] + 180) % 360) - 180) / 15 for c in ("DD", "FR")}
    for organ in o.index:
        ax.plot([0, 1], [sh["DD"][organ], sh["FR"][organ]], color=C.GREY, lw=0.6, zorder=1)
    cols = {"Liver": C.GREEN, "Heart": C.RED, "Kidney": C.BROWN, "Lung": C.CYAN, "Spleen": C.PURPLE, "Pituitary": C.PINK}
    for organ in o.index:
        for x, c in enumerate(("DD", "FR")):
            ax.plot(x, sh[c][organ], "o", color=cols[organ], ms=4, mec="white", mew=0.3, label=organ if x == 0 else None, zorder=3)
    ax.axhline(0, color=GREY, lw=0.5, ls="--")
    ax.set(xticks=[0, 1], xticklabels=["no timed\nfood", "timed\nfood"], xlim=(-0.4, 1.4), ylabel="phase shift from\nwild type [h]")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), handlelength=0.6, fontsize=6, labelspacing=0.3)
    return sh


# ---------------------------------------------------------------- page b
def gain_departure(ax):
    t = rd("A306_disease_gain_departure/output/score_tests.csv")
    names = {"t2d": "T2D", "htn": "hypertension", "smoking": "smoking"}
    rows = []
    for k in names:
        for ro in ("gain", "departure"):
            rows.append((k, ro, t[(t.condition == k) & (t.readout == ro)].iloc[0]))
    n = len(rows)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (k, ro, r) in enumerate(rows):
        y = n - 1 - i
        h = 1.645 * r.null_sd
        c = C.BLUE if ro == "gain" else C.GREEN
        ax.plot([-r.mde_80, r.mde_80], [y, y], color=C.LIGHT, lw=4.5, solid_capstyle="butt", zorder=0)
        hline(ax, y, r.delta - h, r.delta + h, c)
        ax.plot(r.delta, y, "o", ms=3.8, mfc=c if r.scored else "white", mec=c, mew=0.9, zorder=3)
    ax.set(yticks=np.arange(n // 2)[::-1] * 2 + 0.5, yticklabels=list(names.values()), ylim=(-0.6, n - 0.4), xlabel="own organs minus companion\norgans [log ratio]")
    ax.tick_params(axis="y", length=0)
    ax.legend([Line2D([], [], marker="o", color=C.BLUE, ls="", ms=3.5), Line2D([], [], marker="o", color=C.GREEN, ls="", ms=3.5),
               Line2D([], [], color=C.LIGHT, lw=4)], ["gain", "departure", "detection limit"], frameon=False, loc="lower right", fontsize=6,
              handlelength=0.9)
    ax.set_xlim(-1.05, 1.7)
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
    ax.set_xlabel("coupling, cases minus controls [d*]")
    return rows


def copd_living(ax):
    t = rd("A555_copd_second_cohort/output/score/tests.csv")
    names = {"primary": "two cohorts", "matched": "matched", "ever_smokers": "ever smokers", "only_GSE57148": "cohort 1",
             "only_GSE47460_GPL14550": "cohort 2, array 1"}
    t = t[t.design.isin(names)]
    rows = [names[d] for d in t.design]
    ax.axvspan(-0.239, 0.239, color=GREY, alpha=0.0)
    pf.intervals(ax, rows, t.L.to_numpy(), t.lo90.to_numpy(), t.hi90.to_numpy(), colors=[C.BLUE] + [GREY] * (len(t) - 1), ref=0.0)
    for y, m in zip(np.arange(len(t))[::-1], t.mde80):
        ax.plot([-m, m], [y, y], color=C.LIGHT, lw=4.5, solid_capstyle="butt", zorder=0)
    ax.set_xlabel("clock variance, COPD over controls\n[log ratio]")
    return t


def all_designs(ax):
    names = {"gtex_t2d": "T2D", "gtex_obese": "obesity", "gtex_htn": "hypertension", "gtex_ihd": "ischaemic heart", "gtex_copd": "COPD",
             "gtex_smoking": "smoking", "gtex_depression": "depression", "age": "ageing", "slow_deaths": "slow death",
             "intensive_care": "intensive care", "brain_death": "brain death", "crohn_all": "Crohn's", "taurus_groups": "inflamed gut",
             "skin_ad": "atopic skin", "heart_dcm": "dilated heart", "heart_myocarditis": "myocarditis", "masld_d2": "fatty liver",
             "ckd_kpmp": "kidney disease", "islets_t2d": "islets, T2D", "lung_natri_ild": "lung fibrosis", "endometriosis": "endometriosis",
             "ia_crohn": "Crohn's, 2nd atlas", "gse266616": "gut, 3rd atlas"}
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
    y = pf.intervals(ax, t.name.tolist(), t.est.to_numpy(), t.lo.to_numpy(), t.hi.to_numpy(), groups=t.kind.tolist(),
                     colors=[colmap[k] for k in t.kind], margin=0.15)
    ax.set_xlabel("coupling, cases minus controls [d*]")
    return t


def psoriasis_checks(ax):
    f = rd("A347_inflamed_skin/output/score/families.csv").query("disease == 'psoriasis' and family == 'matched'").set_index("readout")
    h = rd("A347_inflamed_skin/output/a451/score/families.csv").query("family == 'matched'").set_index("readout")
    a518 = rd("A518_psoriasis_composition/output/score/adjusted.csv").query("covariates == 'primary'").set_index("readout")
    p345 = rd("A345_tsoi_premrna/output/score/results.csv").query("disease == 'PSO'").set_index("waveform")
    a521 = rd("A521_lesion_profile/output/score/tests.csv").query("disease == 'psoriasis'").set_index("readout")
    a541 = rd("A541_psoriasis_treatment/output/score/main.csv").set_index("readout")
    a183 = pd.read_csv(E / "A336_two_readouts/output/part1/a183.csv").set_index("id").loc["A183_H183.1"]
    z = 1.645
    # (label, {readout: (later h, lo, hi or None)})
    R = [("discovery, nine series", {"core": (-f.loc["core", "clock_offset_h"], f.loc["core", "clock_placebo_sd_h"] * z),
                                       "14": (-f.loc["14", "clock_offset_h"], f.loc["14", "clock_placebo_sd_h"] * z)}),
         ("held-out series", {"core": (-h.loc["core", "clock_offset_h"], h.loc["core", "clock_placebo_sd_h"] * z),
                              "14": (-h.loc["14", "clock_offset_h"], h.loc["14", "clock_placebo_sd_h"] * z)}),
         ("blind cohort", {"core": (-float(a183.value_core), None), "14": (-float(a183.value_14), None)}),
         ("composition adjusted", {"core": (-a518.loc["core", "offset_h"], a518.loc["core", "null_sd_h"] * z),
                                   "14": (-a518.loc["14", "offset_h"], a518.loc["14", "null_sd_h"] * z)}),
         ("pre-mRNA", {"core": (-p345.loc["core", "u_offset_h"], ("ci", -p345.loc["core", "u_hi"], -p345.loc["core", "u_lo"])),
                       "14": (-p345.loc["all", "u_offset_h"], ("ci", -p345.loc["all", "u_hi"], -p345.loc["all", "u_lo"]))}),
         ("own amplitude profile", {"core": (-a521.loc["core", "offset_measured S_amp"], None), "14": (-a521.loc["14", "offset_measured S_amp"], None)}),
         ("cleared plaques, week 12", {"core": (-a541.loc["core", "o_week12_resp_h"], ("ci", -a541.loc["core", "o_week12_resp_hi90"],
                                                                                   -a541.loc["core", "o_week12_resp_lo90"])),
                                       "14": (-a541.loc["14", "o_week12_resp_h"], ("ci", -a541.loc["14", "o_week12_resp_hi90"],
                                                                                    -a541.loc["14", "o_week12_resp_lo90"]))}),
         ("not cleared, week 12", {"core": (-a541.loc["core", "o_week12_nonresp_h"], None), "14": (-a541.loc["14", "o_week12_nonresp_h"], None)})]
    n = len(R)
    ax.axvline(0, color=GREY, lw=0.5, ls="--")
    for i, (lab, d) in enumerate(R):
        y = n - 1 - i
        for ro, off, c, m in (("core", 0.14, C.BLUE, "o"), ("14", -0.14, C.BLUE, "D")):
            v, w = d[ro]
            if w is not None:
                lo, hi = (v - w, v + w) if not isinstance(w, tuple) else (w[1], w[2])
                hline(ax, y + off, lo, hi, c, lw=0.9)
            ax.plot(v, y + off, m, ms=3.6, mfc=c if m == "o" else "white", mec=c, mew=0.9, zorder=3)
    ax.set(yticks=range(n), yticklabels=[r[0] for r in R][::-1], ylim=(-0.6, n - 0.4), xlabel="lesion peaks later than uninvolved skin [h]")
    ax.tick_params(axis="y", length=0)
    ax.legend([Line2D([], [], marker="o", color=C.BLUE, ls="", ms=3.5), Line2D([], [], marker="D", mfc="white", mec=C.BLUE, ls="", ms=3.5)],
              ["core loop", "14 genes"], frameon=False, loc="upper right", fontsize=6, handletextpad=0.1)
    return R


def other_lesions(ax):
    m = rd("A542_other_skin_lesions/output/score/main.csv").query("readout == 'core'").set_index("group")
    a = rd("A254_paired_lesions/output/score_datasets.csv")
    pairs = lambda r: (-r.offset_h, -r.hi90, -r.lo90)  # noqa: E731  (later +)
    rows = [("psoriasis", *pairs(m.loc["psoriasis"]), C.BLUE, 465), ("seven other skin diseases", *pairs(m.loc["others"]), GREY, 191),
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
        ax.plot(v, y, "o", ms=3 + 2.2 * np.sqrt(k / 465), color=c, mec="white", mew=0.3, zorder=3)
    ax.set(yticks=range(n), yticklabels=[r[0] for r in rows][::-1], ylim=(-0.6, n - 0.4), xlabel="lesion peaks later than own tissue [h]")
    ax.tick_params(axis="y", length=0)
    return rows


def main():
    pf.use_style("journal")
    la = pf.Layout("abc;def;ghh", width=pf.DOUBLE_COLUMN, row_heights=[42, 42, 42], align=None)
    A = la.axes
    pair_phase_hist(A["a"]); order_intervals(A["b"]); loudest_lose_most(A["c"]); volume_contrasts(A["d"]); alignment(A["e"])
    arrangement_sets(A["f"]); base, adj, one = brain_death_robust(A["g"]); sh = mouse_shift(A["h"])
    figa = la.finalize(labels={k: k.upper() for k in "abcdefgh"})
    C.save(figa, "figS5a")
    lb = pf.Layout("ijk;lmn", width=pf.DOUBLE_COLUMN, row_heights=[60, 70])
    B = lb.axes
    gain_departure(B["i"]); obesity(B["j"]); copd_living(B["k"]); t = all_designs(B["l"]); psoriasis_checks(B["m"]); other_lesions(B["n"])
    figb = lb.finalize(labels={k: k.upper() for k in "ijklmn"})
    C.save(figb, "figS5b")
    pd.set_option("display.width", 200)
    print("brain death D_rho", round(base.D_rho, 3), "adjusted", round(adj, 3), "LOTO range", round(one.D_rho.min(), 3), round(one.D_rho.max(), 3))
    print("mouse shifts [h]", {k: v.round(1).to_dict() for k, v in sh.items()})
    print(t[["name", "est", "lo", "hi", "mde"]].round(3).to_string())


if __name__ == "__main__":
    main()
