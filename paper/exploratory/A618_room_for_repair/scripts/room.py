"""A618, the table for the figure: per disease, the largest loss the data still allow on each axis, and the verdict of the registered rule.

Axes and margins (registered): strength of the clock (0.80 kept), outputs against their clock (0.80), the clock's hour against the rest of the body
(1 h), organs after death only: the clock against the hour of death (0.80). Limits are one-sided 95 %. Biopsies: controls collected like the cases.
New here: strength in biopsies (a618.py). Everything else was scored before and is read from its table (column `source`).

One axis can have several readings (outputs: as measured, cell mix removed; hours: 14 genes, core loop; organs: sudden deaths, all deaths). The
registration did not say which counts. Fixed after a first table had been seen, in the direction that can only take verdicts away: an axis is inside
its margin only if every reading of a source is, beyond it only if every reading is, and one reading beyond the margin blocks "little to restore".

    python room.py      # ../output/{room,verdicts,yardsticks}.csv
"""
import pickle

import a618 as M  # sets the paths
import coverage as V
import numpy as np
import pandas as pd

import a582 as A
import ungated as U

EXP, OUT, Z = M.EXP, M.OUT, M.Z95
MARGIN = {"strength": .8, "outputs": .8, "day": .8, "hours": 1.0}
BIOPSY, ORGANS = "biopsies", "organs after death"
GTEX = {"t2d": "type 2 diabetes", "obese": "obesity, insulin resistance", "htn": "hypertension", "ihd": "ischaemic heart disease", "copd": "COPD", "smoking": "smoking", "depression": "depression (organs)"}
HOURS = {"T2D": "t2d", "obesity": "obese", "hypertension": "htn", "ischaemic heart disease": "ihd", "COPD": "copd", "smoking": "smoking", "depression": "depression"}
ROWS: list = []


def add(disease, axis, where, reading, cohorts, estimate, lower, upper, agree, source):
    """Kept share (1: nothing lost) or hours (+ later), with one-sided 95 % limits. agree: the change holds without any one cohort."""
    if not np.isfinite([estimate, lower, upper]).all():
        return
    m = MARGIN[axis]
    if axis == "hours":
        room = max(abs(lower), abs(upper))
        inside, beyond = room < m, (lower > 0 or upper < 0) and abs(estimate) > m
    else:
        room = max(1 - lower, 0)
        inside, beyond = lower > m, upper < 1 and estimate < m
    ROWS.append(dict(disease=disease, axis=axis, where=where, reading=reading, cohorts=cohorts, estimate=estimate, lower=lower, upper=upper, room=room, inside=bool(inside), beyond=bool(beyond), agree=bool(beyond and agree), source=source))


def ratio_limits(e, lo, hi, k=Z / 1.96):
    """One-sided 95 % limits of a ratio from its two-sided 95 % interval."""
    return np.exp(np.log(e) - k * np.log(e / lo)), np.exp(np.log(e) + k * np.log(hi / e))


def strength(R, D):
    rng = np.random.default_rng([M.SEED, 94])
    reading = D.reading.iloc[0]
    for _, *classes in V.GROUP:
        for label, cls, pat in classes:
            r = D[D.disease == label]
            if len(r):
                r, Q = r.iloc[0], M.of_class(R, cls, pat)
                agree = len(Q) > 1 and all(M.pooled(Q[:i] + Q[i + 1:], reading, rng)["upper"] < 1 for i in range(len(Q)))
                add(label, "strength", BIOPSY, reading, r.cohorts, r.strength, r.lower, r.upper, agree, "A618 classes.csv")


def outputs():
    """Shared outputs (pooling and readable controls as A597), contrasts of the main pool only."""
    def ratio(Q):
        w = np.array([1 / (1 / r["n_case"] + 1 / r["n_control"]) / r["s"].mean() for r in Q])
        g = sum(k * r["p_boot"].real for k, r in zip(w, Q)) / sum(k * r["s_boot"] for k, r in zip(w, Q))
        return np.quantile(g[0] / g[1], [.05, .95])
    for tag, reading in (("", "as measured"), ("_axes10", "mix removed")):
        T = [r for x in ("", "_new") for r in pickle.load(open(A.OUT / f"ungated_terms{tag}{x}.pkl", "rb")) if r["programme"] == "shared" and r["pool"] and r["source"] == "same" and min(r["rel"]) >= A.MIN_REL]
        for _, *classes in V.GROUP:
            for label, cls, pat in classes:
                Q = M.of_class(T, cls, pat)
                P = U.pooled(Q) if Q else None
                if P and P["control_lo"] > 0:                              # else the controls show no link and the ratio means nothing
                    lo, hi = ratio(Q)
                    agree = len(Q) > 1 and hi < 1 and all(ratio(Q[:i] + Q[i + 1:])[1] < 1 for i in range(len(Q)))
                    add(label, "outputs", BIOPSY, reading, len(Q), P["ratio"], lo, hi, agree, f"A582 / A597 ungated_terms{tag}*.pkl")


def organs():
    L = pd.read_csv(EXP / "A382_disease_loudness/output/tests.csv").set_index("condition")
    T = pd.read_csv(EXP / "A545_bodywide_dampening/output/score/tests.csv").query("variant == 'main'").set_index("condition")
    P = pd.read_csv(EXP / "A576_timed_calibration/output/phase_limits.csv")
    P.index = P.condition.map(HOURS)
    O = {r: pd.read_csv(EXP / f"A584_conditions_link/output/conditions{t}.csv").query("programme == 'shared'").set_index("condition") for t, r in (("", "as measured"), ("_axes10", "mix removed"))}
    amp = lambda q, s: np.exp((q + np.array([0, -Z, Z]) * s) / 2)          # variance ratio to amplitude; errors from exchanged labels   # noqa: E731
    for c, label in GTEX.items():
        if c in T.index and np.isfinite(T.Q[c]):
            add(label, "strength", ORGANS, "sudden deaths", np.nan, *amp(T.Q[c], T.null_sd_Q[c]), False, "A545 score/tests.csv")
            add(label, "day", ORGANS, "sudden deaths", np.nan, *amp(T["T"][c], T.null_sd_T[c]), False, "A545 score/tests.csv")
        add(label, "strength", ORGANS, "all deaths", np.nan, *amp(L.Q[c], abs(L.label_q05[c]) / Z), False, "A382 tests.csv")
        add(label, "hours", ORGANS, "14 genes", np.nan, P.pooled_later_h[c], P.pooled_lo90[c], P.pooled_hi90[c], False, "A576 phase_limits.csv")
        for r, o in O.items():
            add(label, "outputs", ORGANS, r, np.nan, 1 + o.change[c], 1 - o.loss_limit_95[c], 1 + o.change[c] + Z * (o.hi[c] - o.lo[c]) / 3.92, False, "A584 conditions*.csv")


def hours():
    """Lesion against the same person's uninvolved tissue; tables count an advance as positive, here + is later."""
    H = pd.read_csv(EXP / "A542_other_skin_lesions/output/score/main.csv").set_index(["group", "readout"])
    F = pd.read_csv(EXP / "A347_inflamed_skin/output/score/families.csv").query("family == 'matched'").set_index(["disease", "readout"])
    G = pd.read_csv(EXP / "A479_disease_scan/output/gut_pool_series.csv")
    for r in ("14", "core"):
        name = "14 genes" if r == "14" else "core loop"
        for g, label in (("psoriasis", "psoriasis"), ("hidradenitis_suppurativa", "hidradenitis")):     # its pool of other lesions holds other diseases than the class here
            h = H.loc[(g, r)]
            add(label, "hours", BIOPSY, name, h.n_series, -h.offset_h, -h.hi90, -h.lo90, g == "psoriasis", "A542 score/main.csv")
        f = F.loc[("atopic_dermatitis", r)]
        add("atopic dermatitis", "hours", BIOPSY, name, 8, -f.clock_offset_h, -f.clock_offset_h - Z * f.clock_placebo_sd_h, -f.clock_offset_h + Z * f.clock_placebo_sd_h, False, "A347 score/families.csv")
        e, s = (G.off, G.off_se) if r == "14" else (G.core, G.core_se)
        w = 1 / s**2
        m, se = -(w * e).sum() / w.sum(), w.sum() ** -.5
        add("inflammatory bowel disease", "hours", BIOPSY, name, len(G), m, m - Z * se, m + Z * se, False, "A479 gut_pool_series.csv")
    d = pd.read_csv(EXP / "A254_paired_lesions/output/score_datasets.csv").set_index("dataset")
    for g, label in (("GSE16134", "periodontitis"), ("GSE57218", "osteoarthritis"), ("GSE43292", "atherosclerosis")):
        add(label, "hours", BIOPSY, "14 genes", 1, -d.offset_h[g], -d.hi90[g], -d.lo90[g], False, "A254 score_datasets.csv")


def judge(label, T, D):
    """(verdict, reason, allowed loss per axis: worst reading of a source, best source)."""
    g = T[T.disease == label]
    S = g.groupby(["axis", "where"]).agg(inside=("inside", "all"), beyond=("beyond", "all"), agree=("agree", "all"), room=("room", "max")).reset_index()
    room = S.groupby("axis").room.min()
    has = set(S.axis)
    if (S.beyond & S.agree).any():
        return "something to restore", ", ".join(S[S.beyond & S.agree].axis), room
    away = g[g.beyond]
    wide = [a for a, x in S.groupby("axis") if not x.inside.any()]
    if "strength" in has and len(has) > 1 and not wide and not len(away):
        return "little to restore", "", room
    if "strength" not in has:
        c = D[(D.disease == label) & D.primary]
        why = "controls from elsewhere only" if len(c) and not (c.controls_from == "main pool").any() else "clock too weakly read"
    elif len(away):
        why = "a change in one reading or cohort: " + ", ".join(f"{r.axis} {r.estimate:.2f} ({r['reading']}, {'organs' if r['where'] == ORGANS else f'{r.cohorts:.0f} cohort(s)'})" for _, r in away.iterrows())
    elif len(has) == 1:
        why = "strength only" + (", limit too wide" if wide else "")
    else:
        why = "limit too wide: " + ", ".join(wide)
    return "not known", why, room


def yardsticks():
    n = pd.read_csv(EXP / "A587_human_misalignment/output/nightshift_timed.csv").set_index("what").loc["clock"]          # later_h: + later
    v = pd.read_csv(EXP / "A587_human_misalignment/output/window.csv").set_index("programme").loc["shared"]             # clock_shift_h: - later
    s = pd.read_csv(OUT / "gtex.csv").query("primary").iloc[0]
    i = pd.read_csv(OUT / "gtex_icu.csv").query("reading == 'mix removed, excess'").iloc[0]
    t = pd.read_csv(OUT / "tests.csv").query("primary and pool == 'main pool'").iloc[0]
    m = pd.read_csv(EXP / "A603_treated_by_timing/output/tests.csv").set_index("test")
    a, b = m.loc["H603.1 clock of fat strengthened"], m.loc["H603.2 clock of fat moved (h, + later)"]
    k = Z / 1.96                                                           # two-sided 95 % intervals to one-sided limits
    R = []

    def put(what, axis, e, lo, hi, source):
        R.append(dict(what=what, axis=axis, estimate=e, lower=lo, upper=hi, source=source))
    night, eight, ten = "sleep, light and meals moved by 12 h for three days, healthy men, muscle", "meals within 8 h for five days, overweight men, muscle", "meals within 10 h for eight weeks, men at risk of diabetes, fat"
    put(night, "strength", n.size_ratio, *ratio_limits(n.size_ratio, n.size_lo, n.size_hi), "A587")
    put(night, "hours", n.later_h, n.later_h - k * (n.later_h - n.lo), n.later_h + k * (n.hi - n.later_h), "A587")
    put("slow against sudden death, organs", "strength", s.all_donors_strength, s.all_donors_lower, s.all_donors_upper, "A618 gtex.csv")
    put("intensive care against sudden death, organs", "strength", i.strength, i.lower, i.upper, "A618 gtex_icu.csv")
    put("120 disease contrasts", "strength", t.strength, t.lower, t.upper, "A618 tests.csv")
    put(eight, "strength", v.clock_amplitude_ratio, *ratio_limits(v.clock_amplitude_ratio, v.clock_amp_lo, v.clock_amp_hi), "A587")
    put(eight, "hours", -v.clock_shift_h, -v.clock_shift_h - k * (v.clock_hi - v.clock_shift_h), -v.clock_shift_h + k * (v.clock_shift_h - v.clock_lo), "A587")
    put(ten, "strength", a.estimate, *ratio_limits(a.estimate, a.lo, a.hi), "A603")
    put(ten, "hours", b.estimate, b.estimate - k * (b.estimate - b.lo), b.estimate + k * (b.hi - b.estimate), "A603")
    return pd.DataFrame(R)


def main():
    C = pd.read_csv(OUT / "classes.csv")
    D = C[C.primary & (C.controls_from == "main pool") & (C.sd < .5)].reset_index(drop=True)
    strength(M.main_pool(pickle.load(open(OUT / "terms_fine.pkl", "rb"))), D)
    outputs()
    organs()
    hours()
    T = pd.DataFrame(ROWS)
    T.to_csv(OUT / "room.csv", index=False)
    Y = yardsticks()
    Y.to_csv(OUT / "yardsticks.csv", index=False)
    rows = []
    for label in dict.fromkeys([c[0] for _, *k in V.GROUP for c in k] + list(GTEX.values())):
        v, why, room = judge(label, T, C)
        rows.append(dict(disease=label, verdict=v, reason=why, **{f"{a}_room": room.get(a, np.nan) for a in MARGIN}))
    W = pd.DataFrame(rows).sort_values(["verdict", "strength_room"])
    W.to_csv(OUT / "verdicts.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 300, "display.max_colwidth", 110)
    print(W.round(2).to_string(index=False), "\n\n", W.verdict.value_counts().to_dict(), "\n\n", Y.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
