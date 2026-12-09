"""A475 report, from output files only (aggregates; GTEx tables stay in the git-ignored output/):
- friction.csv: the 20 A470 rows with a `status` (fixed + commit / documented / open + why), then the new rows;
- report.csv: one row per registered item (part, item, readout, old, compass, lo, hi, call, agrees, cause, note);
- regression_candidates.csv: the agreeing items as real-data regression tests (inputs, call, readout, tolerance).

    python report.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
EXP = HERE.parents[1]
A470 = EXP / "A470_compass_port_check/output"
PAPER = HERE.parents[2]
FIX = "176c3b9"  # clocksync commit of the A475 fixes (template-free fail-soft: e4179a8, 68bf031)
NONCALL = ("undecided", "steady", "", "nan")  # manifestations that are not calls; "gene sets not readable" is none

STATUS = [  # the A470 friction rows, in file order
    "fixed 7af3ec1 (A470): absent or partly measured clock genes dropped and flagged",
    f"fixed {FIX}: groups nested in strata stop the comparison; a table's stratum column is announced",
    f"fixed {FIX}: per-compartment 95 % intervals (`<estimate>_lo/_hi`) in comparison.csv and the summary",
    f"documented (README design limits) and flagged up front ({FIX}); open: whether two anchors should be read on "
    "each other (a one-compartment host) is a user decision",
    f"fixed {FIX} (as C1)",
    "fixed d8b0d2b (A470): float32 counts",
    "no change: matching on unbalanced covariates as designed",
    f"fixed {FIX}: one anchor stops before any stage with a message",
    "documented (README design limits: a two-compartment pair is its own host)",
    "documented; cause of the D_rho difference found (A475 E6: the A464 disattenuation); open: user decision",
    f"fixed {FIX}: the one-anchor message names anchors=None with pairs for two-compartment designs",
    f"fixed {FIX}: one compartment per donor reads the pattern only; donors with one compartment among others "
    "already counted in stage 1 (the A470 filter was the script's)",
    "fixed 9270911 (A470): sample-level covariates kept",
    "fixed by A473 / A474 (organ exclusion list); A475 C3 rerun reported",
    f"fixed {FIX}: the paired core-loop offset prints its interval",
    f"fixed {FIX}: the timed body amplitude needs times that track the host in every arm, else not determinable",
    f"fixed {FIX}: unreadable thresholds give 'gene sets not readable: no verdict' and no limit; a collapse on one "
    "compartment's own host counts for that compartment only; open: the body-wide statistics keep the whole-set rule "
    "(with 20 sets one failure blanks them; user decision)",
    "documented (README, compass docstring): profiled; gene-set host fits converge slowly (flat likelihoods); a "
    "looser EM tolerance moves gene-set leverages (profile_em_tolerance.csv), so not cut",
    "open: a wide-table reader is a new feature outside compass (user-side read); proposed",
    "documented (README) and quantified (A475 E3 detection limits); open: pooled reading is a user decision",
]
NEW_STATUS = {  # new rows (p1, p2), by (source, first words of the note)
    "KeyError ['PER1']": f"fixed {FIX}: the paired route drops absent clock genes (flagged); GSE16134 rerun",
    "pairs `r` is the log": "open: rename or document (`r` = log variance ratio; the A255 pair r is `coherence`); "
                            "coherence has no gene-set percentiles: proposed",
    "gate-failed reference": "no change: a failed gate is not read (n_pairs 0); coherence is descriptive",
    "anchors=None prints": f"fixed {FIX}: no two-anchor flag in two-compartment pair designs",
    "`stratum` for a bulk": f"documented {FIX} (docstring: where `stratum` is read for each input kind)",
    "one-compartment design": "no change: fast-mode permutation floor as designed (mode='paper' for reported p)",
    "values='log2' needs": "open: the approximate-counts flag also prints for paired log designs; cosmetic",
    "A387's 34 tables": "no change: gene_sets=False is the documented route for clock-gene-only tables (the call "
                        "then says gene sets were not drawn)",
    "cs.pool needs Compass": "open: pooling saved runs (`Compass.load` or `pool` from folders) is a new feature; "
                             "proposed",
    "pooled_shared 'z'": "open: the pooled gate z and its gene-set threshold are different statistics from the old "
                         "class pairing; user decision (row 5.2)",
    "numpy LinAlgError": "fixed e4179a8, 68bf031: template_free leaves the failing compartment empty (flagged); "
                         "liver rerun",
    "28 types x 237": "documented (README runtime; lung atlas 30 min at n_jobs=1)",
    "pattern.csv beats_gene_sets": "documented: the companion draw differs from A447 (seeded per run); open: T/NK "
                                   "COAD is a user decision",
    "clocksync HEAD moved": "documented: report rows name the commit; warnings open (cosmetic)",
}


def friction():
    f = pd.read_csv(A470 / "friction.csv")
    assert len(f) == len(STATUS), (len(f), len(STATUS))
    f["status"], f["source"] = STATUS, "A470"
    new = []
    for p in sorted(OUT.glob("friction_new_*.csv")):
        n = pd.read_csv(p).assign(source="A475 " + p.stem.replace("friction_new_", ""))
        n["status"] = [next((v for k, v in NEW_STATUS.items() if k in str(x)), "open: see note") for x in n.note]
        new.append(n)
    out = pd.concat([f] + new, ignore_index=True)
    out.to_csv(OUT / "friction.csv", index=False)
    return out


ROWS = []


def row(part, item, readout, old, compass, lo=np.nan, hi=np.nan, call="", agrees="", cause="", note=""):
    ROWS.append(dict(part=part, item=item, readout=readout, old=old, compass=compass, lo=lo, hi=hi, call=call,
                     agrees=agrees, cause=cause, note=note))


def table(run, name):
    f = OUT / run / f"{name}.csv"
    return pd.read_csv(f, index_col=0) if f.exists() else None


def order_p(run):
    s = OUT / run / "summary.txt"
    if not s.exists():
        return np.nan, ""
    m = re.search(r"Organ order .*?: (.*?) \(rho ([-0-9.]+), permutation p ([0-9.e-]+)", s.read_text())
    return (float(m.group(3)), m.group(1)) if m else (np.nan, "")


# ---- Part 1 -------------------------------------------------------------------------------------------------------
def e1():
    b, c = table("e1_icu_timed", "body"), table("e1_icu_timed", "comparison")
    if b is None:
        return row(1, "E1 timed", "", -0.625, np.nan, agrees="pending")
    s = b.loc["shared rhythm"]
    t = b.loc["body amplitude (timed)"]
    row(1, "E1 timed", "(a) body shared rhythm, log ventilated / fast", -0.625, s.estimate, s.lo, s.hi, s.verdict,
        "yes" if s.verdict == "quieter" and s.lo <= -0.625 <= s.hi else "no",
        note=f"Holm {s.p_holm:.3g}; timed row: {t.verdict[:200]}")
    n = b.loc["own noise"]
    row(1, "E1 timed", "(b) body own noise not called", "kappa -0.054", n.estimate, n.lo, n.hi, n.verdict,
        "yes" if not str(n.verdict).startswith(("noisier", "steadier")) else "no")
    bad = [k for k, r in c.iterrows() if str(r.call_volume) == "up" or str(r.call_noise) == "up"]
    q = [k for k, r in c.iterrows() if str(r.call_volume) == "down"]
    row(1, "E1 timed", "(c) no organ louder or noisier", "none", f"{len(bad)} of {len(c)}", call=f"quieter: {q}",
        agrees="yes" if not bad else "no")


def e3():
    d = pd.read_csv(OUT / "e3_detached_limit.csv")
    sh = d[d.clock_shaped_above_sets.astype(str) == "True"]
    sh = sh[sh.cancer != "LUAD"]
    for cause in ("detached", "power", "rule"):
        k = sh[sh.cause == cause]
        row(1, "E3 detached", f"clock-shaped non-LUAD cancers: {cause}", "", f"{len(k)} of {len(sh)}",
            note="; ".join(f"{r.cancer} n {r.n} c_hi {r.c_hi:.2f} limit {r.limit_median:.2f}" for r in k.itertuples()),
            agrees="cause assigned")
    p = d[d.cancer.str.startswith("pooled")].iloc[0]
    row(1, "E3 detached", "pooled c of cancer cells (inverse variance, descriptive)", "z2 near 0 (A440)", p.c, p.c_lo,
        p.c_hi, note=str(p.cause), agrees="reported")


def e6():
    d = pd.read_csv(OUT / "e6_decompose.csv")
    for r in d.itertuples():
        row(1, "E6 D_rho", r.variant, 0.621, r.D_rho, call=f"rho ventilated {r.rho_ventilated:.3f}, organ donors "
            f"{r.rho_organ_donor:.3f}", agrees="explains" if r.within_0_10_of_old else "",
            cause="A464 reliability disattenuation" if r.within_0_10_of_old else "")


def e5_order():
    from clocksync.stats import holm
    conds = ["t2d", "obese", "htn", "ihd", "copd", "depression", "smoking"]
    ps = {c: order_p(f"e5_{c}")[0] for c in conds}
    ok = {c: p for c, p in ps.items() if np.isfinite(p)}
    adj = dict(zip(ok, holm(list(ok.values())))) if ok else {}
    sp = pd.read_csv(OUT / "e5_obese_spread.csv").set_index("set").loc["summary"]
    auto = order_p("e5_obese_auto")
    v = order_p("e5_obese")[1]
    items = dict(holm=adj.get("obese", np.nan) < 0.05 if "obese" in adj else None, spread=bool(sp.above_q95),
                 auto=auto[1].startswith("reordered") if auto[1] else None)
    stands = all(x is True for x in items.values())
    row(1, "E5 obesity reordered", "(i) Holm over the E5 arrangement p", "A379: no reorder",
        adj.get("obese", np.nan), call=v, note="raw p: " + ", ".join(f"{c} {p:.3g}" for c, p in ok.items())
        + f"; {len(ok)} of 7 conditions read")
    row(1, "E5 obesity reordered", "(iii) reference pair-phase spread vs matched sets (h)", "", sp.spread_h,
        call=f"matched median {sp.matched_median:.2f}, q95 {sp.matched_q95:.2f}", note="above q95: "
        f"{bool(sp.above_q95)}; reference = all controls before matching (post hoc simplification)")
    row(1, "E5 obesity reordered", "(iv) anchors='auto'", "", auto[0], call=auto[1])
    row(1, "E5 obesity reordered", "call stands (all of i, iii, iv)", "", str(stands),
        agrees="not supported" if not stands else "stands", note=str(items))


def c3():
    rd = table("c3_working_hours", "reading")
    if rd is None:
        return row(1, "C3", "circular r vs A123 truth (i)", 0.945, np.nan, agrees="pending")
    sys.path.insert(0, str(PAPER))
    from common.benchmark import evaluate as ev
    truth = pd.read_csv(EXP / "A123_working_hours/output/truth_i.csv", index_col=0)
    te = ev.tissue_errors(pd.DataFrame({"amplitude": rd.rel_amplitude, "offset_h": rd.offset_h}), truth)
    r = ev.circ_corr(te.offset_h, te.offset_h_true)
    rng = np.random.default_rng(0)
    b = [ev.circ_corr(te.offset_h.to_numpy()[i], te.offset_h_true.to_numpy()[i])
         for i in (rng.integers(0, len(te), len(te)) for _ in range(1000))]
    row(1, "C3", f"circular r of offsets vs A123 truth (i), {len(te)} tissues", 0.945, r, np.nanquantile(b, .025),
        np.nanquantile(b, .975), agrees="yes" if r >= 0.895 else "no",
        note=f"median |offset error| {te.offset_err_h.abs().median():.2f} h; log2 amplitude r "
        f"{np.corrcoef(te.log2_amp, te.log2_amp_true)[0, 1]:.3f} (A123 0.976, A470 0.869); anchors "
        f"{int(table('c3_working_hours', 'anchors').anchor.sum())}")


def e5():
    for cond in ("t2d", "obese", "htn", "ihd", "copd", "depression", "smoking"):
        st, b = table(f"e5_{cond}", "comparison"), table(f"e5_{cond}", "body")
        if st is None:
            row(1, "E5", f"{cond}", "steady", np.nan, agrees="pending")
            continue
        decl = [k for k in st.index if str(st.loc[k, "tier"]).startswith("confirm")]
        calls = {k: st.loc[k, "manifestation"] for k in decl if str(st.loc[k, "manifestation"]) not in NONCALL
                 and not str(st.loc[k, "manifestation"]).startswith("gene sets not readable")}
        bc = {k: v for k, v in b.verdict.items() if str(v).startswith(("quieter", "louder", "noisier", "steadier",
                                                                       "less coupled", "more coupled", "reorganized"))}
        unread = [k for k, v in b.verdict.items() if str(v).startswith("gene sets not readable")]
        note = ("module d*: " + ", ".join(f"{k} {st.loc[k, 'd_star']:+.2f} [{st.loc[k, 'd_star_lo']:+.2f}, "
                                          f"{st.loc[k, 'd_star_hi']:+.2f}]" for k in decl)
                + f"; body rows with unreadable gene sets: {unread}; organ order: {order_p(f'e5_{cond}')[1]}")
        if cond == "obese":
            steady = [k for k in decl if st.loc[k, "manifestation"] == "steady"]
            row(1, "E5", "obese: not steady in every module tissue", "not equivalent after A450",
                f"steady in {len(steady)} of {len(decl)}", call=f"module calls {calls}; body calls {bc}",
                agrees="yes" if len(steady) < len(decl) else "no", note=note)
        else:
            row(1, "E5", f"{cond}: no module or body call", "steady (A164 / A233 / A450)",
                f"{len(calls)} module, {len(bc)} body calls", call=f"module calls {calls}; body calls {bc}",
                agrees="yes" if not calls and not bc else "no", note=note,
                cause="" if not calls and not bc else "design: A233 tested module d* and offset; compass tests each "
                "declared tissue on four axes" if cond != "t2d" else "")


# ---- Part 2 -------------------------------------------------------------------------------------------------------
def organs():
    from scipy.stats import spearmanr
    r = table("organs_fast", "reading")
    if r is None:
        return
    a = pd.read_csv(EXP / "A294_floor/output/tissues.csv").set_index("tissue")
    solid = [t for t in a.index if t not in ("Whole Blood", "Testis") and t in r.index]
    S = r.loc[solid, "S"].astype(float)
    fold = float(np.sqrt(S.max() / S.min()))
    rho_s = float(spearmanr(S, a.loc[solid, "S"]).statistic)
    row(2, "2.1 organ volumes", f"sqrt(max S / min S), {len(solid)} solid tissues", 3.10, fold,
        call=f"Spearman with A294 S {rho_s:.3f}; max {S.idxmax()}, min {S.idxmin()}",
        agrees="yes" if 2.48 <= fold <= 3.88 and rho_s >= 0.90 else "no")
    rho = float(spearmanr(r.loc[solid, "own_amplitude"], r.loc[solid, "coupling"]).statistic)
    row(2, "3.1 louder follow closer (human)", "Spearman own_amplitude vs coupling", 0.745, rho,
        agrees="yes" if rho >= 0.595 else "no", note="companions not ported (not a compass readout)")
    sh = pd.read_csv(OUT / "organs_fast/shared.csv", header=None, index_col=0)[1]
    lev, qm, qr = (float(sh[k]) for k in ("person_leverage", "person_matched_q95", "person_responsive_q95"))
    row(2, "2.4 person volume", "stage-5 leverage (14 genes)", 0.765, lev, call=f"matched q95 {qm:.3f}, responsive "
        f"q95 {qr:.3f}; {sh['person_verdict']}", agrees="yes" if abs(lev - 0.765) <= 0.10 and lev > max(qm, qr)
        else "no")


def age():
    b = table("age_old_young", "body")
    if b is None:
        return row(2, "4.4 age", "", 1.038, np.nan, agrees="pending")
    s = b.loc["shared rhythm"]
    lo, hi = np.exp(s.lo / 2), np.exp(s.hi / 2)
    ok = (str(s.verdict).startswith("steady") or lo <= 1.038 <= hi) and not str(s.verdict).startswith(("quieter",
                                                                                                         "louder"))
    row(2, "4.4 age", "body shared rhythm as amplitude ratio exp(estimate / 2), old / young", 1.038,
        float(np.exp(s.estimate / 2)), lo, hi, s.verdict, "yes" if ok else "no")


def agents():
    """Rows of the port agents, with the lead's corrections (1.2 specificity, 4.6 pool recomputed)."""
    for tag in ("p1", "p2"):
        f = OUT / f"report_{tag}.csv"
        if not f.exists():
            continue
        for r in pd.read_csv(f).itertuples():
            if str(r.row) == "4.6":
                continue
            agrees, note = r.agrees, f"{r.note} [port agent {tag}]"
            if str(r.row) == "1.2" and "fat-skin" in str(r.readout):
                agrees = "value yes; specificity not testable"
                note = ("the registered rule also asks the pair statistic to beat both gene-set families: compass "
                        "prints no gene-set percentile for `coherence` (its `r` is a log variance ratio); the gate's "
                        "pairing z beats them. " + note)
            if str(r.row) == "1.4":
                note = "interval: compass offset_lo/hi = offset +- 1.96 x swap-null SD (95 %). " + note
            row(2, str(r.row), r.readout, r.old, r.compass, r.lo, r.hi, r.call, agrees, r.cause, note)
    rows = []
    for g in ("GSE16134", "GSE57218", "GSE43292", "GSE192352", "GSE151243"):
        p = table(f"lesion_{g}", "pairs")
        if p is not None:
            rows.append(p.iloc[0].to_dict() | {"series": g})
    d = pd.DataFrame(rows)
    se = (d.offset_hi - d.offset_lo) / 3.92
    w = 1 / se ** 2
    est, s = float((w * d.offset_h).sum() / w.sum()), float(np.sqrt(1 / w.sum()))
    lo, hi = est - 1.96 * s, est + 1.96 * s
    row(2, "4.6", f"pooled lesion offset (h), inverse variance over {len(d)} series", 0.01445, est, lo, hi,
        f"{int(d.n_pairs.sum())} pairs; per series: " + ", ".join(f"{a} {o:+.2f}" for a, o in zip(d.series, d.offset_h)),
        "yes" if lo <= 0.01 <= hi and -1 < lo and hi < 1 else "no",
        note="SE = (offset_hi - offset_lo) / 3.92 (compass 95 % intervals); GSE16134 after the paired-route fix")


def regression():
    out = []
    for tag in ("p1", "p2"):
        f = OUT / f"regression_{tag}.csv"
        if f.exists():
            out.append(pd.read_csv(f).assign(source=f"port agent {tag}"))
    r = pd.DataFrame(ROWS)
    lead46 = r[r["item"] == "4.6"].compass  # the lead's pool (SE from 95 % intervals, 5 series) replaces the agent's
    for d in out:
        d.loc[d.row.astype(str) == "4.6", "expected"] = float(lead46.iloc[0]) if len(lead46) else np.nan
    gt = [("2.1 organ volumes", "GTEx v10 fast deaths (Hardy 1-2, time of death), >= 40 donors, brain excluded",
           "p_gtex.py organs: cs.compass(pb, donors, anchors='auto', sampling='around the clock')",
           "reading.csv S: sqrt(max/min) over the 25 A294 solid tissues", "2.48-3.88; Spearman with A294 S >= 0.90"),
          ("3.1 louder follow closer (human)", "as 2.1", "as 2.1", "Spearman reading own_amplitude vs coupling",
           ">= 0.595"),
          ("2.4 person volume", "as 2.1", "as 2.1", "shared.csv person_leverage", "0.765 +- 0.10, above both q95"),
          ("E1 timed", "GTEx fast vs ventilated post-mortem, 15 A164 tissues (A470 e_gtex.e1)",
           "p_gtex.py e1: groups, covariates age/male/ischaemic_h, times='tod'",
           "body.csv shared rhythm; body amplitude (timed) not determinable",
           "quieter, interval contains -0.625; timed row not determinable"),
          ("4.4 age", "GTEx all Hardy classes, old 60-70 vs young 21-49, 15 A164 tissues, stratum = cohort",
           "p_gtex.py age: groups, stratum, covariates male/hardy_class/ischaemic_h",
           "body.csv shared rhythm, exp(estimate / 2)", "not quieter or louder; interval contains 1.038")]
    for item, inp, call, readout, tol in gt:
        hit = r[(r["item"] == item) & (r.agrees == "yes")]
        if len(hit):
            out.append(pd.DataFrame([dict(row=item, inputs=inp, call=call, readout=readout,
                                          expected=hit.compass.iloc[0], tolerance=tol, source="lead (controlled "
                                          "access: test runs locally only)")]))
    pd.concat(out, ignore_index=True).to_csv(OUT / "regression_candidates.csv", index=False)


def main():
    friction()
    for f in (e1, e3, e6, c3, e5, e5_order, organs, age, agents):
        try:
            f()
        except FileNotFoundError as e:
            row(0, f.__name__, "missing input", "", np.nan, agrees="pending", note=str(e))
    pd.DataFrame(ROWS).to_csv(OUT / "report.csv", index=False)
    regression()
    print(pd.DataFrame(ROWS)[["part", "item", "readout", "old", "compass", "agrees"]].to_string())


if __name__ == "__main__":
    main()
