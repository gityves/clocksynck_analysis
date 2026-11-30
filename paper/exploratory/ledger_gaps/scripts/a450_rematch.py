"""A450 (registered 2026-11-30; ledger gap 1, step 2): do the chronic-disease and age verdicts hold once RIN (and, for age, T2D)
is balanced? Each design's own matching with a RIN caliper (|RIN_case - RIN_control| <= caliper; sample RIN of the tissue for the
per-tissue designs, donor-median RIN over the 12 A109 body tissues for A379-A381; age designs also exact T2D, unknown = own
class), then each design's own power stage and, separately, its own score stage on the rematched sets.

  --stage check   default-off path: counts and donor SMDs of every contrast recomputed with the caliper off against the
                  step-1 outputs (rin_balance_checks.csv, rin_balance.csv). No clock statistic.
  --stage power   --design balance : rematch every contrast at caliper 0.5 (0.25 where a donor-level |SMD| > 0.1 in a cohort),
                                     balance, cases kept -> output/a450/power_balance.csv, calipers.csv
                  --design a164 | a231 | a233 | a373 | a373out | a379 | a380 | a382 | all : each design's power stage on the
                                     rematched sets (needs calipers.csv) -> output/a450/raw/<design>/, power_<design>.csv
  --stage score   --check | --go; each design's registered score stage on the rematched sets -> output/a450/raw/<design>/ and
                  score_<design>.csv (original and rematched side by side, A450 decision rule). NOT RUN before the power
                  note is dated.

Contrast statistics of the rematched sets are computed only by --stage score. Controlled access: aggregates only.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/ledger_gaps/scripts/a450_rematch.py --stage power --design a233 --jobs 6
"""
from __future__ import annotations

import argparse
import contextlib
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import rin_balance as RB  # noqa: E402  (puts every design's scripts on the path)

ML, A164, C231, C233, a382, D379, D380 = RB.ML, RB.A164, RB.C231, RB.C233, RB.a382, RB.D379, RB.D380
EXP = RB.EXP
OUT = RB.OUT / "a450"
RAW = OUT / "raw"
CALS = (0.5, 0.25)
GATE = 0.1
COHORT = ("vent", "fast")
D_BOUND, OFF_BOUND, Q_MARGIN, BRAIN_DEATH = 0.15, 1.0, 0.21, 0.621

# contrast table: (design label, contrast) -> power designs that use it
CONTRASTS = ([("A164", c) for c in A164.PRIMARY] + [("A231_A373", "age"), ("A373_part3", "age")]
             + [("A233_A382" if c in C233.COLUMN else "A382", c) for c in a382.CONDITIONS]
             + [("A379_A380", c) for c in D379.CONDITIONS] + [("A381", "metabolic")])
RUNS = {"a164": [("A164", c) for c in A164.PRIMARY], "a231": [("A231_A373", "age")], "a373": [("A231_A373", "age")],
        "a373out": [("A373_part3", "age")], "a233": [("A233_A382", c) for c in C233.COLUMN],
        "a382": [("A233_A382" if c in C233.COLUMN else "A382", c) for c in a382.CONDITIONS],
        "a379": [("A379_A380", c) for c in D379.CONDITIONS],
        "a380": [("A379_A380", c) for c in D379.CONDITIONS] + [("A381", "metabolic")]}


def say(*a):
    print(time.strftime("%F %T"), *a, flush=True)


class Data:
    """Covariates and RIN, loaded once (controlled access: in memory only)."""

    def __init__(self):
        self.rin = RB.rin_table().to_dict()
        self.cohorts = ML.load_cohorts()
        q = pd.concat([q.assign(cohort=c) for c, (_, q, _) in self.cohorts.items()])
        self.q_all = q[~q.index.duplicated()]
        import _helpers as H  # noqa: E402  (A109 helpers; path set by a379)
        self.body = set(H.BODY)
        self.donor_rin = {d: float(np.nanmedian([self.rin.get((d, t), np.nan) for t in self.body]))
                          if any((d, t) in self.rin for t in self.body) else np.nan for d in self.q_all.index}
        self._qd = None


# ---- matched sets of one contrast at one caliper ------------------------------------------------------------------------------
def tissue_arms(plan):
    return RB.sets_to_arms(plan)


def rematch(D: Data, fam: str, name: str, cal: float | None):
    """{cohort: {tissue: (cases, controls)}} (donor ids), plus counts: sets per cohort, donors without RIN (cells or donors)."""
    byc, n_sets, controls = {}, {}, {}
    no_rin = dict(cases=0, controls=0)
    ctx = (contextlib.nullcontext() if cal is None
           else ML.rin_matching({"*": cal}, D.rin, t2d_exact=(name == "age")))
    if fam == "A164":
        ph = A164.K.protected()
        for c, (pb, q, don) in D.cohorts.items():
            qq = don[["hardy", "male", "ischaemic_h"]].join(ph[["age", "bmi", "t2d", "steroid"]]).dropna(subset=["age", "ischaemic_h"])
            td = {t: set(pb.donor[pb.compartment == t]) for t in A164.TISS}
            plan, m, _ = A164.plan_of(qq, td, name, 10, D.rin if cal is not None else None, cal)
            byc[c] = tissue_arms(plan)
            if cal is not None:
                no_rin["cases"] += int(sum(r.get("n_case_no_rin", 0) for r in m))
                no_rin["controls"] += int(sum(r.get("n_control_no_rin", 0) for r in m))
    elif fam in ("A231_A373", "A373_part3", "A233_A382", "A382"):
        design = C231.DESIGN if name == "age" else a382.design(name)
        prog = pd.read_csv(EXP / "A373_age_loudness/output/out_tissues.csv") if fam == "A373_part3" else None
        with ctx:
            for c, (pb, q, _) in D.cohorts.items():
                plan, m, _ = ML.make_plan(design, q, pb, c)
                arms = tissue_arms(plan)
                if prog is not None:
                    arms = {t: v for t, v in arms.items() if t in set(prog[prog.cohort == c].tissue)}
                byc[c] = arms
                if cal is not None:
                    no_rin["cases"] += int(sum(r.get("n_case_no_rin", 0) for r in m))
                    no_rin["controls"] += int(sum(r.get("n_control_no_rin", 0) for r in m))
    else:  # donor level, 12 A109 body tissues
        qd = donor_table(D)
        sets = []
        for coh in COHORT:
            qc = qd[qd.cohort == coh]
            if fam == "A381":
                cas = (qc.t2d == 1) | (qc.bmi >= 30)
                con = (qc.t2d == 0) & (qc.bmi >= 18.5) & (qc.bmi < 25)
                ratio = 3
            else:
                cas, con, ratio = D379.pools(qc, name)
            if cal is not None:
                no_rin["cases"] += int((cas & qc.rin.isna()).sum())
                no_rin["controls"] += int((con & qc.rin.isna()).sum())
            ss = ML.match_ratio(qc, cas, con, ratio=ratio, rin_caliper=cal)
            sets += [(coh, s) for s in ss]
        for coh in COHORT:
            cs_ = [s[0] for c, s in sets if c == coh]
            ks_ = [x for c, s in sets if c == coh for x in s[1:]]
            byc[coh] = {t: ([d for d in cs_ if (d, t) in D.rin], [d for d in ks_ if (d, t) in D.rin]) for t in sorted(D.body)}
            n_sets[coh] = len(cs_)
            controls[coh] = len(ks_)
    for c, ts in byc.items():
        n_sets.setdefault(c, sum(len(v[0]) for v in ts.values()))
    return dict(byc=byc, n_sets=n_sets, controls=controls, no_rin=no_rin)


def donor_table(D: Data):
    """Donor table of the A109 / donor-level designs (step-1 reconstruction of `a379.covariates`) with the donor-median RIN."""
    if D._qd is None:
        qa = D.q_all
        sub = pd.Series({d: {t for t in D.body if (d, t) in D.rin} for d in qa.index})
        donors = sorted(d for d, ts in sub.items() if len(ts) >= 2 and qa.hardy.get(d) in (0, 1, 2, 3, 4)
                        and RB.gtex_has_tod(D.cohorts, d))
        D._qd = qa.reindex(donors).assign(rin=[D.donor_rin[d] for d in donors])
    qd = D._qd
    return qd


def n_total(r):
    return int(sum(r["n_sets"].values()))


# ---- balance ---------------------------------------------------------------------------------------------------------------
def balance_of(D: Data, fam, name, r):
    variables = ("rin", "t2d") if name == "age" else ("rin",)
    rows = []
    RB.add(rows, fam, name, r["byc"], D.rin, D.q_all, variables)
    return pd.DataFrame(rows)


def cell_smd(D: Data, tsets: dict, var: str) -> float:
    """SMD over the matched samples (every case-tissue and control-tissue cell once), not over distinct donors: the donor-level
    SMD counts a donor once however many tissues it is matched in, which dilutes exact-matched binary labels (T2D)."""
    f = (lambda d, t: D.rin.get((d, t), np.nan)) if var == "rin" else (lambda d, t: D.q_all.t2d.get(d, np.nan))
    a = [f(d, t) for t, (c, k) in tsets.items() for d in c]
    b = [f(d, t) for t, (c, k) in tsets.items() for d in k]
    return RB.smd(a, b)


def gate_of(bal: pd.DataFrame, cohorts_expected, cell: dict | None = None):
    """True if every expected cohort is present and its |SMD| of every variable is <= 0.1: donor-level SMD (the registered gate,
    used for the caliper fallback as run) or, with `cell` ({(cohort, variable): cell SMD}), the matched-cell SMD (A450 amendment)."""
    d = bal[(bal.level == "donor") & bal.cohort.isin(COHORT)]
    if set(d.cohort) != set(cohorts_expected):
        return False
    if cell is not None:
        return bool(all(abs(cell[(c, v)]) <= GATE for c, v in zip(d.cohort, d.variable)))
    return bool((d.smd.abs() <= GATE).all())


def cell_label(max_abs_cell: float, ok: bool) -> str:
    """Contrast label under the cell-level gate: "" (balanced), "borderline" (0.1 < max |cell SMD| <= 0.12), else not balanced."""
    return "" if ok else ("borderline" if max_abs_cell <= 0.12 else "RIN not balanced")


def stage_balance(D: Data):
    OUT.mkdir(parents=True, exist_ok=True)
    out, cal_rows = [], []
    for fam, name in CONTRASTS:
        orig = rematch(D, fam, name, None)
        say(f"{fam} {name}: original", orig["n_sets"])
        att = {}
        for cal in CALS:
            r = rematch(D, fam, name, cal)
            bal = balance_of(D, fam, name, r)
            exp = [c for c in COHORT if orig["byc"].get(c)]
            cells = {(c, v): cell_smd(D, r["byc"][c], v) for c in exp if c in r["byc"] for v in set(bal.variable)}
            ok_d = gate_of(bal, exp)  # donor-level gate: drives the caliper fallback as run (calipers kept)
            att[cal] = (r, bal, ok_d, gate_of(bal, exp, cells) if len(cells) == len(set(bal.variable)) * len(exp) else False, cells)
            say(f"  caliper {cal}: kept {r['n_sets']}, donor gate {ok_d}, cell gate {att[cal][3]}")
            if ok_d:
                break
        final = list(att)[-1]
        for cal, (r, bal, ok, okc, cells) in att.items():
            piv = bal[bal.level == "donor"].set_index(["cohort", "variable"])
            for coh in list(COHORT) + ["pooled"]:
                for var in sorted(set(bal.variable)):
                    if (coh, var) not in piv.index:
                        continue
                    t = bal[(bal.level == "tissue") & (bal.cohort == coh) & (bal.variable == var)]
                    nk = r["n_sets"].get(coh, sum(r["n_sets"].values()) if coh == "pooled" else 0)
                    no = orig["n_sets"].get(coh, sum(orig["n_sets"].values()) if coh == "pooled" else np.nan)
                    ts = RB.pool(r["byc"]) if coh == "pooled" else r["byc"][coh]
                    out.append(dict(design=fam, contrast=name, cohort=coh, caliper=cal, final=bool(cal == final),
                                    variable=var, donor_smd=piv.loc[(coh, var), "smd"], cell_smd=cell_smd(D, ts, var),
                                    donor_abs_smd_le_0p1=bool(abs(piv.loc[(coh, var), "smd"]) <= GATE),
                                    tissue_median_abs_smd=float(t.median_abs_smd.iloc[0]) if len(t) else np.nan,
                                    tissue_max_abs_smd=float(t.max_abs_smd.iloc[0]) if len(t) else np.nan,
                                    n_tissues=int(piv.loc[(coh, var), "n_tissues"]), n_case_donors=int(piv.loc[(coh, var), "n_case"]),
                                    n_control_donors=int(piv.loc[(coh, var), "n_control"]),
                                    case_sets_original=no, case_sets_kept=nk,
                                    kept_fraction=nk / no if no else np.nan, flag_lt_50pct=bool(no and nk / no < 0.5),
                                    n_cases_no_rin=r["no_rin"]["cases"], n_controls_no_rin=r["no_rin"]["controls"],
                                    contrast_gate_pass_donor=ok, contrast_gate_pass_cell=okc))
        r, bal, ok, okc, cells = att[final]
        mx = max(abs(v) for v in cells.values()) if cells else np.nan
        cal_rows.append(dict(design=fam, contrast=name, caliper=final, gate_pass=okc, gate_pass_donor=ok,
                             max_abs_cell_smd=mx, label=cell_label(mx, okc),
                             kept_fraction=n_total(r) / n_total(orig) if n_total(orig) else np.nan))
    tab = pd.DataFrame(out)
    tab.to_csv(OUT / "power_balance.csv", index=False)
    pd.DataFrame(cal_rows).to_csv(OUT / "calipers.csv", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 500)
    say("calipers\n" + pd.DataFrame(cal_rows).round(3).to_string(index=False))
    say("balance (final caliper)\n" + tab[tab.final].round(3).to_string(index=False))


def stage_check(D: Data):
    """Default-off path against step 1: counts of rin_balance_checks.csv and donor SMDs of rin_balance.csv."""
    stored = pd.read_csv(RB.OUT / "rin_balance_checks.csv").set_index("check").recomputed
    st_bal = pd.read_csv(RB.OUT / "rin_balance.csv")
    rows, diffs = [], []
    for fam, name in CONTRASTS:
        r = rematch(D, fam, name, None)
        if fam == "A379_A380":
            rows.append((f"A379 {name} sets", sum(r["n_sets"].values()), stored.get(f"A379 {name} sets")))
            rows.append((f"A379 {name} controls", sum(r["controls"].values()), stored.get(f"A379 {name} controls")))
        elif fam != "A381":  # A381 has no step-1 count check (SMDs only)
            tag = {"A164": f"A164 {name}", "A231_A373": "A231 age", "A373_part3": "A373.3 age"}.get(fam, f"A382 {name}")
            rows += [(f"{tag} {c}", n, stored.get(f"{tag} {c}")) for c, n in r["n_sets"].items()]
            if fam == "A233_A382":
                rows += [(f"A233 {name} {c}", n, stored.get(f"A233 {name} {c}")) for c, n in r["n_sets"].items()]
        bal = balance_of(D, fam, name, r)
        d0 = st_bal[(st_bal.design == fam) & (st_bal.contrast == name) & (st_bal.level == "donor")]
        m = bal[bal.level == "donor"].merge(d0, on=["cohort", "variable", "level"], suffixes=("", "_s1"))
        diffs.append(dict(design=fam, contrast=name, n_rows=len(m), n_rows_step1=len(d0),
                          max_abs_diff_donor_smd=float((m.smd - m.smd_s1).abs().max())))
    chk = pd.DataFrame(rows, columns=["check", "recomputed_now", "stored"]).drop_duplicates()
    chk["match"] = chk.recomputed_now == chk.stored
    OUT.mkdir(parents=True, exist_ok=True)
    chk.to_csv(OUT / "check_default_off_counts.csv", index=False)
    pd.DataFrame(diffs).to_csv(OUT / "check_default_off_smd.csv", index=False)
    pd.set_option("display.width", 200, "display.max_rows", 500)
    say("counts\n" + chk.to_string(index=False))
    say("all counts match:", bool(chk.match.all()), "| checks without a stored value:", int(chk.stored.isna().sum()))
    say("donor SMD vs step 1\n" + pd.DataFrame(diffs).to_string(index=False))


# ---- running a design's own stage on the rematched sets ----------------------------------------------------------------------------
def calipers_of(design_run: str) -> dict:
    t = pd.read_csv(OUT / "calipers.csv")
    keep = {(f, c) for f, c in RUNS[design_run]}
    t = t[[(f, c) in keep for f, c in zip(t.design, t.contrast)]]
    return dict(zip(t.contrast, t.caliper))


def limit_threads_cap(mods, n):
    """The designs call `limit_threads(4)` themselves; cap it at `n` (budget of this task: 6 workers)."""
    for m in mods:
        orig = m.limit_threads
        m.limit_threads = lambda k, _o=orig: _o(min(k, n))


# ---- code check on scrambled clock genes (score stage, no real value) -----------------------------------------------------------
CHECK_SIZES = dict(n_perm=20, n_boot=10, n_pseudo=3, a373_boot=20, a379_draws=4, a379_perm=50, a379_comp=10, a380_boot=20,
                   a380_draw=20, a380_perm=50, a380_comp=10, a382_boot=20)
POWER_FILES = {"a373": ("power.csv", "companions.csv", "null.csv"), "a373out": ("out_power.csv", "out_companions.csv", "out_null.csv"),
               "a382": ("power.csv", "companions.csv", "null.csv")}


def install_scramble():
    """Every clock gene (the 14 of `clocksync.gtex()`) permuted across rows within tissue, independently per gene, in every
    table loaded through `common.gtex.load` and in the A109 `Tissues` rows (A379 / A380): same depth, no clock signal."""
    import zlib
    import _helpers as H
    from common import gtex
    clock = set(RB.ML.cs.gtex().genes)
    orig_load, orig_init = gtex.load, H.Tissues.__init__

    def perm(v, key):
        return np.random.default_rng(zlib.crc32(key.encode())).permutation(v)

    def load(*a, **k):
        pb, don = orig_load(*a, **k)
        groups = pb.groupby("compartment").indices
        for j, c in enumerate(list(pb.columns)):
            if c in clock:
                v = pb.iloc[:, j].to_numpy().copy()
                for t, idx in groups.items():
                    v[idx] = perm(v[idx], f"{t}|{c}|{len(idx)}")
                pb.isetitem(j, v)
        return pb, don

    def init(self, *a, **k):
        orig_init(self, *a, **k)
        for t, x in self.rows.items():
            for c in x.columns:
                if c in clock:
                    x[c] = perm(x[c].to_numpy(), f"{t}|{c}|{len(x)}")

    gtex.load, H.Tissues.__init__ = load, init


def run_design(D: Data | None, design: str, stage: str, jobs: int, check: bool = False):
    cal = calipers_of(design)
    raw = RAW / (design + "_check" if check else design)
    raw.mkdir(parents=True, exist_ok=True)
    say(f"{design} {stage}{' CHECK (scrambled clock genes)' if check else ''}: calipers {cal} -> {raw}")
    rin = D.rin if D else RB.rin_table().to_dict()
    argv_stage = ["--stage", stage]
    CS = CHECK_SIZES
    if check:
        install_scramble()
        for f in POWER_FILES.get(design, ()):
            (raw / f).write_bytes((RAW / design / f).read_bytes())  # the real power-stage nulls / companions are read, not recomputed
    if design == "a164":
        A164.RIN = rin
        A164.main(["--stage", "power" if stage == "power" else "all", "--jobs", str(jobs),
                   "--rin-calipers", ",".join(f"{k}={v}" for k, v in cal.items()), "--out-dir", str(raw)]
                  + (["--n-perm", str(CS["n_perm"]), "--n-boot", str(CS["n_boot"])] if check else []))
        return
    if design in ("a231", "a233"):
        mod = C231 if design == "a231" else C233
        mod.OUT = raw
        with ML.rin_matching(cal, rin, t2d_exact=(design == "a231")):
            mod.main(argv_stage + ["--jobs", str(jobs)] + (["--n-perm", str(CS["n_perm"]), "--n-boot", str(CS["n_boot"]),
                                                           "--n-pseudo", str(CS["n_pseudo"])] if check else []))
        return
    sys.argv = ["x"] + argv_stage
    if design in ("a373", "a373out"):
        import a373_age_loudness as P
        import a373_outputs as O
        P.OUT = O.OUT = raw
        if check:
            P.N_BOOT = O.N_BOOT = CS["a373_boot"]
        limit_threads_cap([P, O], jobs)
        with ML.rin_matching(cal, rin, t2d_exact=True):
            (P if design == "a373" else O).main()
    elif design == "a382":
        a382.OUT = raw
        if check:
            a382.N_BOOT = CS["a382_boot"]
        limit_threads_cap([a382], jobs)
        with ML.rin_matching(cal, rin):
            a382.main()
    else:  # a379 / a380: donor level, wrappers pass the caliper of each condition
        Dd = D or Data()
        orig_cov = D379.covariates
        cals = dict(cal)

        def covariates(T):
            q = orig_cov(T)
            return q.assign(rin=[Dd.donor_rin.get(d, np.nan) for d in q.index])

        def matched_sets(q, T, c):
            pos = {d: i for i, d in enumerate(T.donors)}
            sets = []
            for coh in COHORT:
                qc = q[q.cohort == coh]
                cas, con, ratio = D379.pools(qc, c)
                sets += [[pos[d] for d in s] for s in ML.match_ratio(qc, cas, con, ratio=ratio, rin_caliper=cals[c])]
            return sets

        def metabolic_sets(q, T):
            pos = {d: i for i, d in enumerate(T.donors)}
            sets = []
            for coh in COHORT:
                qc = q[q.cohort == coh]
                cas = (qc.t2d == 1) | (qc.bmi >= 30)
                con = (qc.t2d == 0) & (qc.bmi >= 18.5) & (qc.bmi < 25)
                sets += [[pos[d] for d in s] for s in ML.match_ratio(qc, cas, con, ratio=3, rin_caliper=cals["metabolic"])]
            return sets

        D379.covariates, D379.matched_sets = covariates, matched_sets
        if design == "a379":
            D379.OUT = raw
            if check:
                D379.N_DRAWS, D379.N_PERM, D379.N_COMP, D379.N_NOISE = CS["a379_draws"], CS["a379_perm"], CS["a379_comp"], 20
            limit_threads_cap([D379], jobs)
            D379.main()
        else:
            D380.metabolic_sets, D380.OUT = metabolic_sets, raw
            if check:
                D380.N_BOOT, D380.N_DRAW, D380.N_PERM, D380.N_COMP = CS["a380_boot"], CS["a380_draw"], CS["a380_perm"], CS["a380_comp"]
            limit_threads_cap([D380], jobs)
            D380.main()


# ---- collecting power outputs (original beside rematched) -----------------------------------------------------------------------
def side(rem: pd.DataFrame, orig: pd.DataFrame, keys: list, cols: list) -> pd.DataFrame:
    o = orig[keys + [c for c in cols if c in orig.columns]].rename(columns={c: f"{c}_original" for c in cols})
    return rem.merge(o, on=keys, how="left")


def collect_power(design: str):
    raw = RAW / design
    cal = calipers_of(design)
    pw = lambda p: pd.read_csv(p)  # noqa: E731
    if design == "a164":
        t = side(pw(raw / "a164_power.csv"), pw(EXP / "A164_gtex_metabolic_matched/output/a164_power.csv"),
                 ["design", "statistic", "set"], ["boot_se", "null_sd", "mde_80", "expected_halfwidth_90", "powered"])
        t["rin_caliper"] = t.design.map(cal)
        m = pw(raw / "a164_matching.csv")
        t = t.merge(m[(m.design.isin(A164.PRIMARY)) & m.eligible].groupby("design").n_matched_cases.sum().rename("case_sets_rematched"),
                    left_on="design", right_index=True, how="left")
    elif design in ("a231", "a233"):
        o = EXP / ("A231_age_coupling" if design == "a231" else "A233_chronic_conditions") / "output/power.csv"
        t = side(pw(raw / "power.csv"), pw(o), ["design", "selection", "readout", "set"],
                 ["n_sets", "null_sd", "mde_80", "powered_vs_bound", "q_null_q95"])
        t["rin_caliper"] = t.design.map(cal)
    elif design in ("a373", "a373out"):
        f, fo = ("power.csv", "power.csv") if design == "a373" else ("out_power.csv", "out_power.csv")
        r = pd.read_csv(raw / f, index_col=0)["value"]
        o = pd.read_csv(EXP / "A373_age_loudness/output" / fo, index_col=0)["value"]
        t = pd.DataFrame(dict(metric=r.index, rematched=r.values)).merge(
            pd.DataFrame(dict(metric=o.index, original=o.values)), on="metric", how="left")
        t.insert(0, "rin_caliper", cal["age"])
    elif design == "a379":
        t = side(pw(raw / "power.csv"), pw(EXP / "A379_disease_arrangement/output/power.csv"), ["condition"],
                 ["sets", "pairs", "null_sd", "mde", "decidable_h2"])
        t["rin_caliper"] = t.condition.map(cal)
    elif design == "a380":
        t = side(pw(raw / "power.csv"), pw(EXP / "A380_disease_hours/output/power.csv"), ["design"],
                 ["sets", "pairs", "detection_upper_h", "null_sd", "null_q05"])
        t["rin_caliper"] = t.design.map(lambda d: cal.get(d.split(" ")[0], np.nan))
    else:  # a382
        t = side(pw(raw / "power.csv"), pw(EXP / "A382_disease_loudness/output/power.csv"), ["condition"],
                 ["tissues", "cases_median", "label_null_sd", "expected_half_width", "gate_H382_2", "matched_q05",
                  "responsive_q05"])
        t["rin_caliper"] = t.condition.map(cal)
    t.insert(0, "run", design)
    t.to_csv(OUT / f"power_{design}.csv", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 300, "display.max_columns", 40)
    say(f"power_{design}.csv\n" + t.round(4).to_string(index=False))


# ---- score comparison (NOT RUN before the power note is dated) -----------------------------------------------------------------------
def equiv_decision(orig_pass, est, lo, hi, margin):
    """A450 rule for equivalence / bound criteria."""
    if lo > -margin and hi < margin:
        return "stands" if orig_pass else "changes (criterion now met)"
    if abs(est) < margin:
        return "not decidable at the rematched n"
    return "changes (point estimate outside the margin)" if orig_pass else "stands (not shown)"


def detect_decision(orig_pass, rem_pass):
    if bool(orig_pass) == bool(rem_pass):
        return "stands (PASS)" if rem_pass else "stands (no PASS)"
    return "changes (rematched PASS, original failed)" if rem_pass else "changes (rematched no PASS, original PASS)"


def collect_score(design: str, check: bool = False):
    raw, rows = RAW / (design + "_check" if check else design), []
    O = lambda *p: pd.read_csv(EXP.joinpath(*p))  # noqa: E731
    R = lambda p: pd.read_csv(raw / p)  # noqa: E731
    cal = calipers_of(design)
    if design == "a164":
        o, r = O("A164_gtex_metabolic_matched/output/a164_tests_hypotheses.csv"), R("a164_tests_hypotheses.csv")
        for h in ("H164.1", "H164.2"):
            a, b = o[o.hypothesis == h].iloc[0], r[r.hypothesis == h].iloc[0]
            oo = a.equivalence == "equivalent"
            rows.append(dict(hypothesis=h, contrast=a.design, rin_caliper=cal[a.design], est_original=a.D, lo_original=a.lo90,
                             hi_original=a.hi90, verdict_original=a.equivalence, est_rematched=b.D, lo_rematched=b.lo90,
                             hi_rematched=b.hi90, powered_rematched=b.powered, margin=D_BOUND,
                             decision=equiv_decision(oo, b.D, b.lo90, b.hi90, D_BOUND) if b.powered else "not decidable (MDE above margin)"))
    elif design == "a231":
        o, r = O("A231_age_coupling/output/score_tests.csv").set_index("hypothesis"), R("score_tests.csv").set_index("hypothesis")
        a, b = o.loc["H231.1"], r.loc["H231.1"]
        rows.append(dict(hypothesis="H231.1", contrast="age", rin_caliper=cal["age"], est_original=a.estimate, lo_original=a.lo90,
                         hi_original=a.hi90, verdict_original=a.verdict, est_rematched=b.estimate, lo_rematched=b.lo90,
                         hi_rematched=b.hi90, powered_rematched=b.mde_80 <= D_BOUND, margin=D_BOUND,
                         decision=equiv_decision(str(a.verdict).startswith("pass"), b.estimate, b.lo90, b.hi90, D_BOUND)
                         if b.mde_80 <= D_BOUND else "not decidable (MDE above margin)"))
        for h, rule in (("H231.2", lambda x: x.p_holm < 0.05 and bool(x.clock_specific)),
                        ("H231.3", lambda x: x.p_holm < 0.05 and bool(x.clock_specific))):
            a, b = o.loc[h], r.loc[h]
            rows.append(dict(hypothesis=h, contrast="age", rin_caliper=cal["age"], est_original=a.estimate, est_rematched=b.estimate,
                             p_holm_original=a.p_holm, p_holm_rematched=b.p_holm, pass_original=rule(a), pass_rematched=rule(b),
                             decision=detect_decision(rule(a), rule(b))))
    elif design == "a233":
        o, r = O("A233_chronic_conditions/output/score_tests.csv").set_index("condition"), R("score_tests.csv").set_index("condition")
        for c in r.index:
            a, b = o.loc[c], r.loc[c]
            rows.append(dict(hypothesis="H233.c.1", contrast=c, rin_caliper=cal[c], est_original=a.bodywide_d_star,
                             lo_original=a.bodywide_lo90, hi_original=a.bodywide_hi90, verdict_original=a.H233_1,
                             est_rematched=b.bodywide_d_star, lo_rematched=b.bodywide_lo90, hi_rematched=b.bodywide_hi90,
                             powered_rematched=b.bodywide_mde_80 <= D_BOUND, margin=D_BOUND,
                             decision=equiv_decision(a.H233_1 == "equivalent", b.bodywide_d_star, b.bodywide_lo90, b.bodywide_hi90, D_BOUND)
                             if b.bodywide_mde_80 <= D_BOUND else "not decidable (MDE above margin)"))
            rule2 = lambda x: x.Q_p_holm < 0.05 and bool(x.Q_clock_specific)  # noqa: E731
            rows.append(dict(hypothesis="H233.c.2", contrast=c, rin_caliper=cal[c], est_original=a.Q, est_rematched=b.Q,
                             p_holm_original=a.Q_p_holm, p_holm_rematched=b.Q_p_holm, pass_original=rule2(a),
                             pass_rematched=rule2(b), decision=detect_decision(rule2(a), rule2(b))))
            if "module_d_star" in r.columns and pd.notna(b.get("module_d_star")):
                rd = lambda x: x.module_d_star_p_holm < 0.05  # noqa: E731
                ro = lambda x: x.module_offset_p_holm < 0.05 and bool(x.offset_clock_specific)  # noqa: E731
                rows.append(dict(hypothesis="H233.c.3 module d*", contrast=c, rin_caliper=cal[c], est_original=a.module_d_star,
                                 est_rematched=b.module_d_star, p_holm_original=a.module_d_star_p_holm,
                                 p_holm_rematched=b.module_d_star_p_holm, pass_original=rd(a), pass_rematched=rd(b),
                                 decision=detect_decision(rd(a), rd(b))))
                rows.append(dict(hypothesis="H233.c.3 module offset", contrast=c, rin_caliper=cal[c], est_original=a.module_offset_h,
                                 est_rematched=b.module_offset_h, p_holm_original=a.module_offset_p_holm,
                                 p_holm_rematched=b.module_offset_p_holm, pass_original=ro(a), pass_rematched=ro(b),
                                 decision=detect_decision(ro(a), ro(b))))
    elif design == "a373":
        o, r = O("A373_age_loudness/output/tests.csv"), R("tests.csv")
        for gs in r.gene_set:
            a, b = o[o.gene_set == gs].iloc[0], r[r.gene_set == gs].iloc[0]
            oe = bool(a.lo90 > -Q_MARGIN and a.hi90 < Q_MARGIN) if gs == "14 genes" else np.nan
            rows.append(dict(hypothesis="H373.2 (Q within +-0.21 = amplitude +-10 %)", gene_set=gs, contrast="age",
                             rin_caliper=cal["age"], est_original=a.Q, lo_original=a.lo90, hi_original=a.hi90,
                             amp_ratio_original=a.amp_ratio, est_rematched=b.Q, lo_rematched=b.lo90, hi_rematched=b.hi90,
                             amp_ratio_rematched=b.amp_ratio, margin=Q_MARGIN,
                             decision=equiv_decision(oe, b.Q, b.lo90, b.hi90, Q_MARGIN)
                             if gs == "14 genes" and bool(b.get("H373.2_decidable", True)) else "descriptive / not decidable"))
            if gs == "14 genes":
                rows.append(dict(hypothesis="H373.1", gene_set=gs, contrast="age", rin_caliper=cal["age"], est_original=a.Q,
                                 est_rematched=b.Q, pass_original=bool(a["H373.1"]), pass_rematched=bool(b["H373.1"]),
                                 decision=detect_decision(a["H373.1"], b["H373.1"])))
    elif design == "a373out":
        a, b = O("A373_age_loudness/output/out_tests.csv").iloc[0], R("out_tests.csv").iloc[0]
        rows.append(dict(hypothesis="H373.3 equivalence", contrast="age (part 3)", rin_caliper=cal["age"], est_original=a.Q_out,
                         lo_original=a.lo90, hi_original=a.hi90, est_rematched=b.Q_out, lo_rematched=b.lo90, hi_rematched=b.hi90,
                         margin=Q_MARGIN, decision=equiv_decision(a.equivalence, b.Q_out, b.lo90, b.hi90, Q_MARGIN)
                         if b.equivalence_decidable else "not decidable (power gate)"))
        rows.append(dict(hypothesis="H373.3 effect", contrast="age (part 3)", rin_caliper=cal["age"], est_original=a.Q_out,
                         est_rematched=b.Q_out, pass_original=bool(a.effect), pass_rematched=bool(b.effect),
                         decision=detect_decision(a.effect, b.effect)))
    elif design == "a379":
        o, r = O("A379_disease_arrangement/output/tests.csv").set_index("condition"), R("tests.csv").set_index("condition")
        for c in r.index:
            a, b = o.loc[c], r.loc[c]
            rows.append(dict(hypothesis="H379.1", contrast=c, rin_caliper=cal[c], est_original=a.D_rho, est_rematched=b.D_rho,
                             p_holm_original=a.p_holm, p_holm_rematched=b.p_holm, pass_original=bool(a.H379_1),
                             pass_rematched=bool(b.H379_1), decision=detect_decision(a.H379_1, b.H379_1)))
            rows.append(dict(hypothesis="H379.2 (upper 90 % < 0.621)", contrast=c, rin_caliper=cal[c], est_original=a.D_rho,
                             hi_original=a.upper_90, est_rematched=b.D_rho, hi_rematched=b.upper_90, margin=BRAIN_DEATH,
                             pass_original=bool(a.H379_2), pass_rematched=bool(b.H379_2),
                             decision=("stands" if a.H379_2 else "changes (criterion now met)") if b.H379_2 else
                             ("not decidable at the rematched n" if b.D_rho < BRAIN_DEATH else
                              ("changes (point estimate outside the bound)" if a.H379_2 else "stands (not shown)"))))
    elif design == "a380":
        o, r = O("A380_disease_hours/output/intervals.csv").set_index("design"), R("intervals.csv").set_index("design")
        for c in r.index:
            a, b = o.loc[c], r.loc[c]
            row = dict(hypothesis="A380 upper bound (h)" if not c.startswith("metabolic") else "A381 / A380", contrast=c,
                       rin_caliper=cal.get(c if not c.startswith("metabolic") else "metabolic"), est_original=a.rho_obs,
                       lo_original=a.lower_h, hi_original=a.upper_h, est_rematched=b.rho_obs, lo_rematched=b.lower_h,
                       hi_rematched=b.upper_h, decision="claim takes the rematched bound")
            if c.startswith("metabolic"):
                row.update(pass_original=bool(a.H381_1), pass_rematched=bool(b.H381_1),
                           decision=detect_decision(a.H381_1, b.H381_1) + "; bound: rematched")
            rows.append(row)
    else:  # a382
        o, r = O("A382_disease_loudness/output/tests.csv").set_index("condition"), R("tests.csv").set_index("condition")
        for c in r.index:
            a, b = o.loc[c], r.loc[c]
            rows.append(dict(hypothesis="H382.2 (Q within +-0.21)", contrast=c, rin_caliper=cal[c], est_original=a.Q, lo_original=a.lo90,
                             hi_original=a.hi90, amp_ratio_original=a.amp_ratio, est_rematched=b.Q, lo_rematched=b.lo90,
                             hi_rematched=b.hi90, amp_ratio_rematched=b.amp_ratio, margin=Q_MARGIN,
                             decision=equiv_decision(bool(a.H382_2), b.Q, b.lo90, b.hi90, Q_MARGIN) if b.decidable_H382_2
                             else "not decidable (power gate)"))
            rows.append(dict(hypothesis="H382.1", contrast=c, rin_caliper=cal[c], est_original=a.Q, est_rematched=b.Q,
                             p_holm_original=a.p_holm, p_holm_rematched=b.p_holm, pass_original=bool(a.H382_1),
                             pass_rematched=bool(b.H382_1), decision=detect_decision(a.H382_1, b.H382_1)))
    t = pd.DataFrame(rows)
    t.insert(0, "run", design)
    if check:  # scrambled clock genes: only the shape of the table is a result
        t.insert(1, "CHECK", "scrambled clock genes, reduced sizes: no real value")
        (OUT / "score_check").mkdir(exist_ok=True)
        t.to_csv(OUT / "score_check" / f"score_{design}.csv", index=False)
        say(f"score_check/score_{design}.csv: {len(t)} rows, columns ok; decisions {dict(t.decision.value_counts())}")
        return
    t.to_csv(OUT / f"score_{design}.csv", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 300, "display.max_columns", 40)
    say(f"score_{design}.csv\n" + t.round(4).to_string(index=False))


def main():
    warnings.simplefilter("ignore")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=("check", "power", "score"), required=True)
    ap.add_argument("--design", default="all", help="balance | a164 | a231 | a233 | a373 | a373out | a379 | a380 | a382 | all")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true", help="score stage: code check on scrambled clock genes (reduced sizes, *_check)")
    ap.add_argument("--go", action="store_true", help="score stage: the one registered scoring run (real values)")
    a = ap.parse_args()
    if a.stage == "score" and not (a.check or a.go):
        ap.error("--stage score needs --check (scrambled code check) or --go (the registered scoring run)")
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.stage == "check":
        stage_check(Data())
    elif a.stage == "power" and a.design == "balance":
        stage_balance(Data())
    else:
        designs = list(RUNS) if a.design == "all" else [a.design]
        for d in designs:
            run_design(None, d, a.stage, a.jobs, check=a.check)
            collect_power(d) if a.stage == "power" else collect_score(d, check=a.check)
    say(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
