"""A545 (registered 2026-12-21, on seen data): in fast deaths, do chronic diseases lower the clock amplitude across the body
while organs stay in step?

A382 statistic on the A450 RIN-rematched A382 designs, GTEx fast cohort only. Variants of the donor pools (applied before
matching):
  main        ventilated fast-death donors (DTHVNT = 1) removed from both pools (primary)
  no_steroid  main, and long-term steroid users (MHSTRDLT = 1) removed (H545.4: COPD; other conditions descriptive)
  pure        main, cases with none of the other six conditions recorded (descriptive)
  with_vent   no removal (the note-E design, descriptive)
Per cell L_t = log(W_case / W_control); Q = median over cells; timed amplitude T (clock state regressed on recorded time of
death, both rotation senses); organ heterogeneity H; share of cells below 0. Label null 1000 (seeds [545, variant,
condition]) shared by every readout; matched-set bootstrap 1000; companions (200 expression-matched, 200 responsive, A373
seeds) on the main design.

Stages:
  power  matching counts and label-null SDs of Q and T per variant and condition; no observed contrast.
  score  every readout, H545.1-4.

    RUN_CAP_GB=40 paper/common/run.sh paper/exploratory/A545_bodywide_dampening/scripts/a545.py --stage power | score
Outputs (`../output/<stage>/`): power.csv, matching.csv | tests.csv, cells.csv, companions.csv. Aggregates only (cells pool
>= 10 matched sets; no per-donor value, time or phase is written).
"""
import argparse
import dataclasses
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "ledger_gaps/scripts"))
sys.path.insert(0, str(EXP / "A382_disease_loudness/scripts"))
import rin_balance as RB  # noqa: E402
import a382  # noqa: E402
import a373_age_loudness as L3  # noqa: E402
from a373_age_loudness import WF, ML, Cohort  # noqa: E402
from clocksync._core.controls import GC_TARGETS  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from common import gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
VARIANTS = ("main", "no_steroid", "pure", "with_vent")
N_PERM, N_BOOT, N_SETS, SEED = 1000, 1000, 200, 545
MIN_CELLS, MIN_TIMED = 10, 8
W_ = 2 * np.pi / 24
GATE_Q, GATE_COPD = 0.25, 0.40
CORE = ("ARNTL", "CLOCK", "NPAS2", "NR1D1", "NR1D2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "DBP", "TEF")


# ---- designs ---------------------------------------------------------------------------------------------------------------
def flags():
    ph = gtex.phenotypes(["DTHVNT", "MHSTRDLT"])
    return set(ph.index[ph.DTHVNT == 1].astype(str)), set(ph.index[ph.MHSTRDLT == 1].astype(str))


def other_conditions(q, c):
    """Donors with any of the other six conditions recorded (obesity: BMI >= 30)."""
    cols = {"t2d": q.t2d == 1, "obese": q.bmi >= 30, "htn": q.htn == 1, "ihd": q.ihd == 1, "copd": q.copd == 1,
            "depression": q.depression == 1, "smoking": q.smoking == 1}
    return pd.concat([v for k, v in cols.items() if k != c], axis=1).any(axis=1)


def design(c, variant, vent, ster):
    d = a382.design(c)
    if variant == "with_vent":
        return d

    def pools(q, base=d.pools):
        cas, con = base(q)
        ids = q.index.astype(str)
        drop = ids.isin(vent) | (ids.isin(ster) if variant == "no_steroid" else False)
        cas, con = cas & ~drop, con & ~drop
        if variant == "pure":
            cas = cas & ~other_conditions(q, c)
        return cas, con
    return dataclasses.replace(d, pools=pools)


def setup():
    warnings.simplefilter("ignore")
    ML.COH = {"fast": ML.COH["fast"]}
    cohorts = ML.load_cohorts()
    pb0, q, don = cohorts["fast"]
    vent, ster = flags()
    plans, mrows = {}, []
    with ML.rin_matching(calipers(), RB.rin_table().to_dict()):
        for v in VARIANTS:
            for c in a382.CONDITIONS:
                plan, m, _ = ML.make_plan(design(c, v, vent, ster), q, pb0, "fast")
                plans[(v, c)] = plan
                mrows += [dict(r, variant=v) for r in m]
    tissues = sorted({t for p in plans.values() for t in p})
    pb, _ = gtex.load(tissues=tissues, hardy=ML.COH["fast"], genes="all", depth="library_size", require_tod=True)
    genes = [g for g in pb.columns if g not in ("donor", "compartment", "depth")]
    x = pb[genes].to_numpy(np.float32)
    lm = pd.Series(np.log((x / pb.depth.to_numpy(float)[:, None]).mean(0) + 1e-12), index=genes)[x.mean(0) >= 1]
    lm = lm[~lm.index.duplicated()]
    del x
    sets = {kind: pseudo_waveforms(lm, N_SETS, np.random.default_rng([373, tag]), WF, kind=kind)
            for kind, tag in (("matched", 1), ("responsive", 2))}
    keep = sorted({g for ws in sets.values() for w in ws for g in w.genes} | set(WF.genes)
                  | {g for g in GC_TARGETS if g in pb.columns})
    co = Cohort(pb[["donor", "compartment", "depth"] + keep].reset_index(drop=True))
    del pb
    L3.say("genome loaded")
    tod_of = don.tod.astype(float)
    tod_of.index = tod_of.index.astype(str)
    tod = {}
    for t, pos in co.pos.items():
        ids = [None] * len(pos)
        for d_, k in pos.items():
            ids[k] = d_
        tod[t] = tod_of.reindex(ids).to_numpy(float)
    designs = {}
    for key, plan in plans.items():
        arms = {}
        for t, ss in plan.items():
            pos = co.pos.get(t, {})
            rows = [[pos[str(d_)] for d_ in s if str(d_) in pos] for s in ss if str(s[0]) in pos]
            rows = [r for r in rows if len(r) >= 2]
            if len(rows) >= 10:
                arms[t] = a382.Sets(rows)
        designs[key] = arms
    return co, sets, designs, tod, pd.DataFrame(mrows)


def calipers():
    c = pd.read_csv(EXP / "ledger_gaps/output/a450/calipers.csv")
    c = c[c.design.isin(["A382", "A233_A382"])]
    return dict(zip(c.contrast, c.caliper))


# ---- readouts --------------------------------------------------------------------------------------------------------------
def L_cells(st, arms):
    out = {}
    for t, (a, b) in arms.items():
        wa, wb = a382.W_arm(*st[t], a), a382.W_arm(*st[t], b)
        out[t] = np.log(wa / wb) if (wa > 0 and wb > 0) else np.nan
    return out


def amp2(z, t):
    X = np.column_stack([np.ones(len(t)), np.exp(1j * W_ * t), np.exp(-1j * W_ * t)])
    b = np.linalg.lstsq(X, z, rcond=None)[0]
    return float(abs(b[1]) ** 2 + abs(b[2]) ** 2)


def T_of(st, tod, arms):
    out = []
    for t, (a, b) in arms.items():
        if len(a) >= MIN_TIMED and len(b) >= MIN_TIMED:
            out.append(np.log(amp2(st[t][0][a], tod[t][a]) / amp2(st[t][0][b], tod[t][b])))
    return float(np.nanmedian(out)) if out else np.nan


def boot_arms(s, rng):
    S = s.S[rng.integers(0, len(s.n), len(s.n))]
    return S[:, 0], S[:, 1:][S[:, 1:] >= 0]


def med(d):
    v = np.array(list(d.values()), float)
    return float(np.nanmedian(v)) if np.isfinite(v).any() else np.nan


def p_lower(obs, null):
    null = np.asarray(null, float)
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null <= obs)) / (1 + len(null)))


def run(stage):
    limit_threads(4)
    t0 = time.time()
    out = OUT / stage
    out.mkdir(parents=True, exist_ok=True)
    co, sets, designs, tod, M = setup()
    M.to_csv(out / "matching.csv", index=False)
    tissues = sorted({t for a in designs.values() for t in a})
    clock = {t: co.zv(WF, t) for t in tissues}
    core = Waveform(tuple(g for g in WF.genes if g in CORE), np.asarray(WF.amp)[[g in CORE for g in WF.genes]],
                    np.asarray(WF.psi)[[g in CORE for g in WF.genes]], None, None, "core")
    L3.say("clock states", f"({time.time() - t0:.0f}s)")
    rows, crows, cellrows = [], [], []
    for vi, v in enumerate(VARIANTS):
        for ci, c in enumerate(a382.CONDITIONS):
            arms = designs[(v, c)]
            r = dict(variant=v, condition=c, cells=len(arms), sets=int(sum(len(s.n) for s in arms.values())),
                     eligible=len(arms) >= MIN_CELLS)
            if len(arms) < 5:
                rows.append(r)
                continue
            ts = sorted(arms)
            rng = np.random.default_rng([SEED, vi, ci])
            NL, NT = [], []
            for _ in range(N_PERM):
                ar = {t: arms[t].relabel(rng) for t in ts}
                lc = L_cells(clock, ar)
                NL.append([lc[t] for t in ts])
                NT.append(T_of(clock, tod, ar))
            NL, NT = np.array(NL), np.array(NT)
            nQ = np.nanmedian(NL, 1)
            r.update(null_sd_Q=float(np.nanstd(nQ)), null_sd_T=float(np.nanstd(NT)), mde80_Q=2.49 * float(np.nanstd(nQ)),
                     mde80_T=2.49 * float(np.nanstd(NT)))
            r["decidable"] = bool(r["mde80_Q"] <= (GATE_COPD if (v == "no_steroid" and c == "copd") else GATE_Q))
            if stage == "power":
                rows.append(r)
                L3.say(v, c, f"({time.time() - t0:.0f}s)")
                continue
            base = {t: arms[t].arms() for t in ts}
            lc = L_cells(clock, base)
            Lo = np.array([lc[t] for t in ts])
            sd = np.nanstd(NL, 0)
            Q, T = float(np.nanmedian(Lo)), T_of(clock, tod, base)

            def H(x):
                m = np.nansum(x / sd ** 2, -1) / np.nansum(1 / sd ** 2)
                return np.nansum(((x - m[..., None]) / sd) ** 2, -1)
            hn = H(NL)
            ho = float(H(Lo[None])[0])
            brng = np.random.default_rng([SEED, vi, ci, 1])
            bQ = [med(L_cells(clock, {t: boot_arms(arms[t], brng) for t in ts})) for _ in range(N_BOOT)]
            r.update(Q=Q, Q_p=p_lower(Q, nQ), Q_lo90=float(np.nanquantile(bQ, 0.05)), Q_hi90=float(np.nanquantile(bQ, 0.95)),
                     T=T, T_p=p_lower(T, NT), H=ho, H_p=float((1 + np.sum(hn >= ho)) / (1 + len(hn))),
                     share_neg=float(np.nanmean(Lo < 0)),
                     share_neg_null_q95=float(np.nanquantile(np.nanmean(NL < 0, 1), 0.95)),
                     organs_below_2sd=", ".join(t for t, lo, s in zip(ts, Lo, sd) if lo / s < -2))
            cst = {t: co.zv(core, t) for t in ts}
            r["Q_core"] = med(L_cells(cst, base))
            gc = []
            for t in ts:
                g = a382.gc_score(co, t)
                a, b = base[t]
                gc.append(float(np.mean(g[a]) - np.mean(g[b])))
            r["gc_case_minus_control"] = float(np.median(gc))
            if v == "main":
                for kind in ("matched", "responsive"):
                    cq = []
                    for j in range(N_SETS):
                        st = {t: co.zv(sets[kind][j], t) for t in ts}
                        cq.append(med(L_cells(st, base)))
                        crows.append(dict(condition=c, kind=kind, set=j, Q=cq[-1]))
                    r[f"{kind}_q05"] = float(np.nanquantile(cq, 0.05))
                    r[f"{kind}_median"] = float(np.nanmedian(cq))
                for t, lo, s in zip(ts, Lo, sd):
                    cellrows.append(dict(condition=c, tissue=t, sets=len(arms[t].n), L=float(lo), null_sd=float(s),
                                         z=float(lo / s)))
            rows.append(r)
            L3.say(v, c, f"({time.time() - t0:.0f}s)")
    P = pd.DataFrame(rows)
    if stage == "score":
        P = verdicts(P)
        pd.DataFrame(crows).to_csv(out / "companions.csv", index=False)
        pd.DataFrame(cellrows).to_csv(out / "cells.csv", index=False)
    P.to_csv(out / ("power.csv" if stage == "power" else "tests.csv"), index=False)
    pd.set_option("display.width", 300)
    pd.set_option("display.max_columns", 60)
    print(P.drop(columns=[c for c in ("organs_below_2sd",) if c in P]).round(3).to_string(index=False),
          f"\nruntime {time.time() - t0:.0f}s", flush=True)


def verdicts(P):
    m = (P.variant == "main") & P.eligible
    P["Q_p_holm"] = np.nan
    P.loc[m, "Q_p_holm"] = a382.holm(P.loc[m, "Q_p"].to_numpy())
    P["H545_1"] = m & (P.Q_p_holm < 0.05) & (P.Q < P.matched_q05) & (P.Q < P.responsive_q05)
    P["H545_2"] = P.H545_1 & (P.H_p > 0.05) & (P.share_neg > P.share_neg_null_q95)
    passing = P.H545_1
    P["T_p_holm"] = np.nan
    if passing.any():
        P.loc[passing, "T_p_holm"] = a382.holm(P.loc[passing, "T_p"].to_numpy())
    P["H545_3"] = passing & (P["T"] < 0) & (P.T_p_holm < 0.05)
    k = (P.variant == "no_steroid") & (P.condition == "copd")
    P["H545_4"] = k & (P.Q_p < 0.05) & (P.T_p < 0.05)
    return P


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    run(ap.parse_args().stage)
