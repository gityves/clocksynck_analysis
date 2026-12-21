"""A546 (registered 2026-12-21): in fast deaths, is the obesity coupling loss clock-specific, dose-dependent, metabolic or
body-wide, and does it follow immune infiltration?

GTEx fast cohort, ventilated fast-death donors (DTHVNT = 1) removed; T2D donors excluded; obese (BMI >= 30) and overweight
(25-30) each against lean (18.5-25); 1:1 matching (sex, Hardy class, age caliper 5 y, RIN caliper 0.25); A164 host.
Readout d* pooled with the A208 null weights over the A164 metabolic module, body-wide, and muscle. Immune split (H546.4):
per tissue, matched sets split at the median of |immune(case) - immune(control)| (label-invariant), immune score = mean
z-scored log CPM of PTPRC, CD68, CD163, MRC1 within the tissue.

Stages:
  power  matching, permutation nulls (1000, seed 546) of the full designs and of the immune halves; MDEs; no observed d*.
  score  observed d*, bootstrap (200), 100 pseudo-clock gene sets per design, immune-split difference, H546.1-4.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A546_obesity_coupling/scripts/a546.py --stage power --jobs 6
Outputs (`../output/<stage>/`): power.csv, halves.csv, matching.csv | tests.csv, tissues.csv, pseudo.csv, halves.csv.
Controlled access: labels, BMI and matched sets stay in memory; aggregates only.
"""
import argparse
import sys
import time
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "ledger_gaps/scripts"))
import rin_balance as RB  # noqa: E402  (puts the design scripts on the path)

ML = RB.ML
B = ML.B
A = ML.A
sys.path.insert(0, str(EXP / "A164_gtex_metabolic_matched/scripts"))
from compute_a164 import COMP, MET  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
CAL, SEED, N_PERM, N_BOOT, N_PSEUDO = 0.25, 546, 1000, 200, 100
IMMUNE = ("PTPRC", "CD68", "CD163", "MRC1")
MIN_HALF, GATE_DIFF = 8, 0.20
MUSCLE = ["Muscle - Skeletal"]


def lean(q):
    return (q.bmi >= 18.5) & (q.bmi < 25) & (q.t2d == 0)


def design(name, vent):
    sel = {"obese": lambda q: (q.bmi >= 30) & (q.t2d == 0),
           "overweight": lambda q: (q.bmi >= 25) & (q.bmi < 30) & (q.t2d == 0)}[name]

    def pools(q):
        keep = ~q.index.astype(str).isin(vent)
        return sel(q) & keep, lean(q) & keep
    return ML.Design(name, pools, partial(ML.match_ratio, ratio=1), min_arm=0, min_cases=10,
                     balance=("age", "ischaemic_h", "bmi", "male"), modules={"module": MET, "companion": COMP})


def setup(designs=("obese", "overweight")):
    ML.COH = {"fast": ML.COH["fast"]}
    B.COH = ML.COH
    cohorts = ML.load_cohorts()
    ph = gtex.phenotypes(["DTHVNT"])
    vent = set(ph.index[ph.DTHVNT == 1].astype(str))
    rin = RB.rin_table().to_dict()
    out = {}
    for name in designs:
        with ML.rin_matching({name: CAL}, rin):
            out[name] = ML.build(design(name, vent), cohorts, tag=f"gtex_a546_{name}")
        ML.say(f"{name}: " + "; ".join(f"{c} {len(p)} tissues" for c, p in out[name][0].items()))
    return out


def halves(plans):
    """Immune split of each tissue's 1:1 sets: ({"fast": discordant plan}, {"fast": concordant plan}, share of discordant
    sets whose case has the higher immune score)."""
    plan = plans["fast"]
    pb, _ = gtex.load(tissues=list(plan), hardy=ML.COH["fast"], genes=list(IMMUNE), depth="library_size", require_tod=True)
    pb["donor"] = pb.donor.astype(str)
    g = [x for x in IMMUNE if x in pb]
    y = np.log(pb[g].to_numpy(float) / pb.depth.to_numpy(float)[:, None] * 1e6 + 1)
    pb["s"] = 0.0
    for t, idx in pb.groupby("compartment").groups.items():
        v = y[pb.index.get_indexer(idx)]
        pb.loc[idx, "s"] = ((v - v.mean(0)) / np.where(v.std(0) > 0, v.std(0), 1)).mean(1)
    score = pb.set_index(["donor", "compartment"]).s
    dis, con, up = {}, {}, []
    for t, sets in plan.items():
        d = np.array([score.get((str(s[0]), t), np.nan) - score.get((str(s[1]), t), np.nan) for s in sets])
        ok = np.flatnonzero(np.isfinite(d))
        order = ok[np.argsort(-np.abs(d[ok]), kind="stable")]
        h = len(order) // 2
        top, bot = order[:h], order[h:]
        if h >= MIN_HALF and len(bot) >= MIN_HALF:
            dis[t], con[t] = [sets[i] for i in top], [sets[i] for i in bot]
            up.append(float(np.mean(d[top] > 0)))
    return {"fast": dis}, {"fast": con}, (float(np.mean(up)) if up else np.nan)


def pooled_draws(nulls, plans, names):
    sel = ML.selection(plans, names)
    if not sel:
        return None, None, None, sel
    null, tw, cw, _ = B.pooled_null(ML.sub(nulls, sel), 0)
    return null, tw, cw, sel


SELECTIONS = (("module", MET), ("bodywide", lambda t: True), ("muscle", MUSCLE))


def pseudo_dstar(i, pseudo, plans, anchors):
    limit_threads(1)
    out = {}
    for c in plans:
        w = pseudo[c][i]
        pb, _ = gtex.load(tissues=list(plans[c]) + anchors[c], hardy=ML.COH[c], genes=list(w.genes), depth="library_size",
                          require_tod=True)
        ds = cs.Dataset(pb, anchors=anchors[c], waveform=w)
        out[c] = np.array([B.stat2(ds, A.labels(plans[c][t]), t)[0] for t in plans[c]], float)
    return out


def p_lower(est, null):
    null = np.asarray(null, float)
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null <= est)) / (1 + len(null)))


def run(stage, jobs):
    limit_threads(4)
    t0 = time.time()
    out = OUT / stage
    (OUT / "draws").mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    built = setup()
    prows, hrows, trows, srows, mrows, psrows = [], [], [], [], [], []
    for name, (plans, dss, anchors, pbs, M, Bt) in built.items():
        mrows.append(M)
        nulls = ML.nulls_of(name, plans, dss, OUT, False, N_PERM, jobs, SEED)
        for label, names in SELECTIONS:
            sel = ML.selection(plans, names)
            if sel:
                prows += ML.power_rows(nulls, plans, M, sel, label, name, SEED)
        dis, con, up = halves(plans)
        hd = ML.nulls_of(name, dis, dss, OUT, False, N_PERM, jobs, SEED, suffix="_discordant")
        hc = ML.nulls_of(name, con, dss, OUT, False, N_PERM, jobs, SEED, suffix="_concordant")
        nd, twd, cwd, seld = pooled_draws(hd, dis, lambda t: True)
        nc, twc, cwc, selc = pooled_draws(hc, con, lambda t: True)
        diff_null = nd - nc
        h = dict(design=name, tissues=len(dis["fast"]), sets_discordant=sum(map(len, dis["fast"].values())),
                 sets_concordant=sum(map(len, con["fast"].values())), share_case_higher=up,
                 sd_discordant=float(np.nanstd(nd, ddof=1)), sd_concordant=float(np.nanstd(nc, ddof=1)),
                 sd_diff=float(np.nanstd(diff_null, ddof=1)), mde80_diff=ML.MDE_K * float(np.nanstd(diff_null, ddof=1)))
        h["decidable"] = bool(h["mde80_diff"] <= GATE_DIFF)
        ML.say(name, "nulls done", f"({time.time() - t0:.0f}s)")
        if stage == "score":
            obs, T = ML.observed(dss, plans)
            trows.append(T.assign(design=name))
            boots = ML.boots_of(name, pbs, anchors, plans, OUT, False, N_BOOT, jobs, SEED)
            od, _ = ML.observed(dss, dis)
            oc, _ = ML.observed(dss, con)
            ed = B.pool_estimate({c: od[c][seld[c], 0] for c in cwd}, twd, cwd)[0]
            ec = B.pool_estimate({c: oc[c][selc[c], 0] for c in cwc}, twc, cwc)[0]
            h.update(d_discordant=ed, d_concordant=ec, diff=ed - ec, diff_p=p_lower(ed - ec, diff_null))
            pseudo = {c: B.pseudo_sets(ML.COH[c], N_PSEUDO, A.seed_of("A546pseudo", name, c, SEED)) for c in plans}
            gen = Parallel(n_jobs=jobs, return_as="generator")(delayed(pseudo_dstar)(i, pseudo, plans, anchors)
                                                                  for i in range(N_PSEUDO))
            ps = []
            for k, v in enumerate(gen, 1):
                if k % 10 == 0:
                    ML.say(f"{name} pseudo set {k}/{N_PSEUDO}", f"({time.time() - t0:.0f}s)")
                ps.append(v)
            for label, names in SELECTIONS:
                null, tw, cw, sel = pooled_draws(nulls, plans, names)
                if not sel:
                    continue
                r = ML.pooled_tests(obs, nulls, boots, sel, label, name)
                r = r[(r.readout == "d_star") & (r.set == "pooled")].iloc[0].to_dict()
                pv = np.array([B.pool_estimate({c: p[c][sel[c]] for c in cw}, tw, cw)[0] for p in ps], float)
                psrows += [dict(design=name, selection=label, set=j, d_star=v) for j, v in enumerate(pv)]
                r.update(p_lower=p_lower(r["estimate"], null), pseudo_q05=float(np.nanquantile(pv, 0.05)),
                         pseudo_median=float(np.nanmedian(pv)), n_pseudo=int(np.isfinite(pv).sum()))
                r["clock_specific"] = bool(r["estimate"] < r["pseudo_q05"])
                srows.append(r)
        hrows.append(h)
    pd.concat(mrows, ignore_index=True).to_csv(out / "matching.csv", index=False)
    H = pd.DataFrame(hrows)
    H.to_csv(out / "halves.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    if stage == "power":
        P = pd.DataFrame(prows)
        P.to_csv(out / "power.csv", index=False)
        print(P[P.readout == "d_star"].round(3).to_string(index=False))
    else:
        S = verdicts(pd.DataFrame(srows), H)
        S.to_csv(out / "tests.csv", index=False)
        pd.concat(trows, ignore_index=True).to_csv(out / "tissues.csv", index=False)
        pd.DataFrame(psrows).to_csv(out / "pseudo.csv", index=False)
        print(S.round(3).to_string(index=False))
    print(H.round(3).to_string(index=False), f"\nruntime {time.time() - t0:.0f}s", flush=True)


def verdicts(S, H):
    key = {("obese", "module"): "H546.1", ("obese", "bodywide"): "H546.2", ("overweight", "module"): "H546.3"}
    S["hypothesis"] = [key.get((d, s), "") for d, s in zip(S.design, S.selection)]
    m = S.hypothesis != ""
    S["p_holm"] = np.nan
    S.loc[m, "p_holm"] = ML.holm(S.loc[m, "p_lower"].to_numpy())
    S["pass"] = m & (S.estimate < 0) & (S.p_holm < 0.05)
    S.loc[S.hypothesis.isin(["H546.1", "H546.2"]), "pass"] &= S.clock_specific
    h = H[H.design == "obese"].iloc[0]
    S.attrs["H546.4"] = bool(h.decidable and h["diff"] < 0 and h.diff_p < 0.05)
    print("H546.4", S.attrs["H546.4"], "(decidable)" if h.decidable else "(not decidable: descriptive)")
    return S


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    run(a.stage, a.jobs)
