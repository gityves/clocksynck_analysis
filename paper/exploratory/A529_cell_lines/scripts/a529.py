"""A529 (registered in paper/docs/registered_experiments.md, "A529"): do cultured cancer cell lines (DepMap 24Q2, no host, unrelated
harvest times) carry the clock-shaped covariation of tumour cancer cells?  The A441 statistic on lineage units of cell lines.

  --stage power  companions (non-clock genes) and simulated clocks on the REAL design (clock genes permuted, then a uniform-phase clock at
                 scale s); no real clock-gene statistic of any line is computed.       -> output/power/{companions,power,decision}.csv
  --stage score  H529.1-4 (refused unless H529.1 is decidable in power/decision.csv, or --force-descriptive).  -> output/score/
  --stage sens   H529.3 sensitivities.
  --check        scrambles every clock gene across lines within stratum (code check, no real value) and uses few permutations.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A529_cell_lines/scripts/a529.py --stage power --jobs 4
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory" / "A401_cancer_timekeeping" / "scripts"))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

import a441 as A  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402

BASE, SEED, log = A.BASE, 529, A.log
UNITS = HERE.parents[1] / "output" / "units"
OUT = HERE.parents[1] / "output"
SOLID = ["Lung", "CNS/Brain", "Skin", "Bowel", "Esophagus/Stomach", "Ovary/Fallopian Tube", "Breast", "Head and Neck", "Soft Tissue",
         "Pancreas", "Kidney", "Bone", "Biliary Tract", "Uterus", "Peripheral Nervous System", "Bladder/Urinary Tract", "Liver", "Pleura", "Cervix"]
REFERENCE = ["Lymphoid", "Myeloid", "Fibroblast"]
MATCH = {"Lung": ["LUAD", "LUSC", "lung_mixed"], "Bowel": ["COAD"], "Esophagus/Stomach": ["ESCA", "STAD"], "Ovary/Fallopian Tube": ["OV"],
         "Breast": ["BRCA"], "Pancreas": ["PAAD"], "Kidney": ["KIRC"], "Liver": ["LIHC"], "Cervix": ["CESC"], "Head and Neck": ["HNSC"],
         "Bladder/Urinary Tract": ["BLCA"]}
SCALES = (0.0, 0.25, 0.5, 1.0)
N_REP, N_PERM_SIM, N_PERM_SCORE = 200, 500, 10_000
_S: dict = {}


def fname(lin):
    return UNITS / f"{lin.replace('/', '_').replace(' ', '_')}.parquet"


def frame(lin, scramble=False, stratum=None, models=None):
    G = pd.read_parquet(fname(lin))
    G["n_cells"] = 1
    if stratum is not None:
        G["stratum"] = G.donor.map(stratum)
    if scramble:
        G = A.scramble(G, 1)
    return G


def lineages(names):
    c = pd.read_csv(UNITS / "lineage_counts.csv", index_col=0)
    return [l for l in names if l in c.index and c.loc[l, "n"] >= 20]


def sim_task(t):
    si, rep = t
    scale = SCALES[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _S
    Cs, nulls, rows = [], [], []
    for k, lin in enumerate(S["lin"]):
        u = S["units"][lin]
        y = u.adjusted(A.simulate_counts(u, "s", scale, np.nan, np.random.default_rng([SEED, 5, si, rep, k])))
        C = signed_coherence(y, BASE)
        nul = u.perm_null(y, BASE, N_PERM_SIM, np.random.default_rng([SEED, 6, si, rep, k]))
        Cs.append(C); nulls.append(nul)
        q = S["q95"][lin]
        rows.append(dict(lineage=lin, scale=scale, rep=rep, C=C, p=A.pval(C, nul), above_q95=bool(C > q["matched"] and C > q["responsive"])))
    w = S["w"]
    Cp, nulp = float(A.pooled(Cs, w)), A.pooled(nulls, w)
    rows.append(dict(lineage="pooled", scale=scale, rep=rep, C=Cp, p=A.pval(Cp, nulp),
                     above_q95=bool(Cp > S["pq95"]["matched"] and Cp > S["pq95"]["responsive"])))
    return rows


def stage_power(args):
    out = OUT / ("power_check" if args.check else "power"); out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    lin = lineages(SOLID)
    units = {l: A.Unit(frame(l, scramble=args.check)) for l in lin}
    w = np.array([units[l].n for l in lin], float)
    crow, per = [], {"matched": [], "responsive": []}
    for k, l in enumerate(lin):
        for j, kind in enumerate(("matched", "responsive"), 1):
            v = units[l].companions(BASE, kind, np.random.default_rng([SEED, k, j]))
            per[kind].append(v)
            crow.append(dict(lineage=l, family=kind, n=units[l].n, median=np.median(v), q05=np.quantile(v, .05), q95=np.quantile(v, .95)))
        log(f"companions {l} ({units[l].n} lines) {(time.time() - t0) / 60:.1f} min")
    pq = {}
    for kind, v in per.items():
        pv = A.pooled(v, w); pq[kind] = float(np.quantile(pv, .95))
        crow.append(dict(lineage="pooled", family=kind, n=int(w.sum()), median=np.median(pv), q05=np.quantile(pv, .05), q95=pq[kind]))
    Cm = pd.DataFrame(crow); Cm.to_csv(out / "companions.csv", index=False)
    q95 = {l: dict(matched=float(Cm[(Cm.lineage == l) & (Cm.family == "matched")].q95.iloc[0]),
                   responsive=float(Cm[(Cm.lineage == l) & (Cm.family == "responsive")].q95.iloc[0])) for l in lin}
    _S.update(lin=lin, units=units, q95=q95, w=w, pq95=pq)
    n_rep = 4 if args.check else N_REP
    tasks = [(si, r) for r in range(n_rep) for si in range(len(SCALES))]
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(sim_task, tasks, chunksize=1)):
            res += r
            if (i + 1) % 20 == 0 or i + 1 == len(tasks):
                log(f"simulations {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(res); R["pass"] = (R.p < 0.05) & R.above_q95
    Pw = R.groupby(["lineage", "scale"]).agg(n_rep=("rep", "size"), mean_C=("C", "mean"), p_lt_05=("p", lambda x: (x < .05).mean()),
                                            above_q95=("above_q95", "mean"), pass_rate=("pass", "mean")).reset_index()
    Pw["n_lines"] = Pw.lineage.map({**{l: units[l].n for l in lin}, "pooled": int(w.sum())})
    Pw.to_csv(out / "power.csv", index=False)
    pl = Pw[Pw.lineage == "pooled"].set_index("scale")
    D = pd.DataFrame([dict(pooled_pass_s0_5=pl.loc[0.5, "pass_rate"], h529_1_scored=bool(pl.loc[0.5, "pass_rate"] >= 0.8),
                           type1_pass_s0=pl.loc[0.0, "pass_rate"], type1_p_lt_05_s0=pl.loc[0.0, "p_lt_05"], pooled_pass_s0_25=pl.loc[0.25, "pass_rate"],
                           pooled_pass_s1=pl.loc[1.0, "pass_rate"], n_lineages=len(lin), n_lines=int(w.sum()), n_rep=n_rep)])
    D.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("power\n" + Pw[Pw.lineage == "pooled"].round(3).to_string(index=False) + "\ndecision\n" + D.T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


def arrays(names, k0, n_perm, scramble=False, strat=None, extra=None):
    """unit_arrays of every lineage in `names` (seed [529, k, ...]); k = index in SOLID + REFERENCE."""
    allnames = SOLID + REFERENCE
    arr = {}
    for l in names:
        G = frame(l, scramble=scramble, stratum=strat)
        e = None if extra is None else extra(G)
        u = A.Unit(G, extra=e)
        arr[l] = A.unit_arrays(u, BASE, allnames.index(l), n_perm, logo=False, seed=[SEED, 10 + k0, allnames.index(l)])
        log(f"  {l}: n {u.n} C {arr[l]['C']:.3f}")
    return arr


G2M = None


def prolif_extra(G):
    """Columns (log depth, z-mean log fraction of the HALLMARK_G2M genes, clock genes removed) of the frame's own counts (A529 H529.3a)."""
    global G2M
    if G2M is None:
        sys.path.insert(0, str(PAPER / "exploratory" / "A166_metabric" / "scripts"))
        import a166_lib as L
        G2M = [g for g in L.sh.hallmark_g2m() if g not in BASE.genes]
    g = [x for x in G2M if x in G.columns]
    y = np.log((G[g].to_numpy(float) + 0.5) / G.depth.to_numpy(float)[:, None])
    z = ((y - y.mean(0)) / y.std(0)).mean(1)
    return np.column_stack([np.log(G.depth.to_numpy(float)), z])


def stage_sens(args):
    """H529.3 (registered, run because the pooled C is above both q95): (a) depth + proliferation score, (b) library x growth pattern,
    (c) library x medium (media with < 10 lines overall -> 'other')."""
    out = OUT / ("sens_check" if args.check else "sens"); out.mkdir(parents=True, exist_ok=True)
    n_perm = 200 if args.check else N_PERM_SCORE
    lin = lineages(SOLID)
    m = pd.read_csv(UNITS / "models.csv").set_index("ModelID")
    gp = m.GrowthPattern.fillna("unknown").astype(str)
    med = m.OnboardedMedia.fillna("unknown").astype(str)
    med = med.where(med.map(med.value_counts()) >= 10, "other")
    designs = {"a_depth_prolif": dict(extra=prolif_extra),
               "b_growth": dict(strat=(m.stratum + "|" + gp).to_dict()),
               "c_medium": dict(strat=(m.stratum + "|" + med).to_dict())}
    rows, per = [], []
    for name, kw in designs.items():
        log(f"design {name}")
        arr = arrays(lin, 200, n_perm, scramble=args.check, **kw)
        r = A.pooled_test(arr, lin); r["design"] = name; rows.append(r)
        per += [dict(design=name, lineage=l, n=arr[l]["n"], C=arr[l]["C"], p=A.pval(arr[l]["C"], arr[l]["null"]),
                     matched_q95=float(np.quantile(arr[l]["matched"], .95)), responsive_q95=float(np.quantile(arr[l]["responsive"], .95))) for l in lin]
        pd.DataFrame(rows).to_csv(out / "tests.csv", index=False); pd.DataFrame(per).to_csv(out / "per_lineage.csv", index=False)
    log("sensitivities\n" + pd.DataFrame(rows).round(4).T.to_string())
    log(f"growth pattern counts {gp.value_counts().to_dict()}; media {med.value_counts().to_dict()}")


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score"); out.mkdir(parents=True, exist_ok=True)
    dec = pd.read_csv(OUT / "power" / "decision.csv")
    scored = bool(dec.h529_1_scored.iloc[0])
    if not scored and not args.force_descriptive:
        log("H529.1 not decidable by the registered power rule: not scored (use --force-descriptive for a descriptive run)"); return
    n_perm = 200 if args.check else N_PERM_SCORE
    lin = lineages(SOLID)
    t0 = time.time()
    arr = arrays(lin, 0, n_perm, scramble=args.check)
    row = A.pooled_test(arr, lin); row["scored"] = scored
    pd.DataFrame([row]).to_csv(out / "tests.csv", index=False)
    per = pd.DataFrame([dict(lineage=l, n=arr[l]["n"], C=arr[l]["C"], p=A.pval(arr[l]["C"], arr[l]["null"]),
                             matched_q95=float(np.quantile(arr[l]["matched"], .95)), responsive_q95=float(np.quantile(arr[l]["responsive"], .95)))
                        for l in lin])
    per.to_csv(out / "per_lineage.csv", index=False)
    log("pooled\n" + pd.DataFrame([row]).round(4).T.to_string() + "\nper lineage\n" + per.round(3).to_string(index=False))
    # H529.2 ordering against the A441 tumour cancer cells
    tum = pd.read_csv(PAPER / "exploratory" / "A401_cancer_timekeeping" / "output" / "a441" / "score" / "per_cancer.csv")
    t = tum[(tum.unit == "cancer_cells") & (tum.readout.astype(str) == "14") & (tum.covariate == "plain")].set_index("cancer")
    pairs = []
    for l, cs_ in MATCH.items():
        cs_ = [c for c in cs_ if c in t.index]
        if l in per.lineage.values and cs_:
            wt = t.loc[cs_, "n"].astype(float)
            pairs.append(dict(lineage=l, C_line=float(per[per.lineage == l].C.iloc[0]), C_tumour=float((t.loc[cs_, "C"] * wt).sum() / wt.sum()),
                              tumour_cancers="+".join(cs_)))
    P = pd.DataFrame(pairs); P.to_csv(out / "h529_2_pairs.csv", index=False)
    if len(P) >= 4:
        r, p = spearmanr(P.C_line, P.C_tumour)
        pd.DataFrame([dict(n_pairs=len(P), spearman=r, p_asymptotic=p)]).to_csv(out / "h529_2.csv", index=False)
        log(f"H529.2 rho {r:.3f} (n {len(P)}) p {p:.3f}")
    # H529.4 reference units
    ref = lineages(REFERENCE)
    ra = arrays(ref, 100, n_perm, scramble=args.check)
    pd.DataFrame([dict(unit=l, n=ra[l]["n"], C=ra[l]["C"], p=A.pval(ra[l]["C"], ra[l]["null"]), matched_q95=float(np.quantile(ra[l]["matched"], .95)),
                       responsive_q95=float(np.quantile(ra[l]["responsive"], .95))) for l in ref]).to_csv(out / "reference.csv", index=False)
    log(f"done score {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["power", "score", "sens"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--force-descriptive", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    {"power": stage_power, "score": stage_score, "sens": stage_sens}[args.stage](args)


if __name__ == "__main__":
    main()
