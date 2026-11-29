"""A445 Q3 bulk (registered in paper/docs/registered_experiments.md, "A445"): do TCGA colorectal tumours of the CIN route lose clock
coherence more than MSI tumours?  Delta = C_CIN - C_MSI of the 14 clock genes, primary tumours of COAD + READ (one per patient,
lowest barcode; labels COAD_/READ_ MSI and CIN of `A217_subtype_matched/output/subtypes_tcga.csv`).  The two-arm machinery (arm
adjustment refitted per arm, label shuffle within project, companion Delta, simulation) is `a445.TwoArm` of the single-cell script.

Units: RNA counts of the A138 builder (`_shared.tcga_builder`: recount3, scaled counts, depth = column sum).  Adjustment per arm:
project (COAD / READ) dummies and ESTIMATE purity (`h138_8.estimate_purity`, computed on the genome-wide counts of the 391 tumours;
LUMP is not available: the A435 caches hold no LUMP and the methylation matrices exist for COAD only, not READ).

  power  BLIND to the clock genes of the real tumours: arm sizes, companion (non-clock gene) Delta and arm C on the real labels,
         simulations whose clock genes are first permuted within project (+ uniform-phase clock in one arm, D-psi1 radius
         sqrt(psi) of the COAD row of A441 psi_used.csv, and s = 0.75).  Real clock-gene C is never computed.
                                                                               -> output/a445/power/
  score  Delta, shuffle p (10,000), companion Delta of both families (written, NOT TO BE RUN before the power note)  -> output/a445/score/

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A428_clock_levels_stress_cn/scripts/a445_bulk.py --stage power --jobs 6
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(EXP / "A401_cancer_timekeeping" / "scripts"))
sys.path.insert(0, str(EXP / "A138_cancer_estimability" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a445 as Q  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output" / "a445"
CACHE = DATA / "cache_a445"
SUBTYPES = EXP / "A217_subtype_matched" / "output" / "subtypes_tcga.csv"
EST_GENES = DATA / "tcga_purity_absolute" / "estimate_pkg" / "x" / "ncomms3612-s2.xlsx"
PROJECTS = ("COAD", "READ")
log = Q.log


def build() -> pd.DataFrame:
    """Genome-wide counts of the MSI / CIN primaries (cached): rows donor `<project>|<patient>`, compartment `tumour`, stratum
    project, depth, arm (CIN 1 / MSI 0), ESTIMATE purity."""
    f = CACHE / "tcga_colon_counts.parquet"
    if f.exists():
        return pd.read_parquet(f)
    import _shared as sh
    from h138_8 import estimate_purity
    b = sh.tcga_builder()
    lab = pd.read_csv(SUBTYPES)
    lab = lab[lab.project.isin(PROJECTS) & lab.subtype.isin([f"{p}_{k}" for p in PROJECTS for k in ("MSI", "CIN")])]
    parts = []
    for p in PROJECTS:
        s = b.samples_of(p)
        t = s[s.sample_type == "Primary Tumor"].sort_values("barcode").drop_duplicates("patient")
        t = t[t.patient.isin(lab[lab.project == p].patient)].reset_index(drop=True)
        ct = b.counts_of(p, t)
        ct.index = [f"{p}|{x}" for x in t.patient]
        ct.insert(0, "arm", np.where(t.patient.map(lab[lab.project == p].set_index("patient").subtype).str.endswith("CIN"), 1, 0))
        parts.append(ct)
        log(f"{p}: {len(t)} MSI / CIN primaries")
    C = pd.concat(parts, join="inner")
    arm = C.pop("arm")
    sets = pd.read_excel(EST_GENES, sheet_name="gene", header=1)
    sets = {"stromal": sets[sets.Set == "Stromal141_UP"].Gene.tolist(), "immune": sets[sets.Set == "Immune141_UP"].Gene.tolist()}
    pur = estimate_purity(C, sets).purity.to_numpy(float)
    G = pd.DataFrame({"donor": C.index, "compartment": "tumour", "stratum": [d.split("|")[0] for d in C.index], "n_cells": 1.0,
                      "depth": C.sum(1).to_numpy(float), "arm": arm.to_numpy(), "purity": pur})
    G = pd.concat([G, C.reset_index(drop=True).astype(np.float32)], axis=1)
    CACHE.mkdir(parents=True, exist_ok=True)
    G.to_parquet(f)
    return G


def twoarm(G: pd.DataFrame) -> Q.TwoArm:
    ok = np.isfinite(G.purity)
    G = G[ok].reset_index(drop=True)
    return Q.TwoArm(G.drop(columns=["arm", "purity"]), G.arm.to_numpy(), extra=G.purity.to_numpy())


def stage_power(args):
    out = OUT / ("power_smoke" if args.smoke else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_rep = 4 if args.smoke else Q.N_REP
    G = build()
    ta = twoarm(G)
    psi = float(pd.read_csv(Q.P.OUT / "power" / "psi_used.csv").set_index("cancer").loc[Q.COLON, "psi"])
    lab = ta.lab
    cnt = [dict(question="Q3-bulk", unit="primary tumours with an MSI / CIN label (COAD + READ)", tumours=len(G), with_purity=ta.n,
                n_CIN=int(lab.sum()), n_MSI=int((1 - lab).sum()),
                note="; ".join(f"{p}: CIN {int(((G.stratum == p) & (G.arm == 1)).sum())}, MSI {int(((G.stratum == p) & (G.arm == 0)).sum())}"
                               for p in PROJECTS) + "; purity = ESTIMATE; stratum = project")]
    pd.DataFrame(cnt).to_csv(out / "counts.csv", index=False)
    log("counts\n" + pd.DataFrame(cnt).to_string(index=False))
    comp = {k: ta.companions(k, np.random.default_rng([Q.SEED, 70, j])) for j, k in enumerate(("matched", "responsive"), 1)}
    qa = Q.pooled_q95(comp)
    CP = pd.DataFrame([dict(family=k, q95_abs_delta=qa[k]["delta_abs"], q95_C_MSI=qa[k]["c0"], q95_C_CIN=qa[k]["c1"],
                            median_C_MSI=float(np.median(v[:, 0])), median_C_CIN=float(np.median(v[:, 1])),
                            median_delta=float(np.median(v[:, 2])), q05_delta=float(np.quantile(v[:, 2], .05)),
                            q95_delta=float(np.quantile(v[:, 2], .95))) for k, v in comp.items()])
    CP.to_csv(out / "companions.csv", index=False)
    log("companions (Delta = C_CIN - C_MSI of non-clock gene sets)\n" + CP.round(4).to_string(index=False) + f"\n({(time.time() - t0) / 60:.1f} min)")
    R, S = Q.run_twoarm("q3_bulk", ta, psi, qa, n_rep, Q.N_PERM_SIM, args.jobs, t0)
    R.to_csv(out / "replicates_q3_bulk.csv", index=False)
    S["n_arm0_MSI"], S["n_arm1_CIN"] = int((1 - lab).sum()), int(lab.sum())
    S.to_csv(out / "power_q3_bulk.csv", index=False)
    log("power Q3-bulk\n" + S.round(3).to_string(index=False))
    Q.write_decision(out, None, {"Q3-bulk": (S, int((1 - lab).sum()), int(lab.sum()))})
    log(f"done {(time.time() - t0) / 60:.1f} min")


def scramble(G: pd.DataFrame) -> pd.DataFrame:
    return Q.scramble(G, 7)


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    pw = OUT / "power" / "decision.csv"
    assert pw.exists(), "run the power stage first"
    scored = bool(pd.read_csv(pw).set_index("question").scored.get("Q3-bulk", False))
    if not scored and not args.descriptive:
        raise SystemExit("Q3-bulk is not scored by the power stage; --descriptive runs it as descriptive")
    n_perm = 200 if args.check else Q.N_PERM_SCORE
    t0 = time.time()
    G = build()
    if args.check:  # clock genes scrambled within project before any statistic
        G = scramble(G)
    ta = twoarm(G)
    x14 = ta.counts(Q.BASE.genes)
    c0, c1 = ta.arm_C(x14, ta.lab, Q.BASE)
    nul = ta.null(x14, n_perm, np.random.default_rng([Q.SEED, 71]))
    qa = Q.pooled_q95({k: ta.companions(k, np.random.default_rng([Q.SEED, 70, j])) for j, k in enumerate(("matched", "responsive"), 1)})
    d = c1 - c0
    r = dict(question="Q3-bulk", status="scored" if scored else "descriptive", scored=scored, n_MSI=int((1 - ta.lab).sum()), n_CIN=int(ta.lab.sum()), C_MSI=c0, C_CIN=c1, delta=d,
             p_shuffle=float((1 + np.sum(np.abs(nul) >= abs(d))) / (1 + len(nul))), null_sd=float(nul.std()),
             matched_q95_abs_delta=qa["matched"]["delta_abs"], responsive_q95_abs_delta=qa["responsive"]["delta_abs"],
             matched_q95_C_MSI=qa["matched"]["c0"], matched_q95_C_CIN=qa["matched"]["c1"],
             responsive_q95_C_MSI=qa["responsive"]["c0"], responsive_q95_C_CIN=qa["responsive"]["c1"],
             above_both=bool(abs(d) > qa["matched"]["delta_abs"] and abs(d) > qa["responsive"]["delta_abs"]))
    r["pass_Q3"] = bool(r["p_shuffle"] < 0.05 and r["above_both"] and min(r["n_MSI"], r["n_CIN"]) >= Q.MIN_ARM)
    pd.DataFrame([r]).to_csv(out / "q3_bulk.csv", index=False)
    log("Q3-bulk\n" + pd.DataFrame([r]).T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--descriptive", action="store_true", help="run although the power stage did not score Q3-bulk (status = descriptive)")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    args.jobs = min(args.jobs, 6)
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
