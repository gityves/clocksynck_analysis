"""A463b stage B, claim B5: A388 H388.1 (c of malignant cells on their tumour's stromal host vs matched companions) and A423 H423.2 (c_HIGH).

  --part a388   H388.1 / H388.1b rows only (a388.stage_score's main fits + gate + companions-by-mode): companions (200 matched +
                200 responsive pseudo-waveform sets, cohort sets "new" / "all", 14 genes and core) are RECOMPUTED in the run's mode
                with `a388.stage_companions` (the published stage reads the power-stage companions.csv, computed at E0), then the
                main fits (`fit_task`, n_boot 500, n_perm 1000, hosts refitted) and the table rows exactly as `a388.stage_score`.
                Output <out>/h388_1.csv (cf. output/score/h388_1.csv: same columns, no Holm column), companions.csv, gates.csv.
                H388.2, per-cancer fits, drops, D388.4/5 are not part of B5 and are not run.
  --part a423   `a423.stage_score` with a423.OUT moved to <out>/a423 and read-only symlinks cache/ and power/ to the published ones
                (patients, split pseudobulks, label classes: counts and labels only, no fitted value); the A423 matched sets (200 per
                cancer, seed [423, 0]), label swaps and every fit are recomputed in the run's mode. Output <out>/a423/score/h423.csv
                (H423.2 weighted_mean_c_high, matched_mean, matched_q95, Holm), per_cancer.csv.
                `--check` (a423): the clock genes of every cancer frame permuted within stratum (a441.scramble), 12 matched sets,
                8 swaps, no bootstraps per cancer (a423's own --smoke needs a smoke-sized cache and fails on the full one).

    b_b5.py --extra-poisson none|estimate --part a388|a423 [--jobs 4] [--genome-jobs 2] [--check]
Registered reading unchanged: H388.1 as in A388 (PASS needs c above the matched and responsive q95 and Holm); H423.2 as A423 (Holm).
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from types import SimpleNamespace

import b_common as B


def run_a423(args, out):
    import a423 as M
    d = out / "a423"
    d.mkdir(exist_ok=True)
    pub = M.U.OUT / "a423"
    for n in ("cache", "power"):
        B.link(d / n, pub / n)
    M.OUT = d
    if args.check:  # a423's own --smoke needs a smoke-sized cache; instead: full data, clock genes of every cancer frame permuted
        import a441 as P  # within stratum before any fit, 12 matched sets / 8 swaps / no bootstraps per cancer, written to <mode>_check/
        orig_cf, orig_sc, seed = M.cancer_frame, M.score_cancer, iter(range(1000))
        def cf(*a, **k):
            t = orig_cf(*a, **k)
            if t is not None:
                t["G"] = P.scramble(t["G"].reset_index(drop=True), 300 + next(seed))
            return t
        M.cancer_frame = cf
        M.score_cancer = lambda c, t, args_, n_set, n_swap: orig_sc(c, t, SimpleNamespace(jobs=args_.jobs, smoke=True), 12, 8)
    M.stage_score(SimpleNamespace(stage="score", jobs=args.jobs, genome_jobs=args.genome_jobs, smoke=False))


def run_a388(args, out):
    sys.path.insert(0, str(B.A388))
    import numpy as np
    import pandas as pd
    import a388 as M
    from joblib import Parallel, delayed
    M.OUT = out
    a = SimpleNamespace(smoke=args.check, scramble=args.check, jobs=args.jobs, genome_jobs=args.genome_jobs)
    t0 = time.time()
    n_boot, n_perm = (20, 50) if args.check else (M.N_BOOT, M.N_PERM_FIT)
    table, donors, G, _ = M.prepare(a)
    M.log(f"pooled: {table.donor.nunique()} patients in {donors.cohort.nunique()} cohorts, genome rows {len(G)}")
    new_d = set(donors[donors.new].donor)
    tab_new = table[table.donor.isin(new_d)]
    M.stage_companions(G, table, donors, a, out)  # as a388.stage_power step 5 (smoke: 6 sets per family)
    comp = pd.read_csv(out / "companions.csv").dropna(subset=["coupling"])
    gates = pd.DataFrame([M.gate_row(M.dataset(table, wf), lab, rd, 100 if args.check else M.N_PERM, dd)
                          for rd, wf in M.READOUTS.items()
                          for lab, dd in (("pooled", None), ("new", sorted(new_d)))])
    gates.to_csv(out / "gates.csv", index=False)
    jobs = []
    for rd in M.READOUTS:
        for tag, tb in (("new", tab_new), ("all", table)):
            jobs.append((tb, rd, f"main_{tag}", [M.MALT], None, n_boot, n_perm))
            jobs.append((tb, rd, f"fibref_{tag}", [M.MALT, M.FIB], M.FIB, n_boot, 0))
    fits = {}
    for tag, rd, ref, t, rep in Parallel(n_jobs=args.jobs, return_as="generator")(delayed(M.fit_task)(*j) for j in jobs):
        fits[(tag, rd)] = t
        M.log(f"fit {tag} {rd} done")
    rows = []
    for tag, hyp in (("new", "H388.1"), ("all", "H388.1b")):
        for rd in M.READOUTS:
            r, tf = fits[(f"main_{tag}", rd)].loc[M.MALT], fits[(f"fibref_{tag}", rd)]
            g = gates[(gates.set == ("new" if tag == "new" else "pooled")) & (gates.readout == rd)].iloc[0]
            row = dict(hypothesis=hyp, readout=rd, n=int(r.n), gate_passes=bool(g.passes), coupling=r.coupling,
                       coupling_lo90=r.coupling_lo, coupling_hi90=r.coupling_hi, p_coupling=r.p_coupling,
                       boundary_type=r.boundary_type, host_reliability=r.host_reliability,
                       coupling_corrected=r.coupling_corrected, n_boot_failed=int(r.n_boot_failed),
                       offset_h=tf.loc[M.MALT, "offset_h"], offset_lo90=tf.loc[M.MALT, "offset_lo"], offset_hi90=tf.loc[M.MALT, "offset_hi"],
                       log_amp_ratio=tf.loc[M.MALT, "log_amp_rel"], log_amp_lo90=tf.loc[M.MALT, "log_amp_lo"],
                       log_amp_hi90=tf.loc[M.MALT, "log_amp_hi"], fibroblast_coupling=tf.loc[M.FIB, "coupling"])
            for f in ("matched", "responsive"):
                c = comp[(comp.cohort_set == tag) & (comp.readout == rd) & (comp.family == f)].coupling
                row.update({f"{f}_q95": float(np.nanquantile(c, .95)), f"{f}_median": float(np.nanmedian(c)),
                            f"{f}_share_ge": float(np.nanmean(c >= row["coupling"])), f"{f}_n_ok": int(c.notna().sum())})
            rows.append(row)
    H1 = pd.DataFrame(rows)
    H1.to_csv(out / "h388_1_raw.csv", index=False)
    M.log(f"B5 a388 done ({(time.time() - t0) / 60:.1f} min); h388_1_raw.csv written")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    B.add_args(ap)
    ap.add_argument("--part", choices=("a388", "a423"), required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--genome-jobs", type=int, default=2)
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    out = B.setup(args, "B5/" + args.part)
    from clocksync.config import limit_threads
    limit_threads(1)
    {"a388": run_a388, "a423": run_a423}[args.part](args, out)


if __name__ == "__main__":
    main()
