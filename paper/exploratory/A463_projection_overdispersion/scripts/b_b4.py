"""A463b stage B, claim B4: healthy parenchyma to cancer cells at a common spread (A453: M, companion median).

Two steps, as in A453 (power-stage companions, then the scoring run), with one `--extra-poisson` mode for both:

  --step companions   `a453.run_companions` + `comp_M` (index-paired pseudo-waveform sets of every healthy organ and tumour cancer,
                      all compartments), as the companion part of `a453.stage_power`. Writes <out>/power/companions_fits.csv and
                      companions.csv. `--n-sets` (default 100 = A453's N_SET); the check uses 4.
  --step score        `a453.stage_score` (point fits 14 genes + core, 200 patient / donor bootstraps with hosts refitted, H453.1 / H453.2,
                      pairs, descriptive), reading the companions of <out>/power/. Registered reading unchanged (H453.1 PASS needs
                      M < 0, 90 % upper < 0 and M < companion q05).

Guard handling. a453.stage_score refuses `--go` unless H453.1 was scored in the power stage (decision.csv). The power stage (simulate.like
at the real designs: SE of M, power, delta_k) is NOT rerun in stage B; <out>/power/decision.csv is a symlink to the published E0 file,
so the guard and the delta_k of H453.2 are the published ones in both modes. Nothing is weakened for the published path
(a453.py is not edited).

    b_b4.py --extra-poisson none|estimate --step companions|score [--jobs 6] [--n-sets 100] [--check]
`--check`: the clock genes of every pseudobulk (healthy in rate space, tumour as a441.scramble) are scrambled before any fit, including
the companion fits (h_dataset is wrapped to scramble), 5 bootstraps in score; no real value.
"""
from __future__ import annotations

import argparse
import time
import warnings
from types import SimpleNamespace

import b_common as B


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    B.add_args(ap)
    ap.add_argument("--step", choices=("companions", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--n-sets", type=int, default=None)
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    out = B.setup(args, "B4")
    import a453 as M
    from clocksync.config import limit_threads
    limit_threads(1)
    M.OUT = out
    (out / "power").mkdir(exist_ok=True)
    B.link(out / "power" / "decision.csv", M.U.OUT / "a453" / "power" / "decision.csv")
    jobs = min(args.jobs, 6)
    t0 = time.time()
    if args.step == "companions":
        n_set = args.n_sets or (4 if args.check else M.N_SET)
        M._S["check"] = args.check
        if args.check:
            orig = M.h_dataset
            M.h_dataset = lambda organ, wf, scramble=False: orig(organ, wf, scramble=True)
        st = M.load_state(check=args.check, need_companion_genes=True)
        CF, err = M.run_companions(st, jobs, t0, n_set)
        CF.to_csv(out / "power" / "companions_fits.csv", index=False)
        if len(err):
            err.to_csv(out / "power" / "companions_errors.csv", index=False)
        M.comp_M(CF, n_set).to_csv(out / "power" / "companions.csv")
        M.log(f"B4 companions done ({n_set} sets, mode {args.extra_poisson}, {(time.time() - t0) / 60:.1f} min)")
    else:
        M.stage_score(SimpleNamespace(stage="score", jobs=jobs, check=args.check, go=not args.check, smoke=False))


if __name__ == "__main__":
    main()
