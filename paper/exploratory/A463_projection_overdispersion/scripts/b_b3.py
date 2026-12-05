"""A463b stage B, claim B3: cancer cells "loud but unaligned" (A440 Part B psi) and the A447 compartment order of coupling.

  --part a440   a440_sc.main() with its output directory moved to output/stageB/B3/<mode>/a440/ (decomposition.csv).
  --part a447   the A447 descriptive coupling table (`a447.coupling_table`, tumour-stroma host, 14 genes) for every cancer x
                compartment of the A447 score stage, same task list and pool; output coupling.csv. The A447 permutation tests
                (H447.1-3, signed coherence C) do not use `Dataset` and are not part of B3.
  --part summary  criteria of the registered B3 reading, from the outputs of both modes (run after both exist).

    b_b3.py --extra-poisson none|estimate --part a440|a447 [--jobs N] [--check]
    b_b3.py --part summary [--check]            (no --extra-poisson: reads both modes)

Registered B3 criteria (A463b): cancer-cell psi >= 1.5 x fibroblast psi in >= 3 of the 4 A440 cancers (BRCA, COAD, ESCA, OV;
c_HIGH half, the values quoted in the published claim) and Spearman rho of the A447 compartment medians of c between E0 and E1_est >= 0.8.
"""
from __future__ import annotations

import argparse
import sys
import warnings
from multiprocessing import Pool
from types import SimpleNamespace

import b_common as B

CANCERS_B = ("BRCA", "COAD", "ESCA", "OV")


def run_a440(args, out):
    import a440_sc as M
    M.OUT = out / "a440"
    if args.check:  # clock genes of every cancer frame permuted within stratum (a441.scramble) before any fit: no real clock structure
        import a441 as P
        orig, seed = M.W.cancer_frame, iter(range(1000))
        def scrambled(*a, **k):
            t = orig(*a, **k)
            if t is not None:
                t["G"] = P.scramble(t["G"].reset_index(drop=True), 200 + next(seed))
            return t
        M.W.cancer_frame = scrambled
    sys.argv = ["a440_sc.py", "--jobs", str(args.jobs)]
    M.main()


def run_a447(args, out):
    import numpy as np
    import pandas as pd
    import a441 as P
    import a447 as Q
    from clocksync.config import limit_threads
    limit_threads(1)
    a = SimpleNamespace(smoke=False, jobs=args.jobs, genome_jobs=2)
    units, _ = Q.load_units(a)
    A = P.load_anchors(a)
    if args.check:  # as a447 --check: clock genes of every pseudobulk scrambled
        units = {c: {k: Q.scramble(g, i) for k, g in f.items()} for i, (c, f) in enumerate(units.items())}
        A = Q.scramble(A.reset_index(drop=True), 99)
    N = pd.read_csv(Q.OUT / "power" / "counts.csv")  # published power-stage counts: which cancer x compartment enters
    N = N[N.tier == "map"]
    tasks = [(units, c, k, A) for k in Q.KEYS for c in sorted(N[N[f"enters_{Q.NAME[k]}"]].cancer)]
    rows = []
    with Pool(min(args.jobs, 6)) as pool:
        for c, k, r in pool.imap_unordered(Q._coupling_task, tasks, chunksize=1):
            rows.append(dict(cancer=c, unit=Q.NAME[k], **(r or {})))
    pd.DataFrame(rows).sort_values(["unit", "cancer"]).to_csv(out / "coupling.csv", index=False)


def summary(check):
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr
    sfx = "_check" if check else ""
    d0, d1 = B.STAGEB / "B3" / f"none{sfx}", B.STAGEB / "B3" / f"estimate{sfx}"
    res = {}
    for m, d in (("E0", d0), ("E1_est", d1)):
        dec = pd.read_csv(d / "a440" / "decomposition.csv")
        h = dec[dec.compartment == "cancer_cells_c_HIGH"].set_index("cancer").psi
        f = dec[dec.compartment == "fibroblasts"].set_index("cancer").psi
        r = pd.DataFrame({"psi_cancer_c_HIGH": h, "psi_fibroblast": f}).dropna()
        r["ratio"] = r.psi_cancer_c_HIGH / r.psi_fibroblast
        res[m] = r
    rows = []
    for m, r in res.items():
        r4 = r.reindex([c for c in CANCERS_B if c in r.index])
        rows.append(dict(model=m, n_cancers=len(r4), n_ratio_ge_1_5=int((r4.ratio >= 1.5).sum()), ratios=";".join(f"{c}:{v:.2f}" for c, v in r4.ratio.items())))
    pd.DataFrame(rows).to_csv(B.STAGEB / "B3" / f"summary_psi{sfx}.csv", index=False)
    med = {m: pd.read_csv(d / "coupling.csv").groupby("unit").coupling.median() for m, d in (("E0", d0), ("E1_est", d1))}
    t = pd.DataFrame(med).dropna()
    rho = spearmanr(t.E0, t.E1_est)[0]
    t.assign(rho_spearman=rho).to_csv(B.STAGEB / "B3" / f"summary_c_medians{sfx}.csv")
    print(pd.DataFrame(rows).to_string(index=False), "\n", t.round(3).to_string(), f"\nSpearman rho (E0 vs E1_est, {len(t)} compartments): {rho:.3f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=("a440", "a447", "summary"), required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--extra-poisson", choices=("none", "estimate"))
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    if args.part == "summary":
        return summary(args.check)
    if args.extra_poisson is None:
        ap.error("--extra-poisson required")
    out = B.setup(args, "B3")
    {"a440": run_a440, "a447": run_a447}[args.part](args, out)


if __name__ == "__main__":
    main()
