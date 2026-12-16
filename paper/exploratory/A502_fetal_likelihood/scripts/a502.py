"""A502: stage-1 calls of the offset-corrected likelihood ratio (LR', A501) against signed C on the real fetal data.

The stage-1 tables of the A478 fetal rows (e2b_fetal: pooled heart, kidney, liver, lung; fetal_adrenal) are captured
exactly as compass passes them to its stage 1 (A478 loaders, paper mode, seed 0), by intercepting
`compass._pattern_stage`. C is recomputed with compass's call and checked against A478 pattern.csv; then LR' (both
nulls, 2,000 permutations each), LR' on the core loop and the A500 LR are scored.

    python a502.py            -> output/stage1.csv, output/check.csv, output/tests.csv
"""
from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from clocksync import stages as G
from clocksync.config import limit_threads

K = importlib.import_module("clocksync.compass")  # the module (clocksync.compass is also the function)

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP / "A478_full_rerun" / "scripts"))
sys.path.insert(0, str(EXP / "A500_pattern_likelihood" / "scripts"))
import rerun as R  # noqa: E402
from a500 import log_fractions, lr_test  # noqa: E402

OUT = HERE.parent / "output"
A478 = EXP / "A478_full_rerun" / "output"
N_PERM, SEED, ALPHA = 2000, 502, 0.05
TRIO = ("PER1", "PER2", "NR1D1")


class _Captured(Exception):
    pass


def capture(row: str) -> tuple[pd.DataFrame, object]:
    """The (table, waveform) compass hands to stage 1 for one A478 row."""
    got = {}

    def stop(t, data, wf, *a, **k):
        got["t"], got["wf"] = t.copy(), wf
        raise _Captured

    def run(name, data, *args, n_jobs=None, **kw):
        for k in ("mode", "seed", "out_dir", "verbose"):
            kw.pop(k, None)
        try:
            K.compass(data, *args, mode="paper", seed=0, n_jobs=1, **kw)
        except _Captured:
            pass

    orig, K._pattern_stage = K._pattern_stage, stop
    try:
        if row == "e2b_fetal":
            R.run = run
            R.e2b()
        else:
            m = R.a475("p1_fetal")
            m.run = run
            m.main()
    finally:
        K._pattern_stage = orig
    return got["t"], got["wf"]


def lr_prime(t: pd.DataFrame, wf, rng) -> dict:
    x, q = log_fractions(t, wf.genes)
    return lr_test(x - x.mean(1, keepdims=True), q, wf, N_PERM, rng)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows, checks = [], []
    for row in ("e2b_fetal", "fetal_adrenal"):
        t, wf = capture(row)
        pat = G.pattern(t, wf, n_perm=N_PERM, seed=0)  # compass's call
        ref = pd.read_csv(A478 / row / "pattern.csv", index_col="compartment")
        for k in pat.index:
            checks.append(dict(run=row, compartment=k, C=pat.C[k], C_a478=ref.C[k], p_C=pat.p_C[k],
                               p_C_a478=ref.p_C[k], same=bool(np.isclose(pat.C[k], ref.C[k])
                                                               and np.isclose(pat.p_C[k], ref.p_C[k]))))
        if not all(c["same"] for c in checks if c["run"] == row):
            pd.DataFrame(checks).to_csv(OUT / "check.csv", index=False)
            raise SystemExit(f"{row}: recomputed C differs from A478; nothing scored")
        core = wf.drop(list(TRIO))
        for i, (k, tk) in enumerate(t.groupby("compartment", sort=True)):
            new = lr_prime(tk, wf, np.random.default_rng([SEED, i, 0]))
            cor = lr_prime(tk, core, np.random.default_rng([SEED, i, 1]))
            x, q = log_fractions(tk, wf.genes)
            old = lr_test(x, q, wf, N_PERM, np.random.default_rng([SEED, i, 2]))
            rows.append(dict(run=row, compartment=k, n=len(tk), C=ref.C[k], p_C_adj=ref.p_C_adj[k],
                             call_C=ref.pattern[k] == "clock-shaped",
                             lr2=new["lr"], p2_gene=new["p_gene"], p2_shape=new["p_shape"],
                             lr2_core=cor["lr"], p2_core=max(cor["p_gene"], cor["p_shape"]),
                             lr=old["lr"], p_lr=max(old["p_gene"], old["p_shape"])))
    pd.DataFrame(checks).to_csv(OUT / "check.csv", index=False)
    d = pd.DataFrame(rows)
    d["p2"] = d[["p2_gene", "p2_shape"]].max(1)
    d["p2_adj"] = d.groupby("run").p2.transform(lambda p: G.bh(p.to_numpy(float)))
    d["call_LR2"] = d.p2_adj < ALPHA
    d.to_csv(OUT / "stage1.csv", index=False)
    agree = bool((d.call_LR2 == d.call_C).all())
    pd.DataFrame([dict(test="H502.1", stat="calls agreeing", value=int((d.call_LR2 == d.call_C).sum()),
                       of=len(d), passes=agree)]).to_csv(OUT / "tests.csv", index=False)
    print(d.round(4).to_string(index=False))
    print("H502.1", "PASS" if agree else "FAIL")


if __name__ == "__main__":
    limit_threads(1)
    main()
