"""A473 decision on fail: the learned A17 anchors minus the excluded families (`anchors.exclusion`), B1 (iii) null
false-call rate on the A20 contrasts where that set differs from the learned one (V17.1 design, 10 splits, same seeds
as `b12_contrasts.py`). Output: output/b1_null_learned_minus.csv.

    python b1_null_learned_minus.py [--jobs 8]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import b12_contrasts as B  # noqa: E402


def one(name, split, seed):
    G = B._setup()
    from clocksync import anchors as A
    T = G.Target(name, None, 0)
    learned = G.anchor_sets(name)["learned"]
    keep, _, _ = A.exclusion(learned)
    lab = T.labels
    ctrl = lab.index[lab == "control"].to_numpy()
    n1 = int(min(round(len(ctrl) * (lab == "case").mean()), len(ctrl) // 2))
    rng = np.random.default_rng([seed, split])
    pick = set(rng.choice(ctrl, n1, replace=False))
    pseudo = pd.Series(np.where(np.isin(ctrl, list(pick)), "case", "control"), index=ctrl)
    rng.integers(1 << 30)  # the learned host's draw in b12_contrasts (hosts in order learned, exclusion, ...)
    return B._contrast(T.dataset(anchors=keep), T, pseudo, B.N_PERM, 0, int(rng.integers(1 << 30))).assign(
        contrast=name, host="learned_minus_excluded", split=split, anchors=";".join(keep))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    G = B._setup()
    from clocksync import anchors as A
    names = [n for n in G.CONTRASTS if G.anchor_sets(n)["learned"] and
             len(A.exclusion(G.anchor_sets(n)["learned"])[0]) < len(G.anchor_sets(n)["learned"])]
    print("contrasts where learned minus excluded differs:", names, flush=True)
    t = pd.concat(Parallel(n_jobs=a.jobs)(delayed(one)(n, s, 1000 + G.CONTRASTS.index(n))
                                          for n in names for s in range(B.N_SPLIT)), ignore_index=True)
    t.to_csv(B.OUT / "b1_null_learned_minus.csv", index=False)
    c = (t.p_star < 0.05) & (t.d_star.abs() >= 0.2)
    print(f"null false-call rate {c.mean():.4f} over {len(t)} (compartment x split)", flush=True)


if __name__ == "__main__":
    main()
