"""Audit Part 2.5: the gate's pairing null with index arithmetic (a prototype to measure the gain, not a patch).

`Study.gate` rebuilds, for every permutation, the cross-covariance of every compartment pair through pandas Series
look-ups and `Index.intersection` (`_core/study.py:45-62, 189-191`), then projects each 14 x 14 matrix on the clock
plane. Two facts make a permutation almost free:
  1. a pairing permutation shuffles resection labels within each intercept group of a compartment
     (`controls.shuffle_pairing`), so the resections a pair shares do not change, only which row carries each label;
  2. ||P C P||^2 = ||B' C B||^2 with B an orthonormal basis of the rank-2 clock plane, so every row can be projected
     once (rows x 2) and each pair costs a 2 x 2 product.
The prototype draws the same permutations as `Study.gate` (same rng calls through `shuffle_pairing`), checks that the
null statistic agrees draw by draw, and times both, on the clock waveform and on one matched gene set.

    python proto_gate_index.py   ->  output/profile/proto_gate_index.csv
"""

import importlib
import time
import warnings

import numpy as np
import pandas as pd

from common import ANCHORS, OUT, WF, big
from clocksync._core.controls import shuffle_pairing
from clocksync._core.study import _centre, _cross_covariances, centred_log_fraction, plane
from clocksync.config import limit_threads
from clocksync.dataset import Dataset

C = importlib.import_module("clocksync.compass")
N_PERM = 20


def original_null(st, n_perm, seed, min_shared=5):
    """`Study.gate`'s pairing null, as written (`_core/study.py:185-191`)."""
    rng = np.random.default_rng(seed)
    y = centred_log_fraction(st.counts, st.depth)
    P0 = plane(st.waveform)
    cc = lambda Cs: sum(np.sum((P0 @ Cm @ P0) ** 2) for Cm in Cs)
    return np.array([cc(_cross_covariances(y, shuffle_pairing(st.resection, st.group, rng), st.compartment,
                                           st.stratum, min_shared)) for _ in range(n_perm)])


def indexed_null(st, n_perm, seed, min_shared=5):
    """The same null with pairs, shared resections and the plane basis computed once."""
    rng = np.random.default_rng(seed)
    y = centred_log_fraction(st.counts, st.depth)
    Xc = st.waveform.X - st.waveform.X.mean(0)
    yB = y @ np.linalg.qr(Xc)[0]  # rows x 2: coordinates in the clock plane
    uniq = pd.Index(pd.unique(st.resection))
    codes = uniq.get_indexer(st.resection)
    comps = sorted(np.unique(st.compartment))
    rows = {k: np.flatnonzero(st.compartment == k) for k in comps}
    pairs = []
    for a in range(len(comps)):
        for b in range(a + 1, len(comps)):
            sh = np.intersect1d(codes[rows[comps[a]]], codes[rows[comps[b]]])
            if len(sh) >= min_shared:
                pairs.append((comps[a], comps[b], sh))
    one_stratum = len(np.unique(st.stratum)) == 1

    def stat(lab):
        inv = {}
        for k in comps:
            m = np.full(len(uniq), -1)
            m[lab[rows[k]]] = rows[k]
            inv[k] = m
        tot = 0.0
        for ka, kb, sh in pairs:
            ia, ib = inv[ka][sh], inv[kb][sh]
            if one_stratum:
                dof = len(sh) - 1
                A, Bm = yB[ia] - yB[ia].mean(0), yB[ib] - yB[ib].mean(0)
            else:
                q = st.stratum[ia]
                dof = len(sh) - len(np.unique(q))
                A, Bm = _centre(yB[ia], q), _centre(yB[ib], q)
            if dof >= 1:
                tot += float(np.sum((A.T @ Bm / dof) ** 2))
        return tot

    return np.array([stat(uniq.get_indexer(shuffle_pairing(st.resection, st.group, rng))) for _ in range(n_perm)])


def main():
    limit_threads(1)
    out = OUT / "profile"
    out.mkdir(exist_ok=True)
    t, donors = big(150, 30, 1500)
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sets, _ = C._gene_sets(t, WF, 20, 0)
        keep = set(WF.genes) | {g for ws in sets.values() for w in ws for g in w.genes}
        tt = t[[c for c in t.columns if c in keep or c in ("donor", "compartment", "depth")]]
        for name, w in (("clock", WF), ("matched set 0", sets["matched"][0])):
            st = Dataset(tt, anchors=list(ANCHORS), donors=donors, waveform=w).study
            t0 = time.time()
            a = original_null(st, N_PERM, 0)
            t1 = time.time()
            b = indexed_null(st, N_PERM, 0)
            t2 = time.time()
            rng, uniq = np.random.default_rng(0), pd.Index(pd.unique(st.resection))
            for _ in range(N_PERM):  # the permutation draw alone (string labels, as `shuffle_pairing` returns them)
                uniq.get_indexer(shuffle_pairing(st.resection, st.group, rng))
            t3 = time.time()
            rows.append(dict(waveform=name, n_perm=N_PERM, original_s_per_perm=(t1 - t0) / N_PERM,
                             indexed_s_per_perm=(t2 - t1) / N_PERM, speedup=(t1 - t0) / (t2 - t1),
                             draw_only_s_per_perm=(t3 - t2) / N_PERM,
                             max_rel_diff=float(np.max(np.abs(a - b) / np.abs(a)))))
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "proto_gate_index.csv", index=False)
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
