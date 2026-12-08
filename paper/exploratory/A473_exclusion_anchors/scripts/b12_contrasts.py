"""A473 B1 and B2: anchors by exclusion against the learned A17 anchors on the 22 A20 disease contrasts (A22 design).

Hosts per contrast: `learned` (frozen A17 table, as A22), `exclusion` (`clocksync.anchors.exclusion`, then the A472
anchor check: failing anchors dropped when >= 3 remain) and `exclusion_myeloid` (secondary variant).
- B2: observed labels, every compartment a target, one contrast per host (200 permutations within the contrast's
  blocks, 100 bootstraps, seed 0): d, se_d, d*, p* per target and host.
- B1 sim (V17.3 design): the two learned anchors per contrast drawn as A22 (seed 4000 + i), the host-locked clock part
  damped to s = 0 in the cases by binomial thinning on the learned host (`power.damped`), 3 replicates; the same
  damped table read on every host, every compartment a target (200 permutations, no bootstrap).
- B1 null (V17.1 design): 10 random splits of the controls into pseudo-groups (pseudo-case share as A22), every
  compartment a target on every host.
Calls: p* < 0.05 and |d*| >= 0.2 (detected: d* <= -0.2).

    python b12_contrasts.py [--jobs 16] [--step b2 sim null] [--only NAME ...]
Outputs: output/b2_contrasts.csv, output/b1_sim.csv, output/b1_null.csv, output/hosts.csv.
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "results/extended_data/scripts/host_identity"))
sys.path.insert(0, str(PAPER / "results/figure_2/scripts/atlas_fits"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

OUT = HERE.parent / "output"
N_PERM, N_BOOT, D_MIN, N_SPLIT = 200, 100, 0.2, 10


def _setup():
    warnings.filterwarnings("ignore")
    from clocksync.config import limit_threads
    limit_threads(1)
    import compute_group_anchors as G
    return G


def hosts(name: str) -> tuple:
    """(Target, {host: anchors or None}, host table rows)."""
    G = _setup()
    from clocksync import anchors as A
    T = G.Target(name, None, 0)
    comps = sorted(T.pb.compartment.unique())
    out, rows = {"learned": G.anchor_sets(name)["learned"]}, []
    for host, my in (("exclusion", False), ("exclusion_myeloid", True)):
        anc, rule, tab = A.exclusion(comps, myeloid=my)
        chk = A.check(T.pb, anc, n_perm=200, seed=0) if len(anc) >= 2 else pd.DataFrame(columns=["fails"])
        fail = list(chk.index[chk.fails]) if len(chk) else []
        kept = [a for a in anc if a not in fail] if len(anc) - len(fail) >= 3 else anc
        out[host] = kept if len(kept) >= 3 else None
        rows.append(dict(contrast=name, host=host, n_compartments=len(comps), excluded=";".join(tab.index[tab.excluded]),
                         failing_check=";".join(fail), dropped=";".join(sorted(set(anc) - set(kept))),
                         anchors=";".join(kept), n_anchors=len(kept)))
    rows.append(dict(contrast=name, host="learned", n_compartments=len(comps),
                     anchors=";".join(out["learned"] or []), n_anchors=len(out["learned"] or [])))
    return T, out, rows


def _contrast(ds, T, labels, n_perm, n_boot, seed):
    c = ds.contrast(labels, levels=("control", "case"), n_perm=n_perm, n_boot=n_boot, blocks=T.blocks,
                    seed=seed).table
    keep = [x for x in ("d", "se_d", "p", "d_star", "p_star", "donors_control", "donors_case") if x in c]
    return c[keep].rename_axis("target").reset_index()


def b2_one(name):
    import clocksync as cs  # noqa: F401
    T, H, rows = hosts(name)
    res = []
    for host, anc in H.items():
        if anc is None:
            res.append(pd.DataFrame([dict(contrast=name, host=host, status="no anchor")]))
            continue
        try:
            res.append(_contrast(T.dataset(anchors=anc), T, T.labels, N_PERM, N_BOOT, 0).assign(contrast=name, host=host))
        except (ValueError, np.linalg.LinAlgError) as e:
            res.append(pd.DataFrame([dict(contrast=name, host=host, status=f"error: {str(e)[:80]}")]))
    print(name, "b2 done", flush=True)
    return pd.concat(res, ignore_index=True), rows


def sim_one(name, k, rep, i):
    import clocksync as cs
    from clocksync import power
    T, H, _ = hosts(name)
    rng = np.random.default_rng([i, 0, rep])
    ds = T.dataset(anchors=H["learned"])
    tab = power.damped(ds.study, T.labels, H["learned"], k, 0.0, rng, case="case")
    if tab is None:
        return pd.DataFrame([dict(contrast=name, damped=k, rep=rep, status="not damped")])
    tab = tab.rename(columns={"resection": "donor"})
    res = []
    for host, anc in H.items():
        if anc is None:
            continue
        try:
            d2 = cs.Dataset(tab, anchors=anc, donors=T.donors)
            res.append(_contrast(d2, T, T.labels, N_PERM, 0, int(rng.integers(1 << 30))).assign(
                contrast=name, host=host, damped=k, rep=rep))
        except (ValueError, np.linalg.LinAlgError) as e:
            res.append(pd.DataFrame([dict(contrast=name, host=host, damped=k, rep=rep, status=f"error: {str(e)[:80]}")]))
    print(name, k, rep, "sim done", flush=True)
    return pd.concat(res, ignore_index=True)


def null_one(name, split, seed):
    T, H, _ = hosts(name)
    lab = T.labels
    ctrl = lab.index[lab == "control"].to_numpy()
    n1 = int(min(round(len(ctrl) * (lab == "case").mean()), len(ctrl) // 2))
    rng = np.random.default_rng([seed, split])
    pick = set(rng.choice(ctrl, n1, replace=False))
    pseudo = pd.Series(np.where(np.isin(ctrl, list(pick)), "case", "control"), index=ctrl)
    res = []
    for host, anc in H.items():
        if anc is None:
            continue
        try:
            res.append(_contrast(T.dataset(anchors=anc), T, pseudo, N_PERM, 0, int(rng.integers(1 << 30))).assign(
                contrast=name, host=host, split=split))
        except (ValueError, np.linalg.LinAlgError) as e:
            res.append(pd.DataFrame([dict(contrast=name, host=host, split=split, status=f"error: {str(e)[:80]}")]))
    print(name, split, "null done", flush=True)
    return pd.concat(res, ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--step", nargs="*", default=["b2", "sim", "null"])
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--out", default=None, help="output folder (default output/)")
    a = ap.parse_args()
    global OUT
    OUT = Path(a.out) if a.out else OUT
    G = _setup()
    names = [n for n in G.CONTRASTS if a.only is None or n in a.only]
    OUT.mkdir(exist_ok=True)
    if "b2" in a.step:
        res = Parallel(n_jobs=a.jobs)(delayed(b2_one)(n) for n in names)
        pd.concat([r[0] for r in res], ignore_index=True).to_csv(OUT / "b2_contrasts.csv", index=False)
        pd.DataFrame([x for r in res for x in r[1]]).to_csv(OUT / "hosts.csv", index=False)
        print("b2 written", flush=True)
    if "sim" in a.step:
        jobs = []
        for i, n in enumerate(G.CONTRASTS):
            anc = G.anchor_sets(n)["learned"]
            if anc is None or n not in names:
                continue
            pick = np.random.default_rng(4000 + i).choice(anc, min(2, len(anc)), replace=False)
            jobs += [(n, k, r, i) for k in pick for r in range(3)]
        t = pd.concat(Parallel(n_jobs=a.jobs)(delayed(sim_one)(*j) for j in jobs), ignore_index=True)
        t.to_csv(OUT / "b1_sim.csv", index=False)
        print("sim written", flush=True)
    if "null" in a.step:
        t = pd.concat(Parallel(n_jobs=a.jobs)(delayed(null_one)(n, s, 1000 + G.CONTRASTS.index(n))
                                              for n in names for s in range(N_SPLIT)), ignore_index=True)
        t.to_csv(OUT / "b1_null.csv", index=False)
        print("null written", flush=True)


if __name__ == "__main__":
    main()
