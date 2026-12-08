"""A474 Part B: does the new compass anchor default (exclusion outside the CNS, learned A17 families in it) change
earlier results?

Steps (`--step`, default all):
- `anchors` (B1): for every target of the frozen A17 table, the new default (`anchors.resolve`, rule "auto", tissue =
  the target's A17 tissue group) before the data checks, then after them as compass applies them (stage-1 pattern,
  BH over compartments, 200 permutations; A472 `check`, 200 permutations; failing anchors dropped when >= 3 remain),
  against the frozen learned anchors. Also the compass "learned" rule on the full shipped table (for CNS targets the
  frozen anchors are leave-one-study-out). C3: the A473 GTEx organ anchors re-resolved with the current code.
- `healthy` (B2): healthy targets whose set changes, outside the CNS: `Dataset.fit` (200 bootstraps, seed 0, no gate)
  on the new and on the frozen host; coupling and offset per compartment.
- `contrasts` (B3): contrast targets whose set changes and that A473 B2 did not cover: `Dataset.contrast` (200
  permutations, 100 bootstraps, seed 0, blocks as A22) on both hosts; d, se_d, d*, p* per compartment.

    python b_regression.py [--jobs 6] [--step anchors healthy contrasts] [--only NAME ...]
Outputs (output/): b1_anchors.csv, b1_c3.csv, b2_healthy.csv, b3_contrasts.csv.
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
N_PERM, N_BOOT, ALPHA = 200, 200, 0.05
A473_B2 = ["ild_natri", "hlca_fibrotic", "dcm", "ckd_sc", "skin_ssc", "skin_ad", "myocarditis", "ia_crohn",
           "endometriosis", "AD_mssm", "AD_radc", "AD_seaad_dlpfc", "DLBD_mssm", "PD_mssm", "VaD_mssm", "pd",
           "SCZ_hbcc", "BD_hbcc", "SCZ_mssm", "islets_t2d", "DM_radc", "ASCVD_hbcc"]


def _setup():
    warnings.filterwarnings("ignore")
    from clocksync.config import limit_threads
    limit_threads(1)
    import _shared as S
    return S


def checked(T, anchors, seed=0):
    """compass's data checks on candidate anchors: stage-1 pattern drop, then the A472 rotation check."""
    from clocksync import anchors as A
    from clocksync import stages as G
    ds0 = T.dataset(anchors=None)
    pat = G.pattern(ds0.table, ds0.waveform, n_perm=N_PERM, seed=seed)
    shaped = pd.Series(G.bh(pat.p_C.to_numpy(float)) < ALPHA, index=pat.index)
    anc, notes = list(anchors), []
    bad = [a for a in anc if not shaped.get(a, False)]
    if bad and len(anc) - len(bad) >= 3:
        anc, notes = [a for a in anc if a not in bad], notes + [f"no pattern: {bad}"]
    if len(anc) >= 2:
        chk = A.check(ds0.table, anc, ds0.waveform, pattern=shaped, n_perm=N_PERM, seed=seed)
        no_edge = list(chk.index[chk.reason.str.contains("rotation")])
        if no_edge and len(anc) - len(no_edge) >= 3:
            anc, notes = [a for a in anc if a not in no_edge], notes + [f"no rotation edge: {no_edge}"]
    return anc, "; ".join(notes)


def anchors_one(name):
    S = _setup()
    from clocksync import anchors as A
    fz = S.frozen()
    f = fz[fz.target == name]
    comps, tissue, kind = f.compartment.tolist(), f.tissue.iloc[0], f.kind.iloc[0]
    learned = f.compartment[f.anchor.astype(bool)].tolist() if not str(f.status.iloc[0]).startswith("no anchor") else []
    new, rule, _ = A.resolve(comps, tissue=tissue)
    full, _, _ = A.resolve(comps, tissue=tissue, rule="learned")
    row = dict(target=name, kind=kind, tissue=tissue, n_compartments=len(comps), cns=A.cns_dataset(comps, tissue)[0],
               rule=rule, learned=";".join(learned), new=";".join(new), learned_full_table=";".join(full),
               same_before_checks=set(new) == set(learned))
    try:
        T = S.Target(name)
        fin, notes = checked(T, new) if len(new) >= 2 else (new, "")
        row.update(new_checked=";".join(fin), check_notes=notes, same_after_checks=set(fin) == set(learned),
                   n_donors=T.pb.donor.nunique())
    except Exception as e:  # noqa: BLE001 - a target that does not load is reported, not fatal
        row.update(new_checked="", check_notes=f"error: {str(e)[:120]}", same_after_checks=np.nan)
    print(name, "anchors done", flush=True)
    return row


def cached(step):
    """Run one target once: results kept in output/cache/<step>_<target>.csv (a restart skips finished targets)."""
    def wrap(f):
        def run(name, *args):
            path = OUT / "cache" / f"{step}_{name}.csv"
            if path.exists():
                return pd.read_csv(path)
            t = f(name, *args)
            path.parent.mkdir(exist_ok=True)
            t.to_csv(path, index=False)
            return t
        return run
    return wrap


@cached("healthy")
def healthy_one(name, new, learned):
    S = _setup()
    T = S.Target(name)
    res = []
    for host, anc in (("new", new), ("learned", learned)):
        try:
            t = T.dataset(anchors=anc).fit(n_boot=N_BOOT, gate=False, seed=0).table
            keep = [c for c in ("coupling", "coupling_lo", "coupling_hi", "offset_h", "offset_se_h", "z_abs") if c in t]
            res.append(t[keep].rename_axis("compartment").reset_index().assign(
                target=name, host=host, anchor=lambda x: x.compartment.isin(anc)))
        except (ValueError, np.linalg.LinAlgError) as e:
            res.append(pd.DataFrame([dict(target=name, host=host, status=f"error: {str(e)[:100]}")]))
    print(name, "healthy done", flush=True)
    return pd.concat(res, ignore_index=True)


@cached("contrast")
def contrast_one(name, new, learned):
    S = _setup()
    T = S.Target(name)
    res = []
    for host, anc in (("new", new), ("learned", learned)):
        try:
            c = T.dataset(anchors=anc).contrast(T.labels, levels=("control", "case"), n_perm=N_PERM, n_boot=100,
                                                blocks=T.blocks, seed=0).table
            keep = [x for x in ("d", "se_d", "p", "d_star", "p_star") if x in c]
            res.append(c[keep].rename_axis("compartment").reset_index().assign(
                target=name, host=host, anchor=lambda x: x.compartment.isin(anc)))
        except (ValueError, np.linalg.LinAlgError) as e:
            res.append(pd.DataFrame([dict(target=name, host=host, status=f"error: {str(e)[:100]}")]))
    print(name, "contrast done", flush=True)
    return pd.concat(res, ignore_index=True)


def c3_check():
    """The A473 C3 organ anchors (GTEx, 40 tissues) re-resolved with the current code."""
    from clocksync import anchors as A
    t = pd.read_csv(HERE.parents[1] / "A473_exclusion_anchors/output/c3_working_hours/anchors.csv")
    new, rule, _ = A.resolve(t.compartment.tolist())
    old = t.compartment[t.anchor].tolist()
    return pd.DataFrame([dict(tissues=len(t), anchors_a473=len(old), anchors_now=len(new), same=set(new) == set(old),
                              rule=rule)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--step", nargs="*", default=["anchors", "healthy", "contrasts"])
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args()
    S = _setup()
    OUT.mkdir(exist_ok=True)
    names = [n for n in pd.unique(S.frozen().target) if a.only is None or n in a.only]
    if "anchors" in a.step:
        b1 = pd.DataFrame(Parallel(n_jobs=a.jobs)(delayed(anchors_one)(n) for n in names))
        b1.to_csv(OUT / "b1_anchors.csv", index=False)
        c3_check().to_csv(OUT / "b1_c3.csv", index=False)
        print("b1 written", flush=True)
    b1 = pd.read_csv(OUT / "b1_anchors.csv").fillna({"new_checked": "", "learned": ""})
    split = lambda s: [x for x in str(s).split(";") if x]  # noqa: E731
    changed = b1[(b1.same_after_checks == False) & (b1.new_checked != "") & (b1.learned != "")]  # noqa: E712
    changed = changed[changed.target.isin(names)]
    if "healthy" in a.step:
        h = changed[(changed.kind == "healthy") & ~changed.cns.astype(bool)]
        t = pd.concat(Parallel(n_jobs=a.jobs, batch_size=1)(delayed(healthy_one)(r.target, split(r.new_checked), split(r.learned))
                                              for r in h.itertuples()), ignore_index=True)
        t.to_csv(OUT / "b2_healthy.csv", index=False)
        print("b2 written", flush=True)
    if "contrasts" in a.step:
        c = changed[(changed.kind == "contrast") & ~changed.target.isin(A473_B2)]
        t = pd.concat(Parallel(n_jobs=a.jobs, batch_size=1)(delayed(contrast_one)(r.target, split(r.new_checked), split(r.learned))
                                              for r in c.itertuples()), ignore_index=True)
        t.to_csv(OUT / "b3_contrasts.csv", index=False)
        print("b3 written", flush=True)


if __name__ == "__main__":
    main()
