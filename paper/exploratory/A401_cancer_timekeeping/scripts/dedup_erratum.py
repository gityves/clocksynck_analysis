"""Erratum 2026-12-01 (ledger gap 12): patients that enter the A401 pool twice. NO CLOCK STATISTIC is computed here.

  identity  genome-wide expression identity of the pooled pseudobulks (A441 cache of the A401 pool as deduplicated before the
            erratum: malignant / tumour-epithelium and fibroblast compartments). Per patient and compartment: the best
            Pearson r (log CPM, genes with mean log CPM > 1, centred over patients) with a patient of ANOTHER source and with
            a patient of its own source; a pair is flagged when the two are mutual cross-source nearest neighbours with r
            above the 99th percentile of the within-source best r. The flags are compared with the origin keys of the fixed
            deduplication (`a401.origin_key`)                                -> output/dedup_erratum/identity_{pairs,summary}.csv
  pool      the A401 pool rebuilt with the fixed deduplication (`a401.pool_sources`), compared with the pre-erratum pool:
            the only difference must be the removed copies                   -> output/dedup_erratum/pool/{dedup,pool_diff}.csv
  compare   old (snapshot) against new (rerun) values of every table of the rerun chain -> output/dedup_erratum/compare.csv
  usage     which output tables name a removed copy: the pre-erratum snapshot (A401-A453) and the A401-family outputs that are
            not rerun (A402-A426, A444, A445, A436 cancer)                    -> usage.csv

    python dedup_erratum.py --stage identity|pool|usage|compare [--snapshot DIR]       (pool: paper/common/run.sh, ~30 min)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import a401 as U  # noqa: E402

OUT = U.OUT / "dedup_erratum"
SNAP = U.DATA / "_snapshots" / "a401_pre_dedup_2026-12-01"


def old_cache(snapshot):
    """The pre-erratum A441 cache (in place until the snapshot is taken, then in the snapshot)."""
    for c in (U.OUT / "a441" / "cache", Path(snapshot) / "A401_cancer_timekeeping" / "a441" / "cache"):
        if (c / "donors.csv").exists() and (c / "dedup.csv").exists() and "re-published" not in (c / "dedup.csv").read_text():
            return c
    raise FileNotFoundError("pre-erratum A441 cache not found")


def stage_identity(args):
    cache = old_cache(args.snapshot)
    donors = pd.read_csv(cache / "donors.csv").set_index("donor")
    names = {}
    for s in U.RU_SAMPLES:
        t = pd.read_csv(U.CEN / f"{s}_donors.csv", usecols=["donor", "src_sample_name"])
        names.update(zip(t.donor, t.src_sample_name.astype(str)))
    okey = {d: U.origin_key(r.source, r.id, names.get(d, "")) for d, r in donors.iterrows()}
    pairs, summ = [], []
    for k in ("mal", "fib"):
        fs = [pd.read_parquet(f) for f in sorted(cache.glob(f"{k}_*.parquet"))]
        genes = sorted(set.intersection(*[set(f.columns[4:]) for f in fs]))
        F = pd.concat([f[["donor", *genes]] for f in fs], ignore_index=True).set_index("donor")
        X = F.to_numpy(float)
        X = np.log1p(X / X.sum(1, keepdims=True) * 1e6)
        X = X[:, X.mean(0) > 1]
        X -= X.mean(0)
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        R = X @ X.T
        src = donors.source.reindex(F.index).to_numpy()
        same = src[:, None] == src[None, :]
        Rx, Rw = np.where(same, -np.inf, R), np.where(same, R, -np.inf)
        np.fill_diagonal(Rw, -np.inf)
        bx, ax, bw = Rx.max(1), Rx.argmax(1), Rw.max(1)
        q99 = float(np.quantile(bw[np.isfinite(bw)], 0.99))
        ids = F.index.to_numpy()
        for i in range(len(ids)):
            j = ax[i]
            if i < j and ax[j] == i:  # mutual cross-source nearest neighbours
                second = np.sort(Rx[i][np.isfinite(Rx[i])])[-2] if np.isfinite(Rx[i]).sum() > 1 else np.nan
                pairs.append(dict(compartment=k, donor_a=ids[i], donor_b=ids[j], cancer_a=donors.cancer[ids[i]],
                                  cancer_b=donors.cancer[ids[j]], r=R[i, j], r_second_a=second, within_q99=q99,
                                  flagged=bool(R[i, j] > q99), same_origin_key=okey[ids[i]] == okey[ids[j]]))
        summ.append(dict(compartment=k, patients=len(ids), genes=int(X.shape[1]), within_best_median=float(np.median(bw[np.isfinite(bw)])),
                         within_best_q99=q99, within_best_max=float(bw[np.isfinite(bw)].max()),
                         cross_best_median=float(np.median(bx)), cross_best_q90=float(np.quantile(bx, 0.9))))
    P = pd.DataFrame(pairs).sort_values(["flagged", "r"], ascending=False)
    OUT.mkdir(parents=True, exist_ok=True)
    P.to_csv(OUT / "identity_pairs.csv", index=False)
    pd.DataFrame(summ).to_csv(OUT / "identity_summary.csv", index=False)
    # every origin-key duplicate of the old pool, with its best identity evidence
    dk = pd.Series(okey).rename("okey").reset_index().rename(columns={"index": "donor"})
    dup = dk[dk.okey.duplicated(keep=False)]
    U.log(f"origin-key duplicates in the pre-erratum pool: {len(dup)} records, {dup.okey.nunique()} patients")
    U.log("summary\n" + pd.DataFrame(summ).round(3).to_string(index=False))
    U.log("mutual pairs above within-source q99 or with the same origin key\n"
          + P[P.flagged | P.same_origin_key].round(4).to_string(index=False))


def stage_pool(args):
    out = OUT / "pool"
    out.mkdir(parents=True, exist_ok=True)
    old = pd.read_csv(old_cache(args.snapshot) / "donors.csv")
    frames, donors, _ = U.pool_sources(args, out)
    rem = pd.read_csv(out / "dedup.csv")
    new_removed = set(rem.removed.dropna()) - set(pd.read_csv(old_cache(args.snapshot) / "dedup.csv").removed.dropna())
    diff = pd.concat([old[~old.donor.isin(donors.donor)].assign(change="removed"),
                      donors[~donors.donor.isin(old.donor)].assign(change="added")], ignore_index=True)
    diff["by_erratum"] = diff.donor.isin(new_removed)
    diff.to_csv(out / "pool_diff.csv", index=False)
    U.log(f"pool: old {old.donor.nunique()} patients, new {donors.donor.nunique()}; removed by the erratum {len(new_removed)}; "
          f"other changes {int((~diff.by_erratum).sum())}")
    U.log("\n" + diff[["donor", "source", "cancer", "change", "by_erratum"]].to_string(index=False))


# (amendment, table relative to its root, key columns); roots: 'a401' = A401 output, 'a427' / 'a448' = their own output folders
TABLES = [
    ("A401", "power/counts.csv", ["cancer"]),
    ("A401", "power/decidability.csv", ["readout"]),
    ("A401", "score/per_cancer.csv", ["cancer", "readout"]),
    ("A401", "score/h401.csv", ["readout", "set", "hypothesis"]),
    ("A423", "a423/score/per_cancer.csv", ["cancer", "readout", "target"]),
    ("A423", "a423/score/h423.csv", ["hypothesis", "readout"]),
    ("A440", "a440/decomposition.csv", ["cancer", "compartment"]),
    ("A441", "a441/power/decision.csv", None),
    ("A441", "a441/score/tests.csv", ["hypothesis", "unit", "readout", "covariate"]),
    ("A441", "a441/score/per_cancer.csv", ["unit", "readout", "covariate", "cancer"]),
    ("A441", "a441/resid/tests.csv", ["unit", "covariate"]),
    ("A446", "a446/power/decision.csv", ["radius"]),
    ("A447", "a447/power/decision.csv", ["hypothesis"]),
    ("A447", "a447/score/tests.csv", ["hypothesis", "unit", "readout"]),
    ("A447", "a447/score/matrix.csv", ["cancer", "unit", "readout"]),
    ("A447", "a447/score/h2.csv", ["hypothesis"]),
    ("A447", "a447/score/h3.csv", ["hypothesis"]),
    ("A448", "a448:estimates.csv", ["estimate", "bulk", "single_cell"]),
    ("A448", "a448:companions.csv", ["family", "bulk", "single_cell"]),
    ("A453", "a453/power/decision.csv", ["hypothesis"]),
    ("A453", "a453/score/tests.csv", ["hypothesis", "statistic", "readout"]),
    ("A453", "a453/score/families.csv", ["family", "readout"]),
    ("A453", "a453/score/pairs.csv", ["cancer", "organ", "readout"]),
    ("A427", "a427:h427.csv", ["hypothesis"]),
    ("A427", "a427:per_readout.csv", ["readout"]),
    ("A427", "a427:per_cancer.csv", ["readout", "cancer"]),
]


def table_paths(rel, snapshot):
    snap = Path(snapshot)
    if rel.startswith("a427:"):
        return snap / "A427_cancer_meta" / "output" / rel[5:], U.EXP / "A427_cancer_meta" / "output" / rel[5:]
    if rel.startswith("a448:"):
        sub = Path("A428_clock_levels_stress_cn") / "output" / "a448" / rel[5:]
        return snap / sub, U.EXP / sub
    return snap / "A401_cancer_timekeeping" / rel, U.OUT / rel


def stage_compare(args):
    """Old (snapshot) against new (rerun) values of every table of the rerun chain, long form: one row per key x column."""
    rows = []
    for amd, rel, keys in TABLES:
        po, pn = table_paths(rel, args.snapshot)
        if not (po.exists() and pn.exists()):
            U.log(f"missing: {rel} (old {po.exists()}, new {pn.exists()})")
            continue
        o, n = pd.read_csv(po), pd.read_csv(pn)
        keys = keys or [o.columns[0]]
        for t in (o, n):
            t[keys] = t[keys].astype(str)
        m = o.merge(n, on=keys, how="outer", suffixes=("_old", "_new"), indicator=True)
        for col in [c for c in o.columns if c in n.columns and c not in keys]:
            for _, r in m.iterrows():
                a, b = r[f"{col}_old"], r[f"{col}_new"]
                num = isinstance(a, (int, float, np.number)) and isinstance(b, (int, float, np.number))
                same = (pd.isna(a) and pd.isna(b)) or (np.isclose(a, b, rtol=0, atol=1e-9) if num else str(a) == str(b))
                rows.append(dict(amendment=amd, table=rel, key="|".join(str(r[k]) for k in keys), column=col, old=a, new=b,
                                 delta=b - a if num else np.nan, changed=not same, presence=r["_merge"]))
    C = pd.DataFrame(rows)
    C.to_csv(OUT / "compare.csv", index=False)
    ch = C[C.changed]
    U.log(f"compare: {len(C)} values, {len(ch)} changed; per table:\n"
          + C.groupby("table").changed.agg(["size", "sum"]).to_string())


def stage_usage(args):
    """Output tables of the pre-erratum snapshot that name a removed copy (by donor string)."""
    rem = pd.read_csv(OUT / "pool" / "dedup.csv")
    rem = rem[rem.reason.astype(str).str.startswith("re-published")]
    keys = set(rem.removed) | {d.split("|", 1)[1] for d in rem.removed}  # donor strings and their study-unique patient ids
    rows = []
    snap = Path(args.snapshot)
    moved = {p.name for p in (snap / "A401_cancer_timekeeping").iterdir()}
    files = [(snap, f) for f in sorted(snap.rglob("*.csv*"))]
    files += [(U.OUT.parents[1], f) for d in sorted(U.OUT.iterdir()) if d.is_dir() and d.name not in moved | {"dedup_erratum", "cache"}
              for f in sorted(d.rglob("*.csv*"))]  # the other A401-family outputs (A402-A426, A444, A445), not rerun
    files += [(U.EXP, f) for f in sorted((U.EXP / "A436_gc_synchronisation" / "output").rglob("*.csv*"))]
    for root, f in files:
        try:
            t = pd.read_csv(f, low_memory=False)
        except Exception:  # noqa: BLE001
            continue
        for col in t.columns:
            if not pd.api.types.is_numeric_dtype(t[col]):
                hit = t[col].astype(str).isin(keys)
                if hit.any():
                    rows.append(dict(file=str(f.relative_to(root)), snapshot=root == snap, column=col, rows=int(hit.sum()),
                                     copies=int(t.loc[hit, col].nunique())))
    pd.DataFrame(rows).to_csv(OUT / "usage.csv", index=False)
    U.log("\n" + pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("identity", "pool", "usage", "compare"), required=True)
    ap.add_argument("--snapshot", default=str(SNAP))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--genome-jobs", type=int, default=2)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    U.limit_threads(4)
    {"identity": stage_identity, "pool": stage_pool, "usage": stage_usage, "compare": stage_compare}[a.stage](a)
