"""A577 follow-up (descriptive): do the organs of the other GTEx donor groups meet both pattern conditions (LR', then the arms test)?

    python groups.py [--jobs 8]      # output/groups.csv (one row per group and tissue, aggregates only)
"""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A558_group_baselines/scripts")]
import a577 as T  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

A, B = T.A, T.B


def labels():
    import a558
    from common import gtex
    data, o = a558.design("brain_death")
    g = o["groups"]
    if isinstance(g, str):
        d = o.get("donors")
        g = d[g] if d is not None and g in d else data.drop_duplicates("donor").set_index("donor")[g]
    g = pd.Series(g).dropna()
    g.index = g.index.astype(str)
    g = g[g.isin([*o["levels"], o["baseline"]])].astype(str)
    _, don = gtex.load(hardy=(3, 4), require_tod=False)
    slow = pd.Series("slow deaths (Hardy 3-4)", index=don.index.astype(str))
    return [g, slow]


def tissue_rows(tissue, k, groups):
    from common import gtex
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    pb, _ = gtex.load(tissues=[tissue], hardy=(0, 1, 2, 3, 4), genes="all", require_tod=False)
    ref, rows = [c for c in pb.columns if c not in A.META and c not in A.GENES], []
    for g in groups:
        for j, name in enumerate(sorted(g.unique())):
            q = pb[pb.donor.isin(g.index[g == name])]
            if len(q) < 25:
                continue
            z = np.zeros(len(q), int)
            raw = np.log(np.maximum(q[A.GENES].to_numpy(float), 0.5) / q.depth.to_numpy(float)[:, None])
            a, _, _ = A.offset_from(q[ref], q.depth, raw.mean(0), z)
            y = A.centre(raw - a[:, None], z)[0]
            rows.append(dict(group=name, tissue=tissue, samples=len(q), **B.everything(y, z, np.random.default_rng([577, k, j]), 199, ("U1",))))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    import anndata as ad
    from common import gtex
    h = ad.read_h5ad(gtex.LABELLED, backed="r")
    names = sorted(t for t in h.obs.tissue.astype(str).unique() if not t.startswith("Cells -"))
    h.file.close()
    g = labels()
    print([x.value_counts().to_dict() for x in g], flush=True)
    d = pd.DataFrame(sum(Parallel(a.jobs)(delayed(tissue_rows)(t, k, g) for k, t in enumerate(names)), []))
    d = d[["group", "tissue", "samples", "U1_gene", "U1_shape", "LR_alone", "V3", "sequence", "r_cross"]].sort_values(["group", "tissue"])
    d.to_csv(T.OUT / "groups.csv", index=False)
    print(pd.crosstab(d.group, d.V3))
    print(d[d.V3 != "clock"].round(3).to_string())
