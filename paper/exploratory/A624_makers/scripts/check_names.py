"""Are the gene names of every atlas on disk right? One number per atlas: correlation across genes of its mean log profile with the mean log profile of
GTEx (all tissues), and the rank of genes that every cell makes (housekeeping). An atlas whose names are shifted against its counts stands near 0.

    python check_names.py      # ../output/names.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.genes import canonical  # noqa: E402
from common.paths import DATA  # noqa: E402

HOUSE = ["ACTB", "GAPDH", "EEF1A1", "B2M", "RPLP0", "RPL13A", "TMSB4X", "FTH1", "FTL", "RPS18", "HSP90AB1", "TPT1", "UBC", "VIM", "PSAP"]

if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    ref = []
    for f in sorted((DATA / "a612_cache/gtex").glob("*.parquet"))[:60]:
        y = pd.read_parquet(f).drop(columns="#depth", errors="ignore").select_dtypes("number")
        y.columns = [canonical(c) for c in y.columns]
        ref.append(y.loc[:, ~y.columns.duplicated()].mean(0))
    ref = pd.concat(ref, axis=1).mean(axis=1)
    rows = []
    for f in sorted([*(DATA / "atlas_wg").glob("*/pseudobulk.h5ad"), *(DATA / "atlas").glob("*/pseudobulk.h5ad")]):
        a = ad.read_h5ad(f, backed="r")
        col = next((c for c in ("feature_name", "gene_name", "symbol") if c in a.var), None)
        names = pd.Index([canonical(str(g)) for g in (a.var[col] if col else a.var_names)])
        s = np.zeros(a.n_vars)
        for i in range(0, a.n_obs, 500):
            s += np.asarray(a.X[i:i + 500].sum(0)).ravel()
        v = pd.Series(s, index=names).groupby(level=0).sum()
        v = np.log(v / v.sum() * 1e6 + 1)
        g = v.index[v > 0].intersection(ref.index)
        q = v[g].rank(pct=True)
        rows.append(dict(atlas=f.parent.name, root=f.parents[1].name, rows=a.n_obs, genes=len(g), r=float(np.corrcoef(v[g], ref[g])[0, 1]), housekeeping_rank=float(q.reindex(HOUSE).median())))
        print(f"{rows[-1]['atlas']:34s} r {rows[-1]['r']:.2f}  housekeeping rank {rows[-1]['housekeeping_rank']:.2f}  genes {len(g)}", flush=True)
    pd.DataFrame(rows).sort_values("r").to_csv(HERE.parents[1] / "output/names.csv", index=False)
