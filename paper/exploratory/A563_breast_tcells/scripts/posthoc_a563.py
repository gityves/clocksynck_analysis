"""A563, post hoc: tissue cells of the 45 donors of the second atlas (positive control), fibroblasts thinned to the T cells' counts, and how often
the first atlas, cut to the size of the second, gives no pattern at all. Output: ../output/posthoc.csv"""
import warnings

import a563 as C
import numpy as np
import pandas as pd
import power_a563 as P
from clocksync._core.pattern import likelihood_test
from joblib import Parallel, delayed

warnings.simplefilter("ignore")
A = C.A
cells, _, _ = C.second_atlas("T")
tissue = C.B.genome_table("breast_hbca_genome")[0].assign(stratum="reed")
rows = []
for k, x in tissue[tissue.donor.isin(cells.donor)].groupby("compartment"):
    r = likelihood_test(x.reset_index(drop=True), A.W, 1000, np.random.default_rng(1))
    rows.append(dict(what=k, donors=len(x), LR=r["LR"], p=r["p"]))
f, target = tissue[(tissue.compartment == "breast:fibroblast_stromal") & tissue.donor.isin(cells.donor)].reset_index(drop=True), cells[A.CLOCK].sum(axis=1).median()
found = [likelihood_test(A.thin(f, target, np.random.default_rng(i)), A.W, 200, np.random.default_rng(i))["p"] < 0.05 for i in range(100)]
rows.append(dict(what="fibroblasts thinned to the T cells' counts: share found", donors=len(f), LR=np.nan, p=np.mean(found)))


def first(counts, k, seed):
    rng = np.random.default_rng([563, seed])
    x = k.iloc[rng.choice(len(k), len(counts), replace=False)].reset_index(drop=True)
    x = x[x.groupby("stratum").donor.transform("size") > 1].reset_index(drop=True)
    total = x[A.CLOCK].to_numpy(float).sum(1)
    keep = np.minimum(1, rng.choice(counts, len(x)) / np.maximum(total, 1))
    x[A.CLOCK] = rng.binomial(np.round(x[A.CLOCK].to_numpy(float)).astype(int), keep[:, None])
    return likelihood_test(x.assign(depth=x.depth.to_numpy(float) * keep), A.W, 0, None)["LR"]


pb, _ = P.data.load("organ_breast")
k = pb[pb.compartment.isin(["breast:CD4_T", "breast:CD8_T"])].groupby(["donor", "stratum"])[[*A.CLOCK, "depth"]].sum().reset_index()
lr = np.array(Parallel(n_jobs=8)(delayed(first)(cells[A.CLOCK].sum(axis=1).to_numpy(float), k, i) for i in range(1000)))
rows.append(dict(what="first atlas at this size: median LR', share at 0", donors=len(cells), LR=np.median(lr), p=np.mean(lr <= 1e-9)))
out = pd.DataFrame(rows)
out.to_csv(C.OUT / "posthoc.csv", index=False)
print(out.round(3).to_string())
