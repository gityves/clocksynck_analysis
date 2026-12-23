"""POST HOC (2026-12-23, after A576): the same-organ interval over 200 random splits, by group size; permutation p of the contrast beside it;
raw slope of the swaps (pairs averaged over splits, no noise correction)."""
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
import a576 as A

pb, donors = A.G.load()
pb = pb[~pb.compartment.isin(A.NOT_SOLID)]
everyone = np.sort(donors.index.intersection(pb.donor.unique()))


def one(x, organs, s, perm):
    A.limit_threads(1); A.warnings.filterwarnings("ignore")
    d = np.sort(x.donor.unique())
    lab = pd.Series(np.where(np.random.default_rng([576, 7, s]).permutation(len(d)) % 2, "case", "control"), index=d)
    t = A.cs.Dataset(x, anchors=organs).contrast(lab, levels=("control", "case"), targets=organs, n_perm=perm, n_boot=200).table
    return t[["offset_diff_h", "se_offset_diff_h", "p_offset", "donors_case", "c_control", "c_case"]].assign(split=s).rename_axis("organ").reset_index()


R = []
for name, w, half in (("all hours, half the persons", "all hours", True), ("all hours, everyone", "all hours", False), ("08-18 h", "08-18 h", False)):
    a, b = A.WINDOWS[w]
    inside = donors.index[(donors.tod >= a) & (donors.tod < b)]
    n = pb[pb.donor.isin(inside)].groupby("compartment").donor.nunique()
    organs = sorted(n.index[n >= A.MIN_DONORS[w]])
    x = pb[pb.compartment.isin(organs) & pb.donor.isin(inside)]
    def part(s):
        if not half:
            return x
        return x[x.donor.isin(everyone[np.random.default_rng([576, 8, s]).permutation(len(everyone)) % 2 == 0])]
    r = pd.concat(Parallel(12)(delayed(one)(part(s), organs, s, 200) for s in range(200))).assign(design=name)
    R.append(r)
    ok = r.offset_diff_h.abs() <= A.Z95 * r.se_offset_diff_h
    by = ok.groupby(r.split).mean()
    print(name, "per arm", r.donors_case.median(), "SE", round(r.se_offset_diff_h.median(), 2), "SD of read", round(r.offset_diff_h.std(), 2), "| cover", round(ok.mean(), 3), "+-", round(by.std() / np.sqrt(len(by)), 3),
          "| p<0.05", round((r.p_offset < .05).mean(), 3), "| worst organs", ok.groupby(r.organ).mean().sort_values().head(4).round(2).to_dict(), flush=True)
pd.concat(R).to_csv(A.OUT / "posthoc_same_organ.csv", index=False)
q = A.table(A.OUT); q = q[q.kind == "swap"]
for w, v in q.groupby("window", sort=False):
    m = v.groupby(["organ", "other"])[["d", "true", "error"]].mean()
    print(w, "raw slope", round((m.d * m.true).sum() / (m.true ** 2).sum(), 2), "r", round(np.corrcoef(m.d, m.true)[0, 1], 2), "RMS error of pair means", round(np.sqrt((m.error ** 2).mean()), 2), "median", round(m.error.abs().median(), 2))
