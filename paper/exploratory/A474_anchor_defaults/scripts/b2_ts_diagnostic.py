"""Tabula Sapiens host diagnostic (A474 B2 failure): which anchors move the couplings? n_boot=0, seed 0."""
import sys, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import pandas as pd, numpy as np
from scipy.stats import spearmanr
import b_regression as B
S = B._setup()
from clocksync.anchors import family_of
b1 = pd.read_csv(B.OUT / "b1_anchors.csv"); r = b1[b1.target == "tabula_sapiens"].iloc[0]
new, learned = r.new_checked.split(";"), r.learned.split(";")
IMM = ("blood:", "bone marrow:", "lymph node:", "spleen:")
hosts = {"learned": learned, "new": new,
         "new_minus_immune_organs": [a for a in new if not a.startswith(IMM)],
         "new_minus_myeloid": [a for a in new if family_of(a) != "myeloid"],
         "new_minus_both": [a for a in new if not a.startswith(IMM) and family_of(a) != "myeloid"]}
T = S.Target("tabula_sapiens")
out = []
for h, anc in hosts.items():
    t0 = time.time()
    t = T.dataset(anchors=anc).fit(n_boot=0, gate=False, seed=0).table
    out.append(t[["coupling", "offset_h"]].assign(host=h, anchor=lambda x: x.index.isin(anc)))
    print(h, len(anc), f"{time.time()-t0:.0f}s", flush=True)
d = pd.concat(out).rename_axis("compartment").reset_index()
d.to_csv(str(B.OUT / "b2_ts_diagnostic.csv"), index=False)
w = d.pivot_table(index="compartment", columns="host", values="coupling")
a = d.pivot_table(index="compartment", columns="host", values="anchor").astype(bool)
for h in hosts:
    if h == "learned": continue
    m = ~(a[h] | a["learned"]); x = w.loc[m, [h, "learned"]].dropna()
    fam = pd.Series([family_of(k) for k in w.index], index=w.index)
    sv = w.loc[fam.isin(["fibroblast_stromal","endothelial","mural"]), h].median(); ly = w.loc[fam == "lymphocyte", h].median()
    print(f"{h}: n anchors {a[h].sum()}, Spearman c vs learned {spearmanr(x[h], x['learned']).statistic:.3f} (n {len(x)}), median c SV {sv:.2f} / lymphocyte {ly:.2f}")
