"""Tabula Sapiens noise floor: how much do couplings move when a host loses random anchors? stability of each host."""
import sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import pandas as pd, numpy as np
from scipy.stats import spearmanr
import b_regression as B
S = B._setup()
b1 = pd.read_csv(B.OUT / "b1_anchors.csv"); r = b1[b1.target == "tabula_sapiens"].iloc[0]
new, learned = r.new_checked.split(";"), r.learned.split(";")
T = S.Target("tabula_sapiens")
fit = lambda anc: T.dataset(anchors=anc).fit(n_boot=0, gate=False, seed=0).table.coupling
base = {"learned": fit(learned), "new": fit(new)}
for h, anc in (("learned", learned), ("new", new)):
    st = T.dataset(anchors=anc).stability(n_boot=100, seed=0)
    print(h, "stability:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in st.items() if not hasattr(v, "shape")}, flush=True)
rng = np.random.default_rng(0)
for h, anc, k in (("learned", learned, 9), ("new", new, 25), ("new", new, 18)):
    rhos = []
    for _ in range(8):
        sub = list(rng.choice(anc, k, replace=False))
        c = fit(sub)
        m = [x for x in c.index if x not in anc]  # non-anchors of the full host
        x = pd.concat([c[m], base[h][m]], axis=1).dropna()
        rhos.append(spearmanr(x.iloc[:, 0], x.iloc[:, 1]).statistic)
    print(f"{h}: {k} of {len(anc)} random anchors vs full host, Spearman c on non-anchors: median {np.median(rhos):.2f}, range {min(rhos):.2f}-{max(rhos):.2f}", flush=True)
