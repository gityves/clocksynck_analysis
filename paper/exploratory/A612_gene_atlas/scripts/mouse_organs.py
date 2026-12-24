"""Is the share of a gene's rhythm that the body drives (no clock in the organ itself) the same in different organs? Mouse data only.
Genes daily in the wild types of both organs; agreement as in mouse_agreement.py.

    python mouse_organs.py       # ../output/mouse_organs.csv
"""
import sys
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import mouse_agreement as A  # noqa: E402


def daily(organ, snr=5, amp=.1):
    """As mouse_agreement.table, also for organs with one study."""
    T = pd.read_parquet(A.CACHE / "mouse_kept.parquet")
    T = T[(T.organ == organ) & ~T.gene.isin(A.CLOCK_LIKE)].assign(b=lambda d: d.re + 1j * d.im, b0=lambda d: d.re0 + 1j * d.im0)
    W = T.drop_duplicates(["gene", "study", "site"]).assign(w=lambda d: 1 / d.v0, wb=lambda d: d.b0 / d.v0).groupby("gene").agg(w=("w", "sum"), wb=("wb", "sum"))
    W["b0"], W["v0"] = W.wb / W.w, 1 / W.w
    W = W[(np.abs(W.b0) / np.sqrt(W.v0 / 2) > snr) & (np.abs(W.b0) > amp)]
    T = T[T.gene.isin(W.index)]
    b0 = W.b0.reindex(T.gene).to_numpy()
    T = T.assign(k=np.real(T.b * np.conj(b0)) / np.abs(b0) ** 2, s2=T.v / 2 / np.abs(b0) ** 2, name=T.study + " " + T.site + " " + T.arm)
    return T.pivot(index="gene", columns="name", values="k"), T.pivot(index="gene", columns="name", values="s2"), T.drop_duplicates("name").set_index("name").kind, W


if __name__ == "__main__":
    rng, D, rows = np.random.default_rng(6121), {o: daily(o) for o in ("Liver", "Muscle", "Kidney cortex", "Heart", "Epidermis")}, []
    for o1, o2 in combinations(D, 2):
        (k1, v1, d1, W1), (k2, v2, d2, W2) = D[o1], D[o2]
        g = k1.index.intersection(k2.index)
        same = np.abs(np.angle(W1.b0[g] * np.conj(W2.b0[g]))) < np.pi / 4                # peak within 3 h of each other
        for kind in (A.BODY, A.OWN):
            a, b = [n for n in k1 if d1[n] == kind], [n for n in k2 if d2[n] == kind]
            if not a or not b:
                continue
            for what, h in (("all common genes", g), ("same hour in both", g[same])):
                x, y = k1.loc[h, a].mean(axis=1), k2.loc[h, b].mean(axis=1)
                vx, vy = v1.loc[h, a].mean(axis=1) / len(a), v2.loc[h, b].mean(axis=1) / len(b)
                if len(h) < 60:
                    continue
                hour = np.angle(W1.b0[h].to_numpy()) * 12 / np.pi % 24 // 6
                rows.append(dict(organs=f"{o1} / {o2}", kind=kind, genes_used=what, **A.true_r(x, y, vx, vy), p=A.exchange_p(x.to_numpy(), y.to_numpy(), hour, rng)))
    R = pd.DataFrame(rows)
    R.to_csv(A.OUT / "mouse_organs.csv", index=False)
    pd.set_option("display.width", 220)
    print({o: len(d[0]) for o, d in D.items()})
    print(R.round(3).to_string(index=False))
