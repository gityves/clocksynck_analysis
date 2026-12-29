"""A634, POST HOC (after the scores were read): the list of known cortisol targets was the only cue reading at q < 0.01 everywhere. Is it one gene, one organ, or any person-level state?

    python post634.py        # ../output/post_{genes,left_out,companions,companions_p}.csv
"""
import time
import warnings

import score634 as V  # sets the paths
import cues634 as U
import numpy as np
import pandas as pd

from clocksync.config import limit_threads

LISTS = ["list cortisol", "list heat", "list activity"]

if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(8)
    t0, S, rng = time.time(), U.Setup(nulls=1000), np.random.default_rng(6345)
    states = [U.L.two(t.states[0][0]) for t in S.t]
    m, G = S.read(states)
    ex = [U.M.Q.W.exchange(S.t, rng) for _ in range(300)]
    g = S.genes.get_indexer(S.lists["cortisol"])
    rows = []
    P = [[S.ops(i, x) for i, x in enumerate(states)]] + [[S.ops(i, x[1]) for i, x in enumerate(e)] for e in ex]
    for j, name in zip(g, S.lists["cortisol"]):                                        # each gene over organs, donors exchanged
        i = [k for k in range(len(S.names)) if S.at[k][j] >= 0]
        w = S.K[0][i] / S.K[0][i].sum()
        z = np.array([sum(q * complex(*(p[k] @ S.c[k].y[:, S.at[k][j]])) for q, k in zip(w, i)) for p in P])
        rows.append(dict(gene=name, tissues=len(i), slope=abs(z[0]), peak_h=np.mod(np.angle(z[0]) / U.C.W24, 24), p_donors=float(np.exp(-abs(z[0]) ** 2 / np.mean(np.abs(z[1:]) ** 2)))))
    a = pd.DataFrame(rows)
    a.to_csv(U.OUT / "post_genes.csv", index=False)
    print(a.round(4).to_string(index=False), flush=True)

    def reading(genes, organs=None):
        """The list as registered readings are made, with other genes or without an organ."""
        c = S.readings.index("list cortisol")
        W = [np.zeros(len(S.genes)) for _ in S.names]
        for i, J in enumerate(S.J):
            v = np.maximum((S.c[i].y[:, S.at[i][J]].astype(float)).var(0), 0)
            w = 1 / np.maximum(v, np.quantile(v, .2))
            q = S.genes[J].isin(genes) * w
            W[i][J] = q / q.sum() - w / w.sum() if (q > 0).sum() >= 3 else 0
        k = S.K[0] * np.array([organs is None or o not in organs for o in S.organ]) * np.array([np.any(w != 0) for w in W])
        k = k / k.sum()
        f = lambda ops: sum(k[i] * complex(*(ops[i] @ (S.c[i].y[:, S.at[i][J]] @ W[i][J]))) for i, J in enumerate(S.J) if k[i])  # noqa: E731
        z0, z = f(P[0]), np.array([f(p) for p in P[1:]])
        gen = []
        for _ in range(300):
            to = np.arange(len(S.genes))
            for j in S.pools:
                to[j] = rng.permutation(j)
            gen.append(sum(k[i] * (G[i][to[J]] @ W[i][J]) for i, J in enumerate(S.J) if k[i]))
        noise = np.mean(np.abs(z) ** 2) + np.mean(np.abs(gen) ** 2)                    # donors + genes, the overlap counted twice: cautious
        return dict(size=abs(z0), peak_h=np.mod(np.angle(z0) / U.C.W24, 24), p=float(np.exp(-abs(z0) ** 2 / noise)))

    full = S.lists["cortisol"]
    b = pd.DataFrame([dict(left_out="nothing", **reading(full))] + [dict(left_out=x, **reading([y for y in full if y != x])) for x in full] + [dict(left_out=o, **reading(full, [o])) for o in S.organs])
    b.to_csv(U.OUT / "post_left_out.csv", index=False)
    print(b.round(5).to_string(index=False), flush=True)
    k = np.array([S.readings.index(x) for x in LISTS])
    meta = U.M.X.meta()
    rows = [pd.DataFrame(V.evidence(S, [x.info["raw"][0] for x in S.t], k, rng), columns=LISTS).assign(pattern=S.where, set="clock")]
    n = 0
    for w in V.A15.companions(S.t, S.genes):
        body = U.M.X.Body("sudden", meta, genes=w)
        T = [body.outside(x)[0] for x in S.names]
        if any(len(x) < 50 for x in T):
            continue
        rows.append(pd.DataFrame(V.evidence(S, T, k, rng), columns=LISTS).assign(pattern=S.where, set=w.name))
        n += 1
        if n % 10 == 0:
            print(f"{time.time() - t0:.0f} s: {n} sets", flush=True)
        if n == 99:
            break
    e = pd.concat(rows)
    e.to_csv(U.OUT / "post_companions.csv", index=False)
    e = e[e.pattern == "everywhere"].set_index("set")[LISTS]
    c = e.drop("clock")
    print(pd.DataFrame(dict(clock=e.loc["clock"], sets=len(c), reach=(c >= e.loc["clock"]).sum(), median=c.median(), p=(1 + (c >= e.loc["clock"]).sum()) / (1 + len(c)))).round(3).to_string())
    print("sets that go furthest with the cortisol list:", c["list cortisol"].nlargest(8).round(1).to_dict(), flush=True)
