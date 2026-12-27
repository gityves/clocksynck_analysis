"""A630, POST HOC (written after its result was seen): what the agreement between the cells of an organ could be other than the organ's day.

    python post630.py      # ../output/post.csv

working and supporting    do the working cells (A629) name the same organs as the supporting cells
minus the rest            the same agreement for the size of the rhythm over the size of everything else that varies in the same genes (compressed or noisy samples would
                          scale both alike)
own genes only            genes of which one kind of cell makes >= 0.8 and three times any other (mRNA of the organ's main cells cannot be taken for them)
women and men             humans: does an organ's size go with how strongly the differences between women and men show there (equal everywhere if measured alike)
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A629_working_cells/scripts"), str(HERE.parents[2] / "A628_louder_organs/scripts")]
import agree as A  # noqa: E402  (sets the paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import work as W  # noqa: E402

Q, P, S, OUT, N = A.Q, A.P, A.S, A.OUT, 9999


def curves(G, M, split=None, minus_rest=False):
    """states x kinds x organs x U."""
    part = {id(g): None if split is None else g.halves(split[0])[split[1]] for g in G.values()}
    out = []
    for c in M.cells:
        s = Q.sizes(M, G, c, lambda g, i, k: g.squares(i, part[id(g)], k)).state
        if minus_rest:
            r = Q.sizes(M, G, c, lambda g, i, k: (g.rest(i, part[id(g)]),) if isinstance(g, Q.Group) else (g.rest(i, part[id(g)], k),), how=Q.level).state
            s = np.stack([Q.contrast(a, b) for a, b in zip(s, r)])
        out.append(s)
    return np.stack(out, 1)


def cross(Cw, Cs, perms):
    """`agree.pairs` for the working cells against every kind of supporting cell."""
    n = len(Cw) + len(Cs)
    stack = lambda first: np.concatenate([Cw if first else np.full_like(Cw, np.nan), np.full_like(Cs, np.nan) if first else Cs])      # noqa: E731
    assert n == len(perms)
    return A.pairs(stack(True), stack(False), perms)


def main():
    rows = []
    for j, data in enumerate(P.SETS):
        G, M, E = W.load(data)
        rng = S.rng(6301, j)
        perms = [Q.exchanges(len(M.organs), N, rng) for _ in range(len(M.cells) + 1)]
        human = data == "gtex"
        atlas = G["sudden"].P.atlas if human else G[data].atlas
        strict = Q.Made(G, atlas, strict=True)

        def add(what, how, T, note=""):
            rows.append(dict(data=data, what=what, how=how, p=A.read(T), note=note))
            print(rows[-1], flush=True)

        whole = {(k, m): curves(G, X, None, m) for k, X in (("s", M), ("w", E)) for m in (False, True)}
        names = list(G)
        for m in (False, True):
            tag = ", minus the rest of the variance" if m else ""
            for s, k in enumerate(names):
                C_ = whole["s", m][s]
                part = A.part(C_)
                add("supporting cells" + tag, f"{k}, same donors" if human else "same animals", A.pairs(C_, C_, perms[1:]), f"organ's part {part[0]:.2f}, SD {part[1]:.2f} and {part[2]:.2f}")
                C2 = np.concatenate([whole["w", m][s], C_])
                part = A.part(C2)
                add("working and supporting cells" + tag, f"{k}, same donors" if human else "same animals", cross(whole["w", m][s], C_, perms), f"organ's part {part[0]:.2f}, SD {part[1]:.2f} and {part[2]:.2f}")
            if human:
                add("supporting cells" + tag, "one in sudden deaths, the other in intensive care", A.pairs(whole["s", m][0], whole["s", m][1], perms[1:]))
                add("working and supporting cells" + tag, "one in sudden deaths, the other in intensive care", cross(whole["w", m][0], whole["s", m][1], perms) + cross(whole["w", m][1], whole["s", m][0], perms))
            else:
                H = {(k, r, h): curves(G, X, (r, h), m)[0] for k, X in (("s", M), ("w", E)) for r in range(3) for h in (0, 1)}
                add("supporting cells" + tag, "no animal in both", np.mean([A.pairs(H["s", r, 0], H["s", r, 1], perms[1:]) for r in range(3)], 0))
                add("working and supporting cells" + tag, "no animal in both", np.mean([cross(H["w", r, 0], H["s", r, 1], perms) + cross(H["w", r, 1], H["s", r, 0], perms) for r in range(3)], 0))
        cells = [c for c in strict.cells if len(strict.share[c]) >= Q.LEAST]
        strict.cells = cells
        if len(cells) >= 2:
            q = [Q.exchanges(len(strict.organs), N, rng) for _ in cells]
            if human:
                C_ = curves(G, strict)
                for s, k in enumerate(names):
                    add("supporting cells, own genes only", f"{k}, same donors", A.pairs(C_[s], C_[s], q))
                add("supporting cells, own genes only", "one in sudden deaths, the other in intensive care", A.pairs(C_[0], C_[1], q))
            else:
                add("supporting cells, own genes only", "no animal in both", np.mean([A.pairs(curves(G, strict, (r, 0))[0], curves(G, strict, (r, 1))[0], q) for r in range(3)], 0))
        if human:                                                                      # sizes of an organ against how strongly women and men differ there
            f = pd.read_csv(HERE.parents[2] / "A628_louder_organs/output/women_men.csv", index_col=0).reindex(M.organs)
            for s, k in enumerate(names):
                m, w = A.middle(np.where(np.isfinite(whole["s", False][s]), whole["s", False][s], 0))
                w = np.where(np.isfinite(whole["s", False][s]).all(-1), w, 0)
                size = np.where(w.sum(0) > 0, (m * w).sum(0) / np.maximum(w.sum(0), 1e-9), np.nan)
                ok = np.isfinite(size) & np.isfinite(f[k].to_numpy())
                a, b = size[ok], f[k].to_numpy()[ok]
                r = np.corrcoef(a, b)[0, 1]
                null = [np.corrcoef(rng.permutation(a), b)[0, 1] for _ in range(N)]
                rows.append(dict(data=data, what="size of the supporting cells' rhythm against the factor of women-men differences", how=k, p=(1 + sum(abs(v) >= abs(r) for v in null)) / (N + 1), note=f"r {r:.2f}, {ok.sum()} organs"))
                print(rows[-1], flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "post.csv", index=False)
    print(r.to_string())


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    A.limit_threads(8)
    main()
