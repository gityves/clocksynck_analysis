"""A632, part 2, scoring: is the organ's own part of a cell type's day inside the cells?

    python score_cells632.py [--jobs 6] [--dry SEED]        # ../output/{cell_score,cell_units,cell_companions,cell_without}.csv; --dry: donors of every atlas exchanged once, nothing written
"""
import argparse
import multiprocessing as mp
import time
import warnings

import cellpower632 as Q
import cells632 as K
import numpy as np
import pandas as pd

import bulk632 as M
from clocksync.config import limit_threads

DRAWS, SETS, WRONG = 999, 99, 99
WIDE = 1.5                                                                             # error stated / scatter of the exchanged draws: 0.88 to 1.00 of the planted runs lie within 1.96 of it (0.98 or more, the fifth lost on the way counted)
PARTS = {"two": ("shared", "organ"), "three": ("gene", "cell type", "organ"), "one": ("all",)}
Z = Q.Z


def read(B, atlases, draws=200, organ=None, w=None, keep=None, T0=None, key=0):
    """Blocks for `Pool`. organ {atlas: organ put in the place of its own}; w: number of a set of genes in the place of the clock; T0: exchanged draws already made."""
    every = [(A, K.units(A, B, None if organ is None or A.organ is None else organ[A.name])) for A in atlases]
    if keep is not None:
        every = [(A, [u for u in U if keep(A, u)]) for A, U in every]
    every = [(A, U) for A, U in every if U]
    K.worth([u for _, U in every for u in U])
    out = []
    for n, (A, U) in enumerate(every):
        s = A.states() if w is None else A.states(A.sets[w])
        t = np.concatenate([u.T(*s, order=Z["order"].get(A.name)) for u in U])
        out.append((U, t, K.draws(A, U, draws, np.random.default_rng([6323, key, n]), K.C.CLOCK if w is None else A.sets[w]) if T0 is None else T0[A.name]))
    return out


def fits(blocks, model="two"):
    p = K.Pool(blocks, model)
    null = p.null()
    est = p.fit()
    return est, p.error(), (1 + (null >= est).sum(0)) / (1 + len(null)), null.std(0)


def evidence(blocks):
    """(kept, kept over its scatter with donors exchanged) of the shared and the organ's part. Companions are compared by the second: the state read from other genes, or the day of
    another organ, has a size and a noise of its own."""
    p = K.Pool(blocks, "two")
    return np.concatenate([p.fit(), p.fit() / p.null().std(0)])


def group(g):
    limit_threads(1)
    B = Z["B"]
    B.read(without=g)
    return {m: K.Pool(read(B, Z["atlases"], T0=Z["T0"]), m).fit() for m in PARTS}


def gene_set(w):
    limit_threads(1)
    return evidence(read(Z["B"], Z["atlases"], w=w, key=1000 + w))


def wrong(seed):
    """Every atlas read with the day of an organ that is not its own (atlases of one organ get the same one)."""
    limit_threads(1)
    B, rng = Z["B"], np.random.default_rng([6324, seed])
    mine = sorted({A.organ for A in Z["atlases"] if A.organ in B.organs})
    to = {o: rng.choice([b for b in B.able() if b != o and not K.near(b, o)]) for o in mine}
    return evidence(read(B, Z["atlases"], organ={A.name: to.get(A.organ) for A in Z["atlases"]}, key=seed))


def over(ctx, jobs, f, n):
    """New processes for every question: `group` changes the bulk in its own process."""
    with ctx.Pool(jobs) as pool:
        return pool.map(f, range(n), chunksize=1)


def by_hour(B):
    """GTEx read by the recorded hour of death: no clock gene on that side. One turn for all organs brings hours into the frame of the clock."""
    H = K.Bulk(kind="hour")
    z = lambda x: x[0] + 1j * x[1]                                                     # noqa: E731
    t = 0
    for o in B.organs:
        (b, v), (h, w) = B.full[o], H.full[o]
        j = np.isfinite(v) & np.isfinite(w)
        t += np.sum(np.conj(z(h[:, j])) * z(b[:, j]) / (v[j] * w[j]) ** .5)
    H.ahead = {o: a + float(np.angle(t)) for o, a in B.ahead.items()}
    return H.read()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--dry", type=int)
    ap.add_argument("--few", type=int, help="with --dry: draws per companion and groups of donors")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0, ctx = time.time(), mp.get_context("fork")
    say = lambda *x: print(f"{time.time() - t0:.0f} s:", *x, flush=True)               # noqa: E731
    write = lambda t, n: None if a.dry is not None else t.to_csv(M.OUT / n, index=False)      # noqa: E731
    sets, wrongs = a.few or SETS, a.few or WRONG
    Q.setup(sets)
    B, atlases = Z["B"], Z["atlases"]
    rng = np.random.default_rng([6328, a.dry or 0])
    Z["order"] = {A.name: A.order(rng) for A in atlases} if a.dry is not None else {}
    main = read(B, atlases, DRAWS)
    Z["T0"] = {U[0].A.name: t for U, _, t in main}
    say(len(main), "atlases,", sum(len(b[0]) for b in main), "cell types,", sum(u.has_own for b in main for u in b[0]), "of them in an organ of GTEx; atlases:", ", ".join(b[0][0].A.name for b in main), "; organs that can stand for a wrong one:", ", ".join(B.able()))
    J = over(ctx, a.jobs, group, a.few or B.P.n_groups)
    say("GTEx donors left out")
    S = np.array(over(ctx, a.jobs, gene_set, sets))
    say("sets of genes")
    O = np.array(over(ctx, a.jobs, wrong, wrongs))
    say("wrong organs")
    rows = []
    for m, names in PARTS.items():
        est, se, p, sd = fits(main, m)
        j = np.array([x[m] for x in J])
        donors = np.sqrt((len(j) - 1) / len(j) * ((j - j.mean(0)) ** 2).sum(0))
        rows += [dict(model=m, part=n, kept=est[k], se=WIDE * sd[k], se_atlases=se[k], se_gtex=donors[k], sd_exchanged=sd[k], p_exchanged=p[k],
                      **(dict(evidence=est[k] / sd[k], p_sets=(1 + (S[:, 2 + k] >= est[k] / sd[k]).sum()) / (1 + len(S)), sets_median=np.median(S[:, 2 + k]), sets_95=np.quantile(S[:, 2 + k], .95),
                              p_wrong_organ=(1 + (O[:, 2 + k] >= est[k] / sd[k]).sum()) / (1 + len(O)), wrong_median=np.median(O[:, 2 + k]), wrong_95=np.quantile(O[:, 2 + k], .95), wrong_kept=np.median(O[:, k])) if m == "two" else {})) for k, n in enumerate(names)]
    r = pd.DataFrame(rows).assign(low=lambda t: t.kept - 1.96 * t.se, high=lambda t: t.kept + 1.96 * t.se)
    write(r, "cell_score.csv")
    write(pd.concat([pd.DataFrame(x, columns=["shared", "organ", "evidence_shared", "evidence_organ"]).assign(companion=n) for x, n in ((S, "set of genes"), (O, "wrong organ"))]), "cell_companions.csv")
    say("\n", r.round(3).to_string(index=False))
    # the organ's share of the day inside the cells: 0.7 x organ kept / (0.3 x shared kept + 0.7 x organ kept), 0.7 and 0.3 from whole tissue (A624)
    e = r[r.model == "two"].set_index("part").kept
    j, n = np.array([x["two"] for x in J]), len(J)
    share = lambda v: .7 * v[..., 1] / (.3 * v[..., 0] + .7 * v[..., 1])                # noqa: E731
    p2 = K.Pool(main, "two")
    ja, jg = share(np.array([p2.fit(k) for k in range(len(main))])), share(j)
    se = np.sqrt((len(ja) - 1) / len(ja) * np.sum((ja - ja.mean()) ** 2) + (n - 1) / n * np.sum((jg - jg.mean()) ** 2))
    say("organ's share of the day inside the cells", round(float(share(e.to_numpy())), 3), "se", round(float(se), 3))
    write(pd.DataFrame([dict(share=float(share(e.to_numpy())), se=float(se))]), "cell_share.csv")
    # one organ, one cell type, one way of getting the tissue left out
    organs = sorted({A.organ for A in atlases if A.organ in B.organs})
    tests = [(f"without {o}", lambda A, u, o=o: A.organ != o) for o in organs] + [(f"without {k}", lambda A, u, k=k: u.k != k) for k in K.CELLS] + [("atlases of GTEx organs only", lambda A, u: u.has_own)]
    q = []
    for name, keep in tests:
        b = read(B, atlases, keep=keep)
        est, se, p, _ = fits(b)
        q.append(dict(check=name, shared=est[0], se_shared=se[0], organ=est[1], se_organ=se[1], p_organ=p[1], units=sum(len(x[0]) for x in b)))
    b = read(by_hour(B), atlases)
    est, se, p, _ = fits(b)
    q.append(dict(check="GTEx by the recorded hour", shared=est[0], se_shared=se[0], organ=est[1], se_organ=se[1], p_organ=p[1], units=sum(len(x[0]) for x in b)))
    q = pd.DataFrame(q)
    write(q, "cell_without.csv")
    say("\n", q.round(3).to_string(index=False))
    # per cell type: how well each prediction fits (kept if the cells held the bulk's day in full: 1), error from exchanged donors
    K.worth([u for b in main for u in b[0]])
    d = []
    for U, t, no_link in main:
        at = 0
        for u in U:
            for i, k in enumerate(u.keys):
                f = u.F[i].sum()
                d.append(dict(atlas=u.A.name, organ=u.A.organ, cell=u.u["cell"], donors=len(u.u["donor"]), genes=u.n, prediction=k, kept=t[at] / f, sd=np.nanstd(no_link[:, at]) / abs(f)))
                at += 1
    d = pd.DataFrame(d)
    write(d, "cell_units.csv")
    g = d.assign(w=1 / d.sd**2, wk=d.kept / d.sd**2, family=d.cell.str.split("|").str[0].replace("mural cell", "smooth muscle")).groupby(["family", "prediction"])[["w", "wk"]].sum()
    say("\n", (g.wk / g.w).to_frame("kept").assign(se=g.w**-.5).round(2).to_string())
