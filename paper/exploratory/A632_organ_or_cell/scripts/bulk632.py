"""A632, part 1: is a gene's day the organ's, the cell type's or the gene's own in people who did not die suddenly? The split of A624 (`daily.components`), read in other donors.

    setup(groups)                    one panel of GTEx tissues per manner of death (`contexts.GROUPS`), maps of A624 and A628
    alone(P)                         the split inside one group, as in A624 (H624.3): learned in four fifths of the donors, read in the last fifth
    across(Pa, Pb)                   learned in the donors of group a, read in the donors of group b, in the same organ and in the others: of the rhythm that an organ
                                     keeps from one group of people to the other, how much is found in other organs?

    python bulk632.py power [--jobs 6] [--runs 40]        # ../output/{bulk_power_runs,bulk_power}.csv: exchanged donors, planted programmes
"""
import argparse
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A628_louder_organs/scripts"), str(EXP / "A624_makers/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contexts as X  # noqa: E402
import daily as D  # noqa: E402
import power624 as Q  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output"
LEAST, KEEP = 50, .15
SIZE = dict(sudden=1.0, icu=.6, slow=.65)                                              # rhythm per unit of the body's clock against sudden deaths (A627)
Z = {}


def setup(groups=("sudden", "icu", "slow"), same=False):
    """{group: Panel}. `same`: only tissues that all groups have."""
    import maps628 as MP
    m, A = X.meta(), MP.atlas()
    D.MAP_ORGAN.update({t: o for o, d in D.AT.ORGANS.items() for t in d["gtex"]})      # tissues added in A628
    T = {g: [t for t in X.organs(m, g, least=LEAST) if t.info["tissue"] in A.share] for g in groups}
    if same:
        both = set.intersection(*({t.info["tissue"] for t in v} for v in T.values()))
        T = {g: [t for t in v if t.info["tissue"] in both] for g, v in T.items()}
    return {g: D.Panel(v, A) for g, v in T.items()}, A


class Across:
    """`daily.Kept` with the two sides in different groups of people: genes daily in tissue a of `Pa` (all its donors), read in tissue b and again in tissue a of `Pb`."""

    def __init__(self, Pa, Pb, limit=11.6):
        self.P, self.R, self.limit, self.O = Pa, Pb, limit, {}
        self.names = [t for t in Pa.names if t in Pb.names]
        self.all = list(Pa.names) + [b for b in Pb.names if b not in Pa.names]          # a tissue has one number on both sides
        self.organ = [(Pa.organ[Pa.names.index(t)] if t in Pa.names else Pb.organ[Pb.names.index(t)]) for t in self.all]
        self.code = {b: self.all.index(b) for b in Pb.names}
        for a in self.names:
            i, j = Pa.names.index(a), Pb.names.index(a)
            g = Pa.genes[i]
            know = g.isin(Pa.atlas.common[a].index) & (Pb.genes[j].get_indexer(g) >= 0)
            for b in Pb.names:
                k = Pb.names.index(b)
                if Pb.organ[k] == Pa.organ[i]:
                    continue
                at = Pb.genes[k].get_indexer(g)
                ok = know & (at >= 0) & g.isin(Pb.atlas.common[b].index)
                p, q = Pa.atlas.common[a], Pb.atlas.common[b]
                c = p.columns.intersection(q.columns)
                o = (p.reindex(g[ok])[c].to_numpy() * q.reindex(g[ok])[c].to_numpy()).sum(1) if len(c) else np.zeros(ok.sum())
                self.O[a, b] = np.flatnonzero(ok), at[ok], o.astype(np.float32)

    def table(self, without=None):
        P, R, out = self.P, self.R, []
        A = {a: P.beta(P.names.index(a), P.cells(None, without)) for a in self.names}
        B = {b: R.beta(R.names.index(b), R.cells(None, without)) for b in R.names}
        size = {}
        for b in R.names:                                                              # size of a programme in the second group: folds of its donors
            num = den = 0.0
            for f in range(R.n_folds):
                x, chi = R.beta(R.names.index(b), R.cells([k for k in range(R.n_folds) if k != f], without))[:2]
                y = R.beta(R.names.index(b), R.cells([f], without))[0]
                j = chi > self.limit
                num, den = num + float(np.sum(x[:, j] * y[:, j])), den + float(j.sum())
            size[b] = np.sqrt(max(num / max(den, 1), 1e-9))
        for a in self.names:
            i, j = P.names.index(a), R.names.index(a)
            x, chi = A[a][:2]
            hit, at = chi > self.limit, R.genes[j].get_indexer(P.genes[i])
            s, know = np.sqrt(np.mean(np.sum(x**2, 0)[hit])), hit & (at >= 0)
            own = np.where(at >= 0, np.sum(x * B[a][0][:, np.maximum(at, 0)], 0), np.nan) / (s * size[a])
            keep = float(np.sum(own[know]) / np.sum((np.sum(x**2, 0) * (1 - 2 / np.maximum(chi, 2.1)))[know])) * s**2       # share of a's programme that the second group shows in the same organ
            if keep < KEEP:                                                            # nothing left to compare with
                continue
            self_o = (P.atlas.common[a].reindex(P.genes[i]) ** 2).sum(1).to_numpy()
            for b in R.names:
                if (a, b) not in self.O:
                    continue
                g, to, o = self.O[a, b]
                k = hit[g]
                g, to, o = g[k], to[k], o[k]
                y, _, S, v = B[b]
                out.append(pd.DataFrame(dict(a=P.names.index(a), b=self.code[b], fold=0, gene=P.pos[i][g], m=keep * np.sum(x[:, g] ** 2, 0) / s**2, chi=chi[g], n=np.sum(x[:, g] * y[:, to], 0) / (s * size[b]),
                                             d=own[g], o=o, o_self=self_o[g], var=v[to] * np.trace(np.linalg.inv(S)) / size[b] ** 2 / keep, keep=keep)))
        return pd.concat(out, ignore_index=True)


def parts(table, groups):
    """(components, their errors): donors left out in groups, genes."""
    full = D.components(table())
    return full, Q.error(full, pd.DataFrame([D.components(table(without=g)) for g in groups]))


def plant(P, A, amp, G, C, rng, u, hit, by_cell, organ):
    """As `power624.plant`, the programme handed in (the same for two groups of people)."""
    ex, extra = Q.W.exchange(P.t, rng), []
    for i, t in enumerate(P.names):
        s, at = A.common[t].reindex(P.genes[i]).fillna(0), Z["all"].get_indexer(P.genes[i])
        b = np.sqrt(G) * u[:, at]
        for k in s:
            b = b + s[k].to_numpy() * (np.sqrt(C) * by_cell[k][:, at] + np.sqrt(1 - G - C) * organ[P.organ[i], k][:, at])
        extra.append((ex[i][0], b * hit[at] * amp[i] * Q.per_state(ex[i][0])))
    P.set([x[1] for x in ex], extra)


def run(job):
    seed, (G, C) = job
    limit_threads(1)
    A, P, n = Z["A"], Z["P"], len(Z["all"])
    rng = np.random.default_rng([632, seed, int(100 * G), int(100 * C)])
    kinds = sorted({k for t in A.common.values() for k in t})
    u, hit = Q.waves(rng, n), rng.random(n) < Q.SHARE
    by_cell = {k: Q.waves(rng, n) for k in kinds}
    organ = {(o, k): Q.waves(rng, n) for o in sorted({o for p in P.values() for o in p.organ}) for k in kinds}
    for g, p in P.items():
        plant(p, A, SIZE[g] * np.array(Q.amplitude(p)), G, C, rng, u, hit, by_cell, organ)
    out, true = [], dict(C=C, G=G, R=1 - G - C)
    for name, table, p in (("icu alone", Z["K"]["icu"].table, P["icu"]), ("slow alone", Z["K"]["slow"].table, P["slow"]), ("sudden to icu", Z["X"].table, P["icu"])):
        if name not in Z["what"]:
            continue
        full, se = parts(table, range(p.n_groups))
        out += [dict(seed=seed, reading=name, G=G, C=C, part=k, est=full[k], se=se[k], truth=true[k], rows=full["rows"], genes=full["genes"]) for k in true]
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["power", "design"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=40)
    ap.add_argument("--read", nargs="*", default=["icu alone", "slow alone", "sudden to icu"])
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0 = time.time()
    P, A = setup()
    for g, p in P.items():
        print(g, len(p.names), "tissues,", len(set(p.organ)), "organs, donors per tissue", sorted(len(x) for x in p.person), flush=True)
    print("tissues in sudden and icu:", len(set(P["sudden"].names) & set(P["icu"].names)), f"{time.time() - t0:.0f} s", flush=True)
    if a.what == "design":
        raise SystemExit
    Z.update(P=P, A=A, all=pd.Index(sorted(set().union(*(p.all for p in P.values())))), K={g: D.Kept(P[g]) for g in ("icu", "slow")}, X=Across(P["sudden"], P["icu"]), what=a.read)
    jobs, rows = [(s, c) for s in range(a.runs) for c in ((.1, .2), (.1, 0.0), (.1, .6))], []
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows += r
            if n % 6 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
                pd.DataFrame(rows).to_csv(OUT / "bulk_power_runs.csv", index=False)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "bulk_power_runs.csv", index=False)
    r = r.assign(covered=(r.est - r.truth).abs() < 1.96 * r.se, called=r.est - 1.645 * r.se > 0)
    t = r.groupby(["reading", "C", "part"]).agg(runs=("seed", "size"), truth=("truth", "first"), est=("est", "mean"), sd=("est", "std"), se=("se", "mean"), covered=("covered", "mean"), called=("called", "mean"), rows=("rows", "mean")).round(3)
    t.to_csv(OUT / "bulk_power.csv")
    print(t.to_string(), f"\n{time.time() - t0:.0f} s")
