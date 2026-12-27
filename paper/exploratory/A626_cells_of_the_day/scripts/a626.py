"""A626 (registered in paper/docs/registered_experiments.md): do the daily genes of the bulk change with the time of day inside the cells that make them?

    python a626.py [--dry] [--jobs 6]     # ../output/{kinds,units,genes,genes_counts,timed,timed_genes}.csv; --dry: donors and hours exchanged once, files dry_*

Units: cell types of public atlases of healthy organs, split by where the donors came from (`settings.py`); clock state read in the donor's other cell types.
Timed hearts: `timed.py`. The null everywhere: states (hours) exchanged between the donors of a stratum.
Columns "own": the same evidence with the reference freed of what level, length and GC content of the genes explain (`sequence.py`).
"""
import argparse
import itertools
import multiprocessing as mp
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import link as K  # noqa: E402
import power626 as P6  # noqa: E402
import reference as R  # noqa: E402
import settings as W  # noqa: E402
import timed as H  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output"
KINDS = ["neuron of the cortex", "astrocyte", "endothelium", "fibroblast", "oligodendrocyte", "smooth muscle", "cardiomyocyte", "hepatocyte", "breast epithelium", "vascular cell",
         "oligodendrocyte precursor", "microglia"]                                    # decidable: expected evidence of a full rhythm >= 3.5 standard units (power626.py)
FAMILIES = {"H626.1": ("kind of cell", KINDS), "H626.2": ("setting", [W.DONOR, W.LIVING, W.DEATH]),
            "H626.2, organ donors by kind": ("setting and kind", [f"{W.DONOR} | {k}" for k in ("cardiomyocyte", "hepatocyte", "fibroblast", "endothelium", "smooth muscle")])}
SETS = {**P6.SETS, "organ and cell": lambda v: f"{v.u.organ} | {v.u.cell}"}
READ = {}                                                                              # (genes, reference) -> readings; shared with the workers


def moments(V, S):
    """readings x 2 (all; own) x 2 x 2."""
    return np.array([[v.moment(h), v.moment(h, v.Qc)] for v, h in zip(V, S)])


def draw(r):
    """One exchange of donors for every reading of every set of genes and both references."""
    return {k: moments(V, K.states([v.u for v in V], np.random.default_rng([6261, r]))).astype(np.float32) for k, V in READ.items()}


def evidence(V, real, null, name, kind):
    """One line per set of readings: evidence, p, share kept, hours apart, both axes of the clock plane, own hours."""
    T, T0, rows = np.trace(real, axis1=2, axis2=3), np.trace(null, axis1=3, axis2=4), []
    low = lambda x: np.linalg.eigvalsh((x + np.swapaxes(x, -1, -2)) / 2)[..., 0]       # noqa: E731
    for s, by in SETS.items():
        P = K.Pool(V, T0[:, :, 0], by)
        E, p, z = P.expected(), P.p(T[:, 0]), P.z(T[:, 0])[0]
        for m, (c, i) in enumerate(P.sets.items()):
            a, full = P.a[i], (P.a[i] * P.full[i]).sum()
            if not full > 0:
                rows.append(dict(sets=s, set=c, expected=0.0))
                continue
            M, M0 = np.einsum("i,iab->ab", a, real[i, 0]) / full, np.einsum("i,niab->nab", a, null[:, i, 0]) / full
            k, k0 = complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]), M0[:, 0, 0] + M0[:, 1, 1]
            turn = (M0[:, 1, 0] - M0[:, 0, 1]).std() / max(abs(k), 1e-9) * 12 / np.pi
            o, o0 = T[i, 1] @ a, T0[:, i, 1] @ a
            rows.append(dict(sets=s, set=c, units=len(i), donors=len({d for n in i for d in V[n].u.donor}), genes=len(set().union(*[set(V[n].genes) for n in i])), expected=E[m], z=z[m], p=p[m], kept=k.real, kept_se=float(k0.std()),
                             hours=float(np.angle(k) * 12 / np.pi), hours_se=float(turn), second_axis=float(low(M)) * 2, second_axis_p=float((1 + (low(M0) >= low(M)).sum()) / (len(M0) + 1)),
                             own_expected=float(sum(a[n] * V[q].fullc for n, q in enumerate(i)) / o0.std()), own_z=float(o / o0.std()), own_p=float((1 + (o0 >= o).sum()) / (len(o0) + 1))))
    t = pd.DataFrame(rows).assign(genes_read=name, reference=kind)
    if name == "made here" and kind == "body":
        for f, (s, names) in FAMILIES.items():
            j = t.index[(t.sets == s) & t.set.isin(names)]
            assert len(j) == len(names), (f, list(t.set[j]))
            t.loc[j, "family"], t.loc[j, "p_holm"] = f, K.holm(t.p[j])
    return t


def by_gene(V, S, draws, by=lambda v: K.family(v.cell)):
    """Per kind of cell and gene: does the gene go with the donor's clock in the direction the bulk gives it? One-sided z, its spread from exchanged donors."""
    score = lambda H_: [np.einsum("ag,ag->g", v.r, np.linalg.solve(v.S(h), h.T @ v.V @ v.u.y[:, v.j])) * v.w for v, h in zip(V, H_)]        # noqa: E731
    real, sq = score(S), [np.zeros(len(v.j)) for v in V]
    for H_ in draws:
        for n, x in enumerate(score(H_)):
            sq[n] += x**2
    rows = []
    for n, v in enumerate(V):
        sd = np.sqrt(sq[n] / len(draws))
        full = v.w * np.sum(v.r**2, 0)
        k = (full > 0) & (sd > 0)
        ref = np.angle(v.r[0] + 1j * v.r[1])
        rows.append(pd.DataFrame(dict(kind=by(v), atlas=v.u.atlas, setting=v.u.setting, cell=v.u.cell, gene=v.genes[k], T=real[n][k], sd=sd[k], full=full[k], angle=ref[k], size=np.hypot(*v.r)[k])))
    t = pd.concat(rows, ignore_index=True)
    a = t.full / t.sd**2
    g = t.assign(x=a * t["T"], v=a**2 * t.sd**2, u=1).groupby(["kind", "gene"])
    q = g.agg(x=("x", "sum"), v=("v", "sum"), units=("u", "sum"), size=("size", "mean")).reset_index()
    q["z"] = q.x / np.sqrt(q.v)
    q["p"] = stats.norm.sf(q.z)
    q["q"] = q.groupby("kind").p.transform(lambda p: stats.false_discovery_control(p))
    return q.drop(columns=["x", "v"])


def hearts(B, dry):
    """Morning against afternoon in the cells of 16 living hearts: clock genes (is the hour visible?), then the genes of every cell type."""
    who = H.hours()
    out, genes, b = [], [], H.clock_slopes(B)
    for kind in ("body", "hour"):
        C = H.load(B, kind)
        w = who.loc[C[0].donor]
        lab = w.apnoea.to_numpy(int)
        d = np.where(w.morning, .5, -.5)
        if dry:
            d = H.draw(np.random.default_rng(1), lab)
        i, j = np.flatnonzero(lab == 0), np.flatnonzero(lab == 1)
        D = []
        for x in itertools.combinations(i, len(i) // 2):
            for y in itertools.combinations(j, len(j) // 2):
                e = np.full(len(lab), -.5)
                e[[*x, *y]] = .5
                D.append(e)
        reads = {"genes made here": [(c.set(lab).T, c.full, len(c.j)) for c in C], "genes made here, own hours": [(lambda e, c=c: c.T(e, c.Qc), c.fullc, len(c.j)) for c in C]}
        if kind == "body":
            reads["clock genes"] = [(*(x := H.clock_reading(c, b))[:2], len(x[2])) for c in C]
        for what, q in reads.items():
            T0, T, full = np.array([[f(e) for f, _, _ in q] for e in D]), np.array([f(d) for f, _, _ in q]), np.array([x for _, x, _ in q])
            sd = T0.std(0)
            a = np.maximum(full, 0) / sd**2
            rows = [(c.cell, T[n], T0[:, n], full[n], sd[n], q[n][2]) for n, c in enumerate(C)] + [("all cells", T @ a, T0 @ a, full @ a, (T0 @ a).std(), sum(x[2] for x in q))]
            out += [dict(genes_read=what, reference=kind, cell=c, genes=m, expected=f / s, z=t / s, p=float((t0 >= t - 1e-12).mean()), kept=t / f, kept_se=s / f) for c, t, t0, f, s, m in rows]
            for name, sel in (("no sleep apnoea", i), ("sleep apnoea", j)):            # the two groups of patients on their own
                D2 = [np.isin(np.arange(len(lab)), x) - .5 for x in itertools.combinations(sel, len(sel) // 2)]
                m = np.isin(np.arange(len(lab)), sel)
                part = lambda e, m=m: np.array([f(np.where(m, e, 0)) for f, _, _ in q])                                                       # noqa: E731
                t0, t = np.array([part(e) for e in D2]) @ a, part(d) @ a
                out.append(dict(genes_read=what, reference=kind, cell=f"all cells, {name}", expected=full @ a / t0.std(), z=t / t0.std(), p=float((t0 >= t - 1e-12).mean()), kept=t / (full @ a), kept_se=t0.std() / (full @ a)))
        if kind == "body":
            genes = pd.concat([c.genes_table(d) for c in C])
    return pd.DataFrame(out), genes


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--null", type=int, default=10000)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(6)
    pd.set_option("display.width", 250), pd.set_option("display.max_rows", 300), pd.set_option("display.max_columns", 40)
    tag = "dry_" if a.dry else ""
    B = R.Bulk()
    U = W.units()
    print(len(U), "units", flush=True)
    READ.update({(name, kind): K.readings(U, B, kind, **kw) for name, kw in P6.READINGS.items() for kind in ("body", "hour")})
    limit_threads(1)
    with mp.get_context("fork").Pool(a.jobs) as pool:
        null = {}
        for r, x in enumerate(pool.imap(draw, range(a.null), chunksize=20)):
            for k, m in x.items():
                null.setdefault(k, np.empty((a.null, *m.shape), np.float32))[r] = m
            if r % 1000 == 0:
                print("exchanges", r, flush=True)
    limit_threads(6)
    kinds, one, genes = [], [], []
    for (name, kind), V in READ.items():
        units = [v.u for v in V]
        S = K.states(units, np.random.default_rng(99) if a.dry else None)
        real, N = moments(V, S), null[name, kind]
        t = evidence(V, real, N, name, kind)
        kinds.append(t)
        T, T0 = np.trace(real[:, 0], axis1=1, axis2=2), np.trace(N[:, :, 0], axis1=2, axis2=3)
        one += [dict(genes_read=name, reference=kind, atlas=v.u.atlas, setting=v.u.setting, organ=v.u.organ, cell=v.u.cell, donors=len(v.u.donor), genes=len(v.j), expected=v.full / s, z=x / s, p=float((1 + (o >= x).sum()) / (len(o) + 1)), kept=x / v.full if v.full > 0 else np.nan)
                for v, x, o, s in zip(V, T, T0.T, T0.std(0))]
        if kind == "body":
            genes.append(by_gene(V, S, [K.states(units, np.random.default_rng([6262, r])) for r in range(300)]).assign(genes_read=name))
        print(t[(t.sets != "organ and cell") & (t.expected >= 2)].drop(columns=["genes_read", "reference"]).round(3).to_string(), "\n", name, kind, flush=True)
    pd.concat(kinds).to_csv(OUT / f"{tag}kinds.csv", index=False), pd.DataFrame(one).to_csv(OUT / f"{tag}units.csv", index=False)
    g = pd.concat(genes)
    g.to_csv(OUT / f"{tag}genes.csv", index=False)
    n = g.groupby(["genes_read", "kind"]).agg(tested=("gene", "size"), confirmed=("q", lambda q: int((q < .05).sum())), mean_z=("z", "mean")).reset_index()
    n.to_csv(OUT / f"{tag}genes_counts.csv", index=False)
    print(n.round(2).to_string(), flush=True)
    t, g = hearts(B, a.dry)
    t.to_csv(OUT / f"{tag}timed.csv", index=False), g.to_csv(OUT / f"{tag}timed_genes.csv", index=False)
    print(t.round(3).to_string())
