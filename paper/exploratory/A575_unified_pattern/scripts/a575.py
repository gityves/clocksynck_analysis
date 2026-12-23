"""A575 (registered): one pattern test, three nulls (independent genes, other peak times, unlinked arms), and held-out-gene prediction.

    python a575.py gtex | sim | external | fresh | units   [--jobs 6] [--stat U1]
Outputs: output/<part>.csv, <part>_rates.csv. GTEx: per-tissue aggregates only.
"""
import argparse
import itertools
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A572_tolerant_arms/scripts"), str(HERE.parents[2] / "A487_lesion_outputs/scripts")]
import a572 as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from clocksync._core.pattern import _likelihood_ratio, _plane_in  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from scipy.linalg import null_space  # noqa: E402

A, R, OUT, G = M.A, M.R, HERE.parents[1] / "output", M.G
ALL = np.ones(14, bool)


# ---- U1: LR' -----------------------------------------------------------------------------------------------------
def lr_stat(y, f, wf, frozen=None):
    """LR' of data y (n x genes); `frozen` (basis, whiten, plane): the whitening of the observed data, as compass permutes genes."""
    x = y - y.mean(1, keepdims=True)
    if frozen is None:
        Q = null_space(np.ones((1, y.shape[1])))
        H = np.linalg.inv(np.linalg.cholesky(Q.T @ np.diag((x ** 2).sum(0) / f) @ Q))
        frozen = Q, H, _plane_in(wf, Q, H)
    Q, H, plane = frozen
    u = x @ Q @ H.T
    return float(_likelihood_ratio(u.T @ u / f, plane, f)), frozen


# ---- U2: offset on other genes, common factor, isotropic state ---------------------------------------------------
def em(C, L, f, clock=True, n_iter=300):
    """Batch EM of tau2 W W' + c 11' + D; C: b x p x p, L: (b x) p x 3. Returns (log-likelihood, tau2, c, D)."""
    C, L = np.broadcast_arrays(C, C)[0], np.broadcast_to(L, (len(C), *L.shape[-2:]))
    v, eye = np.einsum("bii->bi", C), np.eye(3)
    t, c, D, Lt = np.full(len(C), 0.3 if clock else 0.0), 0.1 * v.mean(1), 0.6 * v, np.swapaxes(L, 1, 2)
    for _ in range(n_iter):
        S = np.zeros((len(C), 3, 3))
        S[:, 0, 0] = S[:, 1, 1] = t
        S[:, 2, 2] = c
        LD = Lt / D[:, None, :]
        B = np.linalg.solve(eye + S @ LD @ L, S @ LD)
        BC = B @ C
        E = S - B @ L @ S + BC @ np.swapaxes(B, 1, 2)
        D = np.maximum(v - 2 * np.einsum("bik,bki->bi", L, BC) + ((L @ E) * L).sum(2), 1e-3 * v)
        t, c = (E[:, 0, 0] + E[:, 1, 1]) / 2, E[:, 2, 2]
    S[:, 0, 0] = S[:, 1, 1] = t
    S[:, 2, 2] = c
    s = L @ S @ Lt + D[:, :, None] * np.eye(L.shape[1])
    return -0.5 * f * (np.linalg.slogdet(s)[1] + np.einsum("bij,bji->b", np.linalg.inv(s), C)), t, c, D


def ll_stat(C, L, f):
    return em(C, L, f)[0] - em(C, L, f, clock=False)[0]


# ---- the test ----------------------------------------------------------------------------------------------------
def shuffled(y, codes, how, rng):
    if isinstance(how, str):
        return M.scatter(y, codes, np.ones(y.shape[1], bool), rng)
    out = y.copy()
    for c in np.unique(codes):
        i = np.flatnonzero(codes == c)
        out[np.ix_(i, ~how)] = y[np.ix_(rng.permutation(i), ~how)]
    return out


def unified(y, codes, rng, n=199, stats=("U1", "U2"), keep=ALL):
    """p of the three nulls and their maximum; y: offset removed on other genes, centred within strata; keep: genes measured."""
    f, morning = len(y) - len(np.unique(codes)), R.MORNING[keep]
    wf = A.WF if keep.all() else A.WF.subset(list(G[keep]))
    genes, arms = ([shuffled(y, codes, how, rng) for _ in range(n)] for how in ("genes", morning))
    row = {}
    p = lambda null, x: (1 + int(np.sum(np.asarray(null) >= x))) / (1 + n)  # noqa: E731
    if "U1" in stats:
        obs, frozen = lr_stat(y, f, wf)
        x = y - y.mean(1, keepdims=True)
        u = x @ frozen[0] @ frozen[1].T
        cov = u.T @ u / f
        gene = [lr_stat(q, f, wf, frozen)[0] for q in (shuffled(x, codes, "genes", rng) for _ in range(n))]
        shape = [float(_likelihood_ratio(cov, _plane_in(wf.permuted(rng), *frozen[:2]), f)) for _ in range(n)]
        row |= dict(U1=obs, U1_gene=p(gene, obs), U1_shape=p(shape, obs), U1_arms=p([lr_stat(q, f, wf)[0] for q in arms], obs))
    if "U2" in stats:
        L, C = R.CLOCK[keep], (y.T @ y / f)[None]
        obs = ll_stat(C, L, f)[0]
        order = np.argsort(rng.random((n, len(L))), 1)
        psi, amp = R.PSI[keep][order], R.AMP[keep]
        bent = np.stack([amp * np.cos(psi), amp * np.sin(psi), np.ones(psi.shape)], 2)
        cov = lambda s: np.stack([q.T @ q / f for q in s])  # noqa: E731
        row |= dict(U2=obs, U2_gene=p(ll_stat(cov(genes), L, f), obs), U2_shape=p(ll_stat(np.repeat(C, n, 0), bent, f), obs), U2_arms=p(ll_stat(cov(arms), L, f), obs))
    for s in stats:
        row[f"{s}_p"] = max(row[f"{s}_{k}"] for k in ("gene", "shape", "arms"))
    return row


def prediction(y, codes, keep=ALL):
    """r_all, r_cross: correlation of each gene with its prediction from the state read on the other genes / on the other arm."""
    f, L, morning, out = len(y) - len(np.unique(codes)), R.CLOCK[keep], R.MORNING[keep], []
    C = y.T @ y / f
    for g in range(len(L)):
        r = []
        for use in (np.arange(len(L)) != g, morning != morning[g]):
            l, (_, t, c, D) = L[use], em(C[np.ix_(use, use)][None], L[use], f)
            S = np.diag([t[0], t[0], c[0]])
            guess = y[:, use] @ np.linalg.solve(l @ S @ l.T + np.diag(D[0]), l @ S)[:, :2] @ L[g, :2]
            r.append(np.corrcoef(guess, y[:, g])[0, 1] if guess.std() > 1e-9 else 0.0)
        out.append(r)
    return dict(zip(("r_all", "r_cross"), np.mean(out, 0)))


def everything(y, codes, rng, n=199, stats=("U1", "U2"), sequence=True, keep=ALL):
    row = unified(y, codes, rng, n, stats, keep) | prediction(y, codes, keep)
    if sequence and keep.all():
        lr = max(row["U1_gene"], row["U1_shape"]) < 0.05
        v = M.calls(pd.DataFrame([M.read(y, codes, rng, 199)])).V3.iloc[0] if lr else "no pattern"
        row |= dict(LR_alone=lr, V3=v, sequence=v == "clock")
    return row


def called(d):
    for s in ("U1", "U2"):
        if f"{s}_p" in d:
            d[s + "_call"] = d[f"{s}_p"] < 0.05
    return d


def save(d, name, key):
    d = called(d)
    d.to_csv(OUT / f"{name}.csv", index=False)
    cols = [c for c in ("U1_call", "U2_call", "sequence", "LR_alone") if c in d and d[c].notna().any()]
    r = d.assign(**{c: d[c].astype(float) for c in cols}).groupby(key)[cols + ["r_all", "r_cross"]].mean().round(3).assign(sets=d.groupby(key).size())
    r.to_csv(OUT / f"{name}_rates.csv")
    print(r.to_string(), flush=True)


# ---- real data ---------------------------------------------------------------------------------------------------
def follows(y, codes, hour, rng, n=1000):
    """p that the genes follow the recorded hour (cosinor R2, samples shuffled within strata)."""
    w = hour / A.HOURS
    X = A.centre(np.column_stack([np.cos(w), np.sin(w)]), codes)[0]
    X = np.linalg.qr(X)[0]
    z = y / np.sqrt((y ** 2).sum(0))
    r2 = lambda v: ((X.T @ v) ** 2).sum() / v.shape[1]  # noqa: E731
    obs, null = r2(z), 0
    for _ in range(n):
        order = np.arange(len(z))
        for c in np.unique(codes):
            i = np.flatnonzero(codes == c)
            order[i] = rng.permutation(i)
        null += r2(z[order]) >= obs
    return (1 + null) / (1 + n), obs


def random_set(other, level, level14, rng):
    pick = []
    for x in level14:
        near = np.argsort(np.abs(level - x))[:60]
        pick.append(rng.choice([j for j in near if j not in pick]))
    return other[:, pick]


def series(name, y, codes, other, level, level14, rng, n_broken, n_sets, n=199, stats=("U1", "U2"), sequence=True, keep=ALL, **info):
    rows = [dict(unit=name, kind="real", **info, **everything(y, codes, rng, n, stats, sequence, keep))]
    morning = R.MORNING[keep]
    for kind, _ in itertools.product(M.NEGATIVES, range(n_broken)):
        q = shuffled(y, codes, morning, rng) if kind == M.NEGATIVES[0] else M.scatter(y, codes, ~morning if kind == M.NEGATIVES[1] else morning, rng)
        rows.append(dict(unit=name, kind=kind, **info, **everything(q, codes, rng, 199, stats, sequence, keep)))
    for _ in range(n_sets):
        rows.append(dict(unit=name, kind="other genes", **info, **everything(random_set(other, level, level14, rng), codes, rng, 199, stats, sequence, keep)))
    return rows


def gtex_tissue(tissue, k):
    from common import gtex
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([5750, k])
    pb, don = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
    if len(pb) < 40:
        return []
    tod = pb.donor.map(don.tod).to_numpy(float)
    ref, rows, p = [c for c in pb.columns if c not in A.META and c not in A.GENES], [], None
    for window, m in (("all hours", np.ones(len(pb), bool)), ("08-18 h", (tod >= 8) & (tod <= 18))):
        q, z = pb[m], np.zeros(int(m.sum()), int)
        if len(q) < 25:
            continue
        raw = np.log(np.maximum(q[A.GENES].to_numpy(float), 0.5) / q.depth.to_numpy(float)[:, None])
        a, r, level = A.offset_from(q[ref], q.depth, raw.mean(0), z)
        y = A.centre(raw - a[:, None], z)[0]
        if p is None:
            p, _ = follows(y, z, tod, rng)
        real = series(tissue, y, z, A.centre(r - a[:, None], z)[0], level, raw.mean(0), rng, 10, 50 if window == "all hours" else 0)
        rows += [dict(window=window, samples=len(q), p_hour=p, **x) for x in real]
    print(tissue, len(pb), f"p_hour {p:.3f} done", flush=True)
    return rows


def matrices():
    """name -> (log expression samples x genes (natural log), subject, hour) of the six living timed sets."""
    from clocksync.genes import canonical
    from common.datasets.adipose_timed_gse104674 import build as adipose
    from common.datasets.muscle_timed_gse108539 import build as muscle
    from common.datasets.skin_timed_gse205155 import build as olmo
    import wu_outputs as wu
    out = {}
    ob = adipose._annotation()
    c = pd.read_csv(adipose.D / "GSE104674_rawCounts.txt.gz", sep="\t", index_col=0)
    c.index = c.index.str.split(":").str[0]
    c = c[~c.index.duplicated()]
    ob = ob.loc[c.columns]
    c = c[((c >= A.MIN_COUNT).mean(1) >= 0.9) | np.isin([canonical(str(g)) for g in c.index], G)]
    out["adipose"] = (np.log(np.maximum(c, 0.5) / c.sum()).T, ob["subject id #"].to_numpy(), ob.timepoint.map(adipose.ZT).to_numpy(float))
    x = pd.read_csv(muscle.D / "GSE108539_norm_reads_count.txt.gz", sep="\t", index_col=0)
    x.index = muscle._symbols().reindex(x.index.str.split(".").str[0]).to_numpy()
    x = x.loc[[isinstance(g, str) for g in x.index], [q.lower().startswith("exon") for q in x.columns]]
    x = x[~x.index.duplicated()].dropna()
    parts = [q.split("_") for q in x.columns]
    out["muscle"] = (x.T * np.log(2), np.array([q[1] for q in parts]), np.array([float(q[3].split(".")[0]) for q in parts]))
    sym = wu.platform()
    for gse, name in (("GSE139301", "epidermis (Wu)"), ("GSE139300", "dermis (Wu)")):
        x, meta = wu.read(gse)
        x = x[x.index.isin(sym.index)].dropna()
        g = sym.reindex(x.index)
        best = x.mean(1).groupby(g).idxmax()
        x = x.loc[best.values].set_axis(best.index)
        out[name] = (x.T * np.log(2), (meta.batch + meta.subject).to_numpy(), meta.hour.to_numpy(float))
    s, m, g = olmo._read()
    g = g.dropna()
    x = m.loc[g.index].dropna()
    x = x.set_axis(g.reindex(x.index).to_numpy())
    x = x.loc[x.mean(1).sort_values(ascending=False).index]
    x = x[~x.index.duplicated()]
    for layer in olmo.LAYERS:
        q = s[s.layer == layer]
        out[f"{layer} (del Olmo)"] = (x[q.gsm].T * np.log(2), q.subject.to_numpy(), q.clock_h.to_numpy(float))
    for k, (x, s, h) in out.items():
        x.columns = [canonical(str(g)) for g in x.columns]
        out[k] = (x.loc[:, ~x.columns.duplicated()], s, h)
    return out


def external_set(name, k, x, subject, hour, stat):
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([5751, k])
    keep = np.array([g in x.columns for g in G])
    raw, codes = x[list(G[keep])].to_numpy(float), pd.factorize(subject)[0]
    others = x[[g for g in x.columns if g not in set(G)]].to_numpy(float)
    level, l14 = others.mean(0), raw.mean(0)
    i = (level >= l14.min()) & (level <= l14.max())
    r = A.centre(others[:, i], codes)[0]
    a = np.median(r, 1)
    y = A.centre(raw - a[:, None], codes)[0]
    p, r2 = follows(y, codes, hour, rng)
    rows = series(name, y, codes, A.centre(r - a[:, None], codes)[0], level[i], l14, rng, 30, 100, 999, (stat,), stat == "U1", keep)
    print(name, y.shape, f"subjects {codes.max() + 1} other genes {i.sum()} p_hour {p:.3f}", {q: (round(v, 3) if isinstance(v, float) else v) for q, v in rows[0].items()}, flush=True)
    return [dict(samples=len(y), genes=int(keep.sum()), p_hour=p, R2_hour=r2, **q) for q in rows]


def simulated(kind, n, strength, bent, seed, stats, sequence):
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([575, M.KINDS.index(kind), n, int(10 * strength), bent, seed])
    y = simulate(kind, n, strength, bent, rng)
    return dict(kind=kind, n=n, strength=strength, bent=bent, seed=seed, **everything(y, np.zeros(n, int), rng, 199, stats, sequence))


def simulate(kind, n, strength, bent, rng):
    """The generator of `a572.simulated`."""
    amp = R.AMP * (np.exp(rng.normal(0, M.SD_LOG, 14)) if bent else 1)
    psi = R.PSI + (rng.normal(0, M.SD_H, 14) / A.HOURS if bent else 0)
    if kind in M.WINDOW:
        phase = (rng.uniform(*M.WINDOW[kind], n) + rng.normal(0, 1, n)) / A.HOURS
        signal = strength * np.exp(rng.normal(0, 0.3, n))[:, None] * amp * np.cos(phase[:, None] - psi)
    elif M.ARMS[kind] is None:
        signal = strength / np.sqrt(2) * amp * rng.standard_normal((n, 1))
    else:
        signal = strength / np.sqrt(2) * amp * sum(a * rng.standard_normal((n, 1)) * m for a, m in zip(M.ARMS[kind], (R.MORNING, ~R.MORNING)))
    offset, depth = rng.normal(0, 0.15, (n, 1)), 3e6
    counts = rng.poisson(depth * np.exp(rng.uniform(np.log(2e-5), np.log(3e-4), 14) + offset + signal + rng.normal(0, 0.25, (n, 14))))
    y = np.log(np.maximum(counts, 0.5) / depth) - offset - rng.normal(0, 0.05, (n, 1))
    return y - y.mean(0)


def simulation(jobs, kinds, reps, first, name, stats, sequence):
    rows, t0 = [], time.time()
    for c in itertools.product(kinds, (30, 65), (0.5, 1.0), (False, True)):
        rows += Parallel(jobs)(delayed(simulated)(*c, s, stats, sequence) for s in range(first, first + reps))
        print(f"{time.time() - t0:6.0f} s", c, flush=True)
    d = pd.DataFrame(rows)
    save(d, name, ["kind", "n", "strength", "bent"])
    print(called(d).groupby("kind")[[c for c in ("U1_call", "U2_call", "sequence", "LR_alone") if c in d]].mean().round(3).to_string())


def units(stat):
    rows = []

    def unit(name, group, X14, Xref, depth, strata, n_boot, rng, residual=None, y14=None):
        raw = np.log(np.maximum(np.asarray(X14, float), 0.5) / np.asarray(depth, float)[:, None])
        y, codes = A.centre(raw if y14 is None else y14, strata)
        a, r, _ = A.offset_from(Xref, depth, raw.mean(0), strata, residual)
        if r.shape[1] >= A.MIN_REF:
            rng = np.random.default_rng([5752, len(rows)])
            rows.append(dict(unit=name, group=group, n=len(y), **everything(A.centre(y - a[:, None], strata)[0], codes, rng, 999, (stat,), stat == "U1")))
            print(rows[-1], flush=True)
    A.unit = unit
    for source in (A.lines, A.fetal, A.tumours):
        for _ in source(0, np.random.default_rng(0)):
            pass
    d = called(pd.DataFrame(rows))
    d.to_csv(OUT / "units.csv", index=False)
    print(d.round(3).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["gtex", "sim", "external", "fresh", "units", "check"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--stat", default="U1", choices=["U1", "U2"])
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    A.limit_threads(1)
    if a.part == "gtex":
        import anndata as ad
        from common import gtex
        h = ad.read_h5ad(gtex.LABELLED, backed="r")
        names = sorted(t for t in h.obs.tissue.astype(str).unique() if not t.startswith("Cells -"))
        h.file.close()
        d = pd.DataFrame(sum(Parallel(a.jobs)(delayed(gtex_tissue)(t, k) for k, t in enumerate(names)), []))
        d["positive"] = d.p_hour < 0.01
        save(d, "gtex", ["positive", "window", "kind"])
        print(called(d)[d.kind == "real"].drop(columns="kind").round(3).to_string())
    elif a.part == "sim":
        simulation(a.jobs, M.KINDS, 150, 0, "sim", ("U1", "U2"), True)
    elif a.part == "fresh":
        simulation(a.jobs, tuple(M.ARMS), 400, 1000, "fresh", (a.stat,), False)
    elif a.part == "external":
        d = pd.DataFrame(sum(Parallel(a.jobs)(delayed(external_set)(n, k, *v, a.stat) for k, (n, v) in enumerate(matrices().items())), []))
        save(d, "external", ["unit", "kind"])
        print(called(d)[d.kind != "real"].groupby("kind")[f"{a.stat}_call"].mean())
    elif a.part == "units":
        units(a.stat)
    else:  # U1 equals the package's LR'; loaders open (shapes only)
        from clocksync._core.pattern import likelihood_test
        rng = np.random.default_rng(0)
        for kind in ("clock, 8-18 h", "morning arm", "both arms together"):
            y = simulate(kind, 65, 1.0, False, rng)
            t = pd.DataFrame(np.exp(y) * 1e6, columns=R.GENES).assign(depth=1e10)
            s = time.time()
            print(kind, "package LR'", round(likelihood_test(t, A.WF, 0, None)["LR"], 6), {k: round(float(v), 3) for k, v in everything(y, np.zeros(65, int), rng).items() if not isinstance(v, (str, bool, np.bool_))}, round(time.time() - s, 1), "s")
        for k, (x, s, h) in matrices().items():
            print(k, x.shape, len(set(s)), sorted(set(h)), [g for g in G if g not in x.columns])
