"""A610 (registered in paper/docs/registered_experiments.md): the outputs of bulk organs in the cell types of healthy organs.

    1. same cell type, different organs: the same output genes?          (atlas against atlas, no donor in common)
    2. bulk outputs in the cell type that expresses them: do they cycle there at the bulk's hour?
    3. does cell-type make-up explain an organ's own departure from the body's time?     (GTEx, no hours of death; aggregates only)

Every gene is read against h, the mean clock state of the donor's OTHER cell types: r_g = complex correlation of its log expression with h
(strata, age, sex, log depth and the main axes of the cell type's expression removed). Clock, clock-like and responsive genes are left out.

    python a610.py power       # noise only: h exchanged between donors, plus simulated profiles
    python a610.py score
"""
import argparse
import json
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A583_own_or_body/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a583 as G  # noqa: E402
import inventory as I  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, AXES, MIN_DONORS, N_NULL, N_COMP, N_BOOT, N_SPLIT = 610, 10, 15, 500, 200, 300, 20
ATLASES = [a for a in I.ATLAS if a != "heart DCM"]                                    # the same 45 donors as heart global
SITE = {"optic nerve": "eye", "ileum": "gut", "colon": "gut"}                          # organs that may share donors or are one tract: never paired
CORE = ("endothelial", "fibroblast", "mural", "macrophage")
CELL = [("endothelial", ("endothelial", "EC_arterial", "EC_capillary", "EC_venous")), ("fibroblast", ("fibroblast_stromal", "fibroblast", "stromal", "stellate")),
        ("mural", ("mural_smooth_muscle", "mural", "smooth_muscle")), ("macrophage", ("macrophage_DC", "macrophage", "myeloid", "microglia")),
        ("T", ("T", "CD4_T", "CD8_T", "T_other", "Treg", "lymphocyte")), ("plasma", ("plasma",)), ("B", ("B",)),
        ("epithelial", ("epithelial", "AT2", "AT1", "secretory", "ciliated", "multiciliated", "basal", "enterocyte", "hepatocyte", "proximal_tubule", "collecting_duct", "distal", "loop_of_Henle", "cholangiocyte"))]
TISSUES = {"Lung": "lung HLCA", "Heart - Left Ventricle": "heart global", "Heart - Atrial Appendage": "heart global", "Liver": "liver MASLD", "Colon - Transverse": "colon Kong",
           "Skin - Sun Exposed (Lower leg)": "skin", "Skin - Not Sun Exposed (Suprapubic)": "skin", "Adipose - Subcutaneous": "fat", "Breast - Mammary Tissue": "breast Kumar"}


def family(cell):
    name = cell.split(":")[-1]
    for p in ("ciliary_", "trabecular_", "head_", "nerve_", "subcutaneous_"):
        name = name.removeprefix(p)
    return next((f for f, v in CELL if name in v), name)


# ---- units: one cell type of one atlas ----------------------------------------------------------------------------------------------


def residual(Z, y):
    return y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]


def units(axes=AXES, companions=0):
    """Per cell type: donors, standardised residuals Y (donors x genes), clock state x (and companion clocks), all donors' tables of one atlas together."""
    out = []
    for a in ATLASES:
        t = I.table(a)
        t = t[(t.n_cells >= 50) & (t.depth >= 2e5)]
        genes = [c for c in t.columns if c not in I.META and not c.startswith("cov_")]
        for k, q in t.groupby("compartment"):
            q = q[q.stratum.map(q.stratum.value_counts()) >= 3].drop_duplicates("donor")
            if len(q) < MIN_DONORS:
                continue
            X = C.Expression.from_counts(q[genes].reset_index(drop=True), q.depth.to_numpy(float), min_cpm=5)
            cov = q[[c for c in q if c.startswith("cov_")]].reset_index(drop=True).assign(depth=np.log(q.depth.to_numpy(float)), cells=np.log(q.n_cells.to_numpy(float)))
            cov = cov.dropna(axis=1, how="all")
            lab = q.stratum.to_numpy()
            X = X.adjusted(cov)
            Y = X.without_axes(min(axes, len(q) // 8), labels=lab)
            clock = C.restrict(C.CLOCK, set(X.counts.index[X.counts >= 3]))
            if len(clock.genes) < 10:
                continue
            x, s = C._set_terms(Y, clock, lab)
            out.append(dict(atlas=a, organ=I.ATLAS[a][0], site=SITE.get(I.ATLAS[a][0], I.ATLAS[a][0]), cell=k, family=family(k), donor=q.donor.to_numpy(), lab=lab, X=Y, counts=X.counts,
                            cpm=np.exp(X.level) * 1e6, rna=float(q.depth.sum()), x=x, rel=float(max(s.mean(), 0) / np.mean(np.abs(x) ** 2))))
    return out


def universe(U, families=None, share=.7):
    """Genes counted (median >= 3) in most cell types; clock-like and responsive genes left out."""
    V = [u for u in U if families is None or u["family"] in families]
    n = pd.concat([(u["counts"] >= 3).rename(i) for i, u in enumerate(V)], axis=1).fillna(False).sum(1)
    return [g for g in n.index[n >= share * len(V)] if g not in C.EXCLUDED]


def others(U, key="x"):
    """h of every unit: reliability-weighted mean clock state of the donor's other cell types (no turning: one frame for all)."""
    H = []
    for i, u in enumerate(U):
        x = u[key] if u[key].ndim == 2 else u[key][:, None]
        num, den = np.zeros(x.shape, complex), np.zeros(len(x))
        for j, o in enumerate(U):
            if j == i or o["atlas"] != u["atlas"] or o["rel"] < .1:
                continue
            if u["atlas"] in ("eye", "optic nerve") and o["cell"].split(":")[1].split("_")[0] != u["cell"].split(":")[1].split("_")[0]:
                continue                                                               # same region of the eye only
            k = pd.Series(np.arange(len(o["donor"])), index=o["donor"]).reindex(u["donor"]).to_numpy()
            ok = np.isfinite(k)
            v = o[key] if o[key].ndim == 2 else o[key][:, None]
            num[ok] += o["rel"] * v[k[ok].astype(int)]
            den[ok] += o["rel"]
        H.append(np.where(den[:, None] > 0, num / np.maximum(den, 1e-9)[:, None], np.nan))
    return H


def centre(v, lab):
    v = v.copy()
    for s in np.unique(lab):
        v[lab == s] -= v[lab == s].mean(0)
    return v


def profile(Y, h, lab, rows=None):
    """draws x 2 genes: correlation of every gene with Re h and Im h (h: donors x draws), centred over genes."""
    if rows is not None:
        Y, h, lab = Y[rows], h[rows], lab[rows]
    Y, h = centre(Y, lab), centre(h, lab)
    Y = Y / np.maximum(np.sqrt((Y**2).sum(0)), 1e-9)
    s = np.sqrt((np.abs(h) ** 2).sum(0) / 2)
    R = np.stack([(h.real / s).T @ Y, (h.imag / s).T @ Y], 1)                          # draws x 2 x genes
    return (R - R.mean(2, keepdims=True)).astype(np.float32)


class Table:
    """All units on one gene universe; Gram matrices of their profiles (between-atlas entries are free of noise bias)."""

    def __init__(self, U, genes):
        H = others(U)
        self.U, self.genes, self.Y, self.h, self.lab = [], genes, [], [], []
        for u, h in zip(U, H):
            ok = np.isfinite(h[:, 0])
            n = pd.Series(u["lab"][ok]).value_counts()
            ok[ok] = pd.Series(u["lab"][ok]).map(n).to_numpy() >= 3
            if ok.sum() < MIN_DONORS:
                continue
            self.U.append({**u, "ok": ok})
            self.Y.append(u["X"].y.reindex(columns=genes).fillna(0.0).to_numpy(np.float32)[ok])
            self.h.append(h[ok, 0])
            self.lab.append(u["lab"][ok])
        self.organ = np.array([u["site"] for u in self.U])
        self.family = np.array([u["family"] for u in self.U])
        self.n = np.array([len(h) for h in self.h])

    def gram(self, draws):
        """draws: list (units) of draws x 2 x genes."""
        A = np.stack([d.reshape(len(d), -1) for d in draws], 1)
        return np.einsum("dig,djg->dij", A, A, optimize=True) / len(self.genes)

    def strength(self, rng, h=None, splits=N_SPLIT):
        """S_i: squared strength of a unit's profile without noise (two random halves of its donors)."""
        S = []
        for Y, hh, lab in zip(self.Y, h if h is not None else self.h, self.lab):
            v = []
            for _ in range(splits):
                z = np.zeros(len(lab), bool)
                for s in np.unique(lab):
                    m = rng.permutation(np.flatnonzero(lab == s))
                    z[m[: (len(m) + rng.integers(2)) // 2]] = True
                keep = lambda q: np.flatnonzero(q & (pd.Series(lab).map(pd.Series(lab[q]).value_counts()).fillna(0).to_numpy() >= 2))      # noqa: E731, B023
                a, b = keep(z), keep(~z)
                if len(a) >= 6 and len(b) >= 6:
                    v.append(np.sum(profile(Y, hh[:, None], lab, a) * profile(Y, hh[:, None], lab, b)) / Y.shape[1])
            S.append(np.mean(v) if v else np.nan)
        return np.array(S)

    def null(self, rng, n):
        """Profiles with h exchanged between donors of a stratum."""
        out = []
        for Y, h, lab in zip(self.Y, self.h, self.lab):
            P = np.repeat(h[:, None], n, 1)
            for s in np.unique(lab):
                m = np.flatnonzero(lab == s)
                P[m] = np.take_along_axis(P[m], np.argsort(rng.random((len(m), n)), 0), 0)
            out.append(profile(Y, P, lab))
        return out

    def boot(self, rng, n):
        out = []
        for Y, h, lab in zip(self.Y, self.h, self.lab):
            v = []
            for _ in range(n):
                r = np.concatenate([rng.choice(m, len(m)) for m in (np.flatnonzero(lab == s) for s in np.unique(lab))])
                v.append(profile(Y, h[:, None], lab, r)[0])
            out.append(np.array(v))
        return out


def alike(T, K, S, families=CORE):
    """draws: alikeness (0 unrelated, 1 the same outputs in the same proportions) of pairs of atlases in different organs, same and different cell
    type. Difference within pairs of atlases and cell types that both hold: [kk' + ll' - kl' - lk'] so that loud organs or cell types do not count."""
    ok, w = np.isin(T.family, families) & (S > 0), np.sqrt(np.maximum(S, 0))
    at = np.array([u["atlas"] for u in T.U])
    num, den = {"same": 0, "other": 0}, {"same": 0, "other": 0}
    names = sorted(set(at[ok]))
    cnt = 0
    for a, A in enumerate(names):
        for B in names[a + 1:]:
            i, j = np.flatnonzero(ok & (at == A)), np.flatnonzero(ok & (at == B))
            if T.organ[i[0]] == T.organ[j[0]]:
                continue
            both = set(T.family[i]) & set(T.family[j])
            if len(both) < 2:
                continue
            i, j = [k for k in i if T.family[k] in both], [k for k in j if T.family[k] in both]
            same = T.family[i][:, None] == T.family[j][None]
            wt = np.sqrt(T.n[i][:, None] * T.n[j][None])
            for name, m in (("same", same), ("other", ~same)):
                v = np.where(m, wt / wt[m].sum(), 0) * wt.mean() * len(both)
                num[name] = num[name] + np.einsum("dij,ij->d", K[:, i][:, :, j], v)
                den[name] = den[name] + np.sum(v * w[i][:, None] * w[j][None])
            cnt += 1
    s, o = num["same"] / den["same"], num["other"] / den["other"]
    return s, o, s - o, cnt


# ---- power --------------------------------------------------------------------------------------------------------------------------


def stage_power(_):
    rng = np.random.default_rng([SEED, 1])
    U = units()
    T = Table(U, universe(U, CORE))
    Z = T.null(rng, N_NULL)
    S = T.strength(rng, splits=8)                                                      # strength of each unit alone: no comparison between units is read
    Sn = np.array([T.strength(rng, [h[rng.permutation(len(h))] for h in T.h], 4) for _ in range(20)])
    P = pd.DataFrame([dict(atlas=u["atlas"], organ=u["organ"], cell=u["cell"], family=u["family"], donors=n, clock_reliability=u["rel"], strength=s, strength_null_q95=q) for u, n, s, q in zip(T.U, T.n, S, np.quantile(Sn, .95, axis=0))])
    P.to_csv(OUT / "power_units.csv", index=False)
    print(P[P.family.isin(CORE)].round(4).to_string(index=False))
    g, rows = 2 * len(T.genes), []
    med = float(np.median(S[np.isin(T.family, CORE) & (S > 0)]))
    s_true = np.where(S > 0, S, med)
    K0 = T.gram(Z)
    crit = np.quantile(alike(T, K0, s_true)[2], .95)
    for shared, typed in ((.0, .0), (.3, .0), (.2, .1), (.1, .2), (.1, .4)):           # parts of a unit's outputs common to all cells / to its cell type
        d = []
        for b in range(200):
            r = np.random.default_rng([SEED, 2, b])
            common, ty = r.standard_normal(g), {f: r.standard_normal(g) for f in set(T.family)}
            L = np.array([np.sqrt(shared) * common + np.sqrt(typed) * ty[f] + np.sqrt(1 - shared - typed) * r.standard_normal(g) for f in T.family]) / np.sqrt(2)
            D = [(z[b].reshape(-1) + np.sqrt(s) * v).astype(np.float32).reshape(1, 2, -1) for z, s, v in zip(Z, s_true, L)]
            a = alike(T, T.gram(D), s_true)
            d.append((a[0][0], a[1][0], a[2][0]))
        d = np.array(d)
        rows.append(dict(common=shared, cell_type=typed, same=d[:, 0].mean(), other=d[:, 1].mean(), difference=d[:, 2].mean(), sd=d[:, 2].std(), called=np.mean(d[:, 2] > crit), pairs=a[3]))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "power.csv", index=False)
    print(len(T.genes), "genes\n", R.round(3).to_string(index=False))
    gate = dict(genes=len(T.genes), false_calls=float(R.called[:2].max()), power_02=float(R.called[3]), power_01=float(R.called[2]))
    gate["passed"] = bool(gate["false_calls"] <= .1 and gate["power_02"] >= .8)
    # 2: smallest mean correlation at the bulk's hour that would be found
    M = mapping(U)
    q = np.array([carried(U, M, h=[h[rng.permutation(len(h))] for h in others(U)])["top"] for _ in range(100)])
    gate["mapping_detectable"] = float(2.8 * q.std())
    gate["mapping_passed"] = bool(gate["mapping_detectable"] <= .1)
    (OUT / "gate.json").write_text(json.dumps(gate, indent=1))
    print(json.dumps(gate, indent=1))


# ---- 2: bulk outputs in the cells that express them ------------------------------------------------------------------------------------


def programmes():
    t = pd.read_csv(HERE.parents[2] / "A582_disease_outputs/output/tissue_programmes.csv")
    w = C.shared_programme()
    shared = pd.DataFrame(dict(gene=w.genes, amp=np.abs(w.amp), hour=np.asarray(w.psi) / C.W24))
    return {k: t[t.tissue == k].set_index("gene") for k in TISSUES}, shared.set_index("gene")


def mapping(U):
    """gene x tissue: RNA share and level (CPM) per cell type; `top` = cell type of the highest level, `fold` over the next one."""
    own, shared = programmes()
    rows = []
    for t, a in TISSUES.items():
        V = [u for u in U if u["atlas"] == a]
        full = I.table(a)
        genes = [c for c in full.columns if c not in I.META and not c.startswith("cov_")]
        s = full.groupby("compartment")[genes].sum()
        s = s[full.groupby("compartment").n_cells.sum() >= 500]
        cpm = s.div(s.sum(1), axis=0) * 1e6
        rna = s.sum(1) / s.sum(1).sum()
        for kind, P in (("own", own[t]), ("shared", shared)):
            for g in P.index.intersection(cpm.columns):
                v = cpm[g].sort_values(ascending=False)
                sh = (cpm[g] * rna) / max((cpm[g] * rna).sum(), 1e-12)
                rows.append(dict(tissue=t, atlas=a, programme=kind, gene=g, hour=P.hour[g], amp=P.amp[g], top=v.index[0], top_cpm=v.iloc[0], fold=v.iloc[0] / max(v.iloc[1], 1e-3), most_rna=sh.idxmax(), most_rna_share=sh.max(),
                                 read=any(u["cell"] == v.index[0] and g in u["X"].y.columns for u in V)))
    return pd.DataFrame(rows)


def carried(U, M, h=None, shuffle=None, match=None, detail=False):
    """Mean correlation of the bulk's output genes with h at their bulk hour: in the cell type of highest level (`top`) and in the other cell types."""
    H = others(U) if h is None else h
    rows = []
    for (t, a, kind), m in M.groupby(["tissue", "atlas", "programme"]):
        for u, hh in zip(U, H):
            if u["atlas"] != a:
                continue
            ok = np.isfinite(hh[:, 0])
            y = u["X"].y
            q = m[m.gene.isin(y.columns)]
            if ok.sum() < MIN_DONORS or len(q) < 5:
                continue
            gene, hour = q.gene.to_numpy(), q.hour.to_numpy()
            if shuffle is not None:
                hour = shuffle.permutation(hour)
            if match is not None:
                gene = match_genes(u, gene, match)
            r = profile(y[gene].to_numpy(np.float32)[ok], hh[ok, :1], u["lab"][ok])[0]
            v = r[0] * np.cos(hour * C.W24) + r[1] * np.sin(hour * C.W24)
            rows.append(pd.DataFrame(dict(tissue=t, programme=kind, cell=u["cell"], gene=q.gene.to_numpy(), r=v, top=q.top.to_numpy() == u["cell"], n=int(ok.sum()))))
    R = pd.concat(rows)
    if detail:
        return R
    own = R[R.programme == "own"]
    w = lambda d: float(np.average(d.r, weights=np.sqrt(d.n))) if len(d) else np.nan      # noqa: E731
    sh = R[R.programme == "shared"].drop_duplicates(["cell", "gene"])
    return dict(top=w(own[own.top]), rest=w(own[~own.top]), shared_top=w(sh[sh.top]), shared_rest=w(sh[~sh.top]))


def match_genes(u, gene, rng):
    lev = u["X"].level.drop(labels=[g for g in u["X"].level.index if g in C.EXCLUDED], errors="ignore").sort_values()
    pos = np.searchsorted(lev.to_numpy(), u["X"].level[gene].to_numpy())
    return lev.index.to_numpy()[np.clip(pos + rng.integers(-40, 41, len(gene)), 0, len(lev) - 1)]


# ---- 3: make-up of the organ and its departure from the body's time ----------------------------------------------------------------------


def markers(U, n=30):
    """tissue -> cell type -> genes with the highest level there (>= 4 times the next), outside clock-like, responsive and output genes."""
    own, shared = programmes()
    out = {}
    for t, a in TISSUES.items():
        full = I.table(a)
        genes = [c for c in full.columns if c not in I.META and not c.startswith("cov_")]
        s = full.groupby("compartment")[genes].sum()
        s = s[full.groupby("compartment").n_cells.sum() >= 500]
        fam = [family(k) for k in s.index]
        cpm = (s.div(s.sum(1), axis=0) * 1e6).groupby(np.array(fam)).max()
        v = np.sort(cpm.to_numpy(), 0)
        fold, top = v[-1] / np.maximum(v[-2], 1), cpm.idxmax()
        bad = C.EXCLUDED | set(own[t].index) | set(shared.index)
        out[t] = {k: [g for g in cpm.loc[k][(top == k) & (fold >= 4) & (cpm.loc[k] >= 20)].sort_values(ascending=False).index if g not in bad][:n] for k in cpm.index}
        out[t] = {k: g for k, g in out[t].items() if len(g) >= 8}
    return out


def gtex(group, sets=0):
    from common import gtex as X
    warnings.filterwarnings("ignore")
    pb, don = X.load(hardy=G.GROUPS[group], genes="all", require_tod=False, min_donors=G.MIN_DONORS)
    pb = pb[~pb.compartment.str.startswith(tuple(s for s in G.SKIP if s != "Breast"))]
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth", "stratum", "n_cells")])
    genes, out = list(cols[~cols.duplicated(keep=False)]), []
    for t in sorted(pb.compartment.unique()):
        r = pb[pb.compartment == t].set_index("donor")
        out.append((t, C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5).adjusted(don.loc[r.index, ["age", "male", "ischaemic_h"]])))
    return out


def departure(E, scores, rng, weights):
    """Per tissue with scores: outputs per unit of the organ's own departure (own) and of the body's time (body), after the scores have been taken out
    of clock and output genes. h: clocks of other organs, untouched."""
    x0 = {t: pd.Series(C._set_terms(X, C.CLOCK, np.zeros(len(X.y)))[0], X.y.index) for t, X in E}
    shared, rows = C.shared_programme(), []
    for t, X in E:
        if t not in scores:
            continue
        w = C.restrict(shared, X.level.index)
        Q = scores[t]
        z = np.zeros(len(X.y))
        Y = X if Q is None else X.adjusted(pd.DataFrame(Q, index=X.y.index))
        x, y = C._set_terms(Y, C.CLOCK, z)[0], C._set_terms(Y, w, z)[0]
        o = pd.DataFrame({k: v for k, v in x0.items() if G.organ(k) != G.organ(t)}).reindex(X.y.index)
        A, B = [o[[c for c in o if G.organ(c) in s]].mean(axis=1).to_numpy() for s in halves(sorted({G.organ(c) for c in o}), t)]
        ok = np.isfinite(A) & np.isfinite(B)
        W = weights[t][:, ok]
        W = W / W.sum(1, keepdims=True)
        cov = lambda p, q: np.real(W @ (p * np.conj(q)) - (W @ p) * np.conj(W @ q))      # noqa: E731, B023
        p, q, a, b = x[ok], y[ok], A[ok], B[ok]
        s = cov(a, b)                                                                  # the body's time, free of noise
        xb, yb = (cov(p, a) + cov(p, b)) / 2, (cov(q, a) + cov(q, b)) / 2
        noise = np.real(np.mean(np.abs(x) ** 2 - C._set_terms(Y, C.CLOCK, z)[1]))
        rows.append(dict(tissue=t, n=int(ok.sum()), own_cov=cov(q, p) - yb * xb / s, own_var=cov(p, p) - noise - xb**2 / s, body_cov=yb, body_x=xb))
    n = np.array([r["n"] for r in rows], float)
    f = lambda k: sum(v * r[k] for v, r in zip(n, rows))                                # noqa: E731
    return dict(own=f("own_cov") / f("own_var"), body=f("body_cov") / f("body_x"), own_cov=f("own_cov"), own_var=f("own_var")), rows


def halves(o, t):
    o = list(np.random.default_rng([SEED, len(t)]).permutation(o))
    return set(o[: len(o) // 2]), set(o[len(o) // 2:])


def score_sets(E, mk, rng=None):
    """Marker scores per tissue (donors x cell types); rng: genes of the same level instead of the markers."""
    out = {}
    for t, X in E:
        if t not in mk:
            continue
        y = (X.y - X.y.mean()) / X.y.std()
        lev = X.level.drop(labels=[g for g in X.level.index if g in C.EXCLUDED]).sort_values()
        cols = []
        for k, g in mk[t].items():
            g = [v for v in g if v in y.columns]
            if len(g) < 5:
                continue
            if rng is not None:                                                        # random genes, but as coherent as they come: a block around one seed gene
                seed = lev.index[int(np.clip(np.searchsorted(lev.to_numpy(), X.level[g].median()) + rng.integers(-300, 301), 0, len(lev) - 1))]
                c = (y[lev.index].to_numpy().T @ y[seed].to_numpy()) / len(y)
                g = list(lev.index[np.argsort(-c)[: len(g)]])
            cols.append(y[g].mean(1).to_numpy())
        if cols:
            out[t] = np.array(cols).T
    return out


def make_up(group, U, n_random=100, n_boot=1000):
    E, mk = gtex(group), markers(U)
    rng = np.random.default_rng([SEED, 5])
    W = {t: np.vstack([np.ones(len(X.y)), rng.multinomial(len(X.y), np.ones(len(X.y)) / len(X.y), n_boot)]).astype(float) for t, X in E}
    real = score_sets(E, mk)
    none, r0 = departure(E, {t: None for t in real}, rng, W)
    left, r1 = departure(E, real, rng, W)
    one = {t: w[:1] for t, w in W.items()}
    rand = [departure(E, score_sets(E, mk, np.random.default_rng([SEED, 6, b])), rng, one)[0] for b in range(n_random)]
    q = lambda v: (float(v[0]), float(np.quantile(v[1:], .025)), float(np.quantile(v[1:], .975)))      # noqa: E731
    row = dict(group=group, tissues=len(r0))
    for name, d in (("as_measured", none), ("make_up_out", left)):
        for k in ("own", "body", "own_var", "own_cov"):
            row[f"{name}_{k}"], row[f"{name}_{k}_lo"], row[f"{name}_{k}_hi"] = q(d[k])
    for k in ("own_cov", "own_var"):
        lost = 1 - left[k] / none[k]
        row[f"lost_{k}"], row[f"lost_{k}_lo"], row[f"lost_{k}_hi"] = q(lost)
        c = np.array([1 - v[k][0] / none[k][0] for v in rand])
        row[f"lost_{k}_random_median"], row[f"lost_{k}_random_q95"], row[f"lost_{k}_p"] = np.median(c), np.quantile(c, .95), (1 + np.sum(c >= lost[0])) / (1 + len(c))
    row["own_random_median"] = np.median([v["own"][0] for v in rand])
    tis = pd.DataFrame([dict(group=group, tissue=a["tissue"], n=a["n"], cell_types=";".join(mk[a["tissue"]]), own_cov=a["own_cov"][0], own_cov_out=b["own_cov"][0], own_var=a["own_var"][0], own_var_out=b["own_var"][0]) for a, b in zip(r0, r1)])
    return row, tis


# ---- score --------------------------------------------------------------------------------------------------------------------------


def stage_score(_):
    gate, rng = json.loads((OUT / "gate.json").read_text()), np.random.default_rng([SEED, 3])
    q = lambda v: (float(np.quantile(v, .025)), float(np.quantile(v, .975)))           # noqa: E731
    res, pairs = [], []
    U = units()
    if gate["passed"]:
        for axes in (AXES, 0):
            V = U if axes == AXES else units(axes)
            T = Table(V, universe(V, CORE))
            shared = set(C.shared_programme().genes)
            for name, genes in (("all outputs", T.genes), ("without the shared outputs", [g for g in T.genes if g not in shared])):
                T = Table(V, genes)
                S = T.strength(rng)
                D = [profile(Y, h[:, None], lab) for Y, h, lab in zip(T.Y, T.h, T.lab)]
                K = T.gram(D)
                s, o, d, n = alike(T, K, S)
                Kb, K0 = T.gram(T.boot(rng, N_BOOT)), T.gram(T.null(rng, N_NULL))
                b, z = alike(T, Kb, S), alike(T, K0, S)
                # companion clocks: the clock's waveform on genes of the same level, the same genes in every cell type
                comp = companions(V, T, rng) if name == "all outputs" else []
                row = dict(axes=axes, genes=name, n_genes=len(genes), atlas_pairs=n, same=s[0], same_lo=q(b[0])[0], same_hi=q(b[0])[1], other=o[0], other_lo=q(b[1])[0], other_hi=q(b[1])[1],
                           difference=d[0], lo=q(b[2])[0], hi=q(b[2])[1], p_exchange=float((1 + np.sum(z[2] >= d[0])) / (1 + len(z[2]))))
                if len(comp):
                    row.update(companion_median=float(np.median(comp[:, 2])), companion_q95=float(np.quantile(comp[:, 2], .95)), p_companion=float((1 + np.sum(comp[:, 2] >= d[0])) / (1 + len(comp))),
                               companion_same=float(np.median(comp[:, 0])), companion_other=float(np.median(comp[:, 1])))
                for f in CORE:                                                         # one cell type against the other three
                    keep = [(T.family == f)]
                    m = [(i, j) for i in range(len(T.U)) for j in range(i) if T.organ[i] != T.organ[j] and S[i] > 0 and S[j] > 0 and T.family[i] in CORE and T.family[j] in CORE and (keep[0][i] or keep[0][j])]
                    for lab, mm in (("same", [p for p in m if T.family[p[0]] == T.family[p[1]]]), ("other", [p for p in m if T.family[p[0]] != T.family[p[1]]])):
                        w = np.array([np.sqrt(T.n[i] * T.n[j]) for i, j in mm])
                        den = np.sum(w * np.array([np.sqrt(S[i] * S[j]) for i, j in mm]))
                        v = np.array([np.sum(w * np.array([Q[i, j] for i, j in mm])) / den for Q in np.concatenate([K, Kb])])
                        row[f"{f}_{lab}"], row[f"{f}_{lab}_lo"], row[f"{f}_{lab}_hi"] = v[0], *q(v[1:])
                res.append(row)
                print(row, flush=True)
                if name == "all outputs":
                    at = np.array([u["atlas"] for u in T.U])
                    real = np.array([u["organ"] for u in T.U])
                    for i in range(len(T.U)):
                        for j in range(i):
                            if at[i] != at[j]:
                                pairs.append(dict(axes=axes, a=T.U[i]["cell"], atlas_a=at[i], b=T.U[j]["cell"], atlas_b=at[j], family_a=T.family[i], family_b=T.family[j], same_organ=real[i] == real[j], same_type=T.family[i] == T.family[j],
                                                  product=K[0, i, j], strength_a=S[i], strength_b=S[j], weight=np.sqrt(T.n[i] * T.n[j])))
                    if axes == AXES:
                        conserved(V)
        pd.DataFrame(res).to_csv(OUT / "alike.csv", index=False)
        pd.DataFrame(pairs).to_csv(OUT / "alike_pairs.csv", index=False)
    M = mapping(U)
    M.to_csv(OUT / "mapping.csv", index=False)
    if gate["mapping_passed"]:
        H, o = others(U), carried(U, M)
        z = pd.DataFrame([carried(U, M, h=[h[rng.permutation(len(h))] for h in H]) for _ in range(N_NULL // 2)])
        c = pd.DataFrame([carried(U, M, match=rng) for _ in range(N_COMP)])
        w = pd.DataFrame([carried(U, M, shuffle=rng) for _ in range(N_COMP)])
        R = pd.DataFrame([dict(reading=k, r=o[k], p_exchange=(1 + np.sum(z[k] >= o[k])) / (1 + len(z)), null_sd=z[k].std(), matched_genes_q95=c[k].quantile(.95), p_matched=(1 + np.sum(c[k] >= o[k])) / (1 + len(c)), hours_shuffled_q95=w[k].quantile(.95)) for k in o]
                         + [dict(reading="top minus rest", r=o["top"] - o["rest"], p_exchange=(1 + np.sum(z.top - z.rest >= o["top"] - o["rest"])) / (1 + len(z)), null_sd=(z.top - z.rest).std(), matched_genes_q95=(c.top - c.rest).quantile(.95), p_matched=(1 + np.sum(c.top - c.rest >= o["top"] - o["rest"])) / (1 + len(c)))])
        R.to_csv(OUT / "carried.csv", index=False)
        d = carried(U, M, detail=True)
        d.groupby(["tissue", "programme", "cell"]).agg(genes=("r", "size"), r=("r", "mean"), donors=("n", "first")).reset_index().merge(d[d.top].groupby(["tissue", "programme", "cell"]).agg(genes_top=("r", "size"), r_top=("r", "mean")).reset_index(), how="left").to_csv(OUT / "carried_cells.csv", index=False)
        print(R.round(4).to_string(index=False))
    rows, tis = zip(*[make_up(g, U) for g in G.GROUPS])
    pd.DataFrame(rows).to_csv(OUT / "make_up.csv", index=False)
    pd.concat(tis).to_csv(OUT / "make_up_tissues.csv", index=False)
    print(pd.DataFrame(rows).T.to_string())


def companions(U, T, rng):
    lev = pd.concat([u["X"].level.rename(i) for i, u in enumerate(U)], axis=1).dropna().mean(axis=1)
    pool = lev[[g for g in lev.index if g not in C.EXCLUDED]].sort_values()
    clock = pd.concat([u["X"].level.reindex(C.CLOCK.genes).rename(i) for i, u in enumerate(U)], axis=1).mean(axis=1)
    from clocksync.waveform import Waveform
    out = []
    sets = []
    for _ in range(N_COMP):
        pos, used = np.searchsorted(pool.to_numpy(), clock.to_numpy()), []
        for p in pos:
            g = pool.index[int(np.clip(p + rng.integers(-150, 151), 0, len(pool) - 1))]
            while g in used:
                g = pool.index[int(np.clip(p + rng.integers(-150, 151), 0, len(pool) - 1))]
            used.append(g)
        sets.append(Waveform(tuple(used), C.CLOCK.amp, C.CLOCK.psi, name="companion"))
    for u in U:
        u["xc"] = np.array([C._set_terms(u["X"], C.restrict(w, set(u["X"].y.columns)), u["lab"])[0] for w in sets]).T
    H = {(u["atlas"], u["cell"]): h for u, h in zip(U, others(U, "xc"))}
    hs = [H[u["atlas"], u["cell"]][u["ok"]] for u in T.U]
    P = [profile(Y, h, lab) for Y, h, lab in zip(T.Y, hs, T.lab)]
    K = T.gram(P)
    for c in range(N_COMP):
        S = T.strength(np.random.default_rng([SEED, 9, c]), [h[:, c] for h in hs], 4)
        a = alike(T, K[c:c + 1], S)
        out.append((a[0][0], a[1][0], a[2][0]))
    return np.array(out)


def conserved(U):
    """Per cell type: genes that go with the donor's clock in the same direction over organs (Stouffer sum of the correlations over organs)."""
    rows = []
    fam = [f for f, _ in CELL]
    for f in fam:
        V = [u for u in U if u["family"] == f]
        if len({u["site"] for u in V}) < 3:
            continue
        T = Table(U, universe(U, (f,), .6))
        idx = np.flatnonzero(T.family == f)
        z = {}
        for i in idx:
            r = profile(T.Y[i], T.h[i][:, None], T.lab[i])[0]
            m = z.setdefault(T.organ[i], [0, 0])
            dof = max(T.n[i] - len(np.unique(T.lab[i])) - 1, 3)
            m[0], m[1] = m[0] + np.sqrt(dof) * r * np.sqrt(dof), m[1] + dof
        org = sorted(z)
        Z = np.array([z[o][0] / np.sqrt(z[o][1]) for o in org])                        # organs x 2 x genes
        s = Z.sum(0) / np.sqrt(len(org))
        tot = np.hypot(*s)
        u = s / np.maximum(tot, 1e-9)
        along = np.einsum("oag,ag->og", Z, u)
        sd = np.sqrt(np.median(s**2) / .4549)                                          # inflation by co-expression
        for g in np.argsort(-tot)[:200]:
            rows.append(dict(family=f, gene=T.genes[g], organs=len(org), z=tot[g] / sd, hour=float(np.arctan2(s[1, g], s[0, g]) / C.W24 % 24), organs_same_direction=int((along[:, g] > 1).sum()), rank=len(rows)))
    pd.DataFrame(rows).to_csv(OUT / "conserved_genes.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("power", "score"))
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(8)
    globals()["stage_" + a.stage](a)
