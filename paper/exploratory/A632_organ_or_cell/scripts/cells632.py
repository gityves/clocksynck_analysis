"""A632, part 2: gene, cell type or organ, inside single cell types of healthy atlases (untimed), for the cell types that sit in many organs.

    B = Bulk()                 GTEx, sudden deaths: slope of every gene per organ (amounts of the cell types out), who makes it (A624, A628)
    A = Atlas(name, B)         one atlas; states(w): clock state of every donor read in the OTHER cell types (factor score of A631)
    U = Unit(A, i, B)          cell type k of the atlas of organ b, genes that k makes there (share >= 0.5). Three predictions of their day, all from GTEx:
                                 own    their slopes in organ b itself
                                 cell   their slopes in other organs where k makes them too
                                 gene   their slopes in other organs where other cells make them (share < 0.1)
    U.T(h)                     how well each prediction fits the slopes read in the cells (3 numbers)
    U.F                        what T is on average if the cells hold the gene's part, the cell type's part, the organ's part of the bulk's rhythm (3 x 3), from GTEx alone,
                               donors and organs that make a prediction never those it is held against
    Pool(blocks).fit()         kept = (gene, cell type, organ): how much of each part of the bulk's rhythm is found inside the cells (1: as in whole tissue)

Organ and laboratory are not mixed up: the organ's part is what an atlas shares with GTEx, other people and another laboratory, for the same organ only.
A gene counts in a cell type only at a quarter or more of its highest level in the atlas (RNA that leaks between cells).
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A631_cells_inside_organs/scripts")]
import inside as I  # noqa: E402  (sets the paths of A626 and A628)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import daily as D  # noqa: E402
import maps628 as MP  # noqa: E402
import settings as W  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

S, X = I.S, D.X
LIMIT, LEAST, RHO, OWN_VAR = 11.6, 15, 10.0, .3                                        # chi-square of a daily gene (A624); donors per cell type; as A626; spread of the organs' parts (weights only)
MAKES, OTHERS, MIN_GENES = .5, .1, 30
CELLS = ["fibroblast", "endothelium", "smooth muscle", "macrophage"]
# atlas -> table of A610, organ of the map (None: no such tissue in GTEx); cell types renamed to those of the maps
MORE = {
    "colon Kong": ("colon_Kong", "colon"), "colon CRC controls": ("colon_CRC", "colon"), "eye": ("eye", None), "optic nerve": ("optic_nerve", None), "ileum IBD controls": ("ileum_IBD", None),
    "ileum Kong": ("ileum_Kong", None), "kidney": ("kidney", None), "endometrium": ("endometrium", None)}
NAMES = [("endothelium", r"endotheli"), ("fibroblast", r"fibroblast|stromal|interstitial"), ("smooth muscle", r"mural"), ("macrophage", r"macrophage|myeloid"), ("B / plasma cell", r"^(B|plasma)$"),
         ("T / NK cell", r"^(CD4_T|CD8_T|T_other|T|NK|Treg|ILC|lymphocyte)$"), ("mast cell", r"^mast$"), ("Schwann cell", r"glia_neuron"), ("melanocyte", r"melanocyte"), ("epithelium", r"epitheli|enterocyte|secretory|stem|progenitor|distal|tubule|Henle|duct")]
NEAR = [{"subcutaneous fat", "visceral fat"}, {"cortex", "striatum", "cerebellum"}, {"gut wall", "colon", "stomach"}, {"gullet mucosa", "gut wall"}]      # neither the same organ nor another one


def near(a, b):
    return a != b and any(a in k and b in k for k in NEAR)


class Bulk:
    """Per map organ: slopes in the frame of the organ's own clock, in units of the size of its programme. full[o] = (b, var); fold[o] = [(b learned without the fold,
    var, b in the fold, share of the fold)]; made[o]: {cell type: share of every gene}, nan where the gene is not in the map."""

    def __init__(self, group="sudden", kind="body"):
        m, self.A = X.meta(), MP.atlas()
        D.MAP_ORGAN.update({t: o for o, d in D.AT.ORGANS.items() for t in d["gtex"]})
        T = [t for t in X.organs(m, group, least=50, hours=True) if t.info["tissue"] in self.A.share]
        self.P = P = D.Panel(T, self.A, amounts=True)
        self.organ, self.genes = [D.MAP_ORGAN[t] for t in P.names], P.all
        self.organs = sorted(set(self.organ))
        own = {o: sum(t.info["own"] for t, q in zip(P.t, self.organ) if q == o) for o in self.organs}
        self.ahead = {o: float(np.angle(z)) if z else 0.0 for o, z in own.items()}     # how far the organ's own clock runs ahead of the body's
        if kind == "hour":
            P.set([L.two(t.states[1][0]) for t in P.t], exact=True)
        self.made = {}
        for o in self.organs:
            s = [self.A.common[t] for t, q in zip(P.names, self.organ) if q == o]
            s = sum(s) / len(s)
            self.made[o] = {k: s[k].reindex(self.genes).to_numpy(float) if k in s else np.where(self.genes.isin(s.index), 0.0, np.nan) for k in CELLS}
        self.read()

    def read(self, without=None):
        """Slopes from all donors (or without one group of them): learned in four fifths, read in the last fifth with the spread of the states of all donors (`Panel.split`)."""
        P, n, F = self.P, len(self.genes), self.P.n_folds
        T = [dict(at=P.pos[i], b=(q := P.beta(i, P.cells(None, without)))[0], var=q[3] * np.trace((inv := np.linalg.inv(q[2])) @ P.hh[i][P.cells(None, without)].sum(0) @ inv),
                  f=[P.split(i, f, without) for f in range(F)]) for i in range(len(P.names))]
        self.full, self.fold, self.size, self.prior = {}, {}, {}, {}
        for o in self.organs:
            I_ = [t for t, q in zip(T, self.organ) if q == o]
            z = np.exp(1j * self.ahead[o])
            turn = np.array([[z.real, -z.imag], [z.imag, z.real]])

            def mean(part):
                """Tissues of the organ by the inverse of their noise: (slopes, noise, weights per tissue)."""
                num, den = np.zeros((2, n)), np.zeros(n)
                for t in I_:                                                           # noqa: B023
                    x, v = part(t)
                    num[:, t["at"]] += x / v
                    den[t["at"]] += 1 / v
                with np.errstate(divide="ignore", invalid="ignore"):
                    return turn @ np.where(den > 0, num / den, 0), np.where(den > 0, 1 / den, np.inf)      # noqa: B023
            b, var = mean(lambda t: (t["b"], t["var"]))
            folds, num, den = [], 0.0, 0.0
            for f in range(F):
                l, vl = mean(lambda t: t["f"][f][:2])                                  # noqa: B023
                r, _ = mean(lambda t: (t["f"][f][2], t["f"][f][1]))                    # noqa: B023  same weights
                K = np.zeros((2, 2, n))                                                # both sides lost the same covariates: covariance of their errors
                for t in I_:
                    c = np.where(np.isfinite(vl[t["at"]]), vl[t["at"]] / t["f"][f][1], 0)
                    K[:, :, t["at"]] += t["f"][f][4][:, :, None] * (c**2 * t["f"][f][3])
                K = np.einsum("ab,bcg,dc->adg", turn, K, turn)
                j = np.sum(l**2, 0) > LIMIT / 2 * vl
                num, den = num + np.sum((l * r).sum(0)[j] - (K[0, 0] + K[1, 1])[j]), den + j.sum() / F
                folds.append((l, vl, r, K))
            s = self.size[o] = float(np.sqrt(max(num / max(den, 1), 1e-9)))
            self.full[o], self.fold[o] = (b / s, var / s**2), [(l / s, vl / s**2, r / s, K / s**2) for l, vl, r, K in folds]
            self.prior[o] = [prior(l, vl) for l, vl, *_ in self.fold[o]]
        return self

    def others(self, k, b, same=True, skip=None):
        """Organs a other than b (and `skip`), with the genes that cell type k makes there (`same`) or that other cells make there."""
        out = {}
        for a in self.organs:
            if a not in (b, skip) and not (b and near(a, b)) and not (skip and near(a, skip)):
                p = self.made[a][k]
                j = (p >= MAKES) if same else (p < OTHERS)
                j &= np.isfinite(self.full[a][1])
                if j.any():
                    out[a] = j
        return out

    def able(self):
        """Organs where at least three of the four supporting cell types make 100 genes or more: only these can stand for a wrong organ."""
        return [o for o in self.organs if sum(np.nansum(self.made[o][k] >= MAKES) >= 100 for k in CELLS) >= 3]

    @staticmethod
    def twice(q):
        """Genes in the lists of two organs that are not neighbours."""
        out = np.zeros(len(next(iter(q.values()))) if q else 0, bool)
        for a, j in q.items():
            for c, v in q.items():
                if a < c and not near(a, c):
                    out |= j & v
        return out

    @staticmethod
    def mean(parts, parts_len=0):
        """Mean over organs of [(slopes, var, genes)], weights 1 / (var + spread of the organs' parts); shrunk by its noise."""
        num, den = 0.0, 0.0
        for b, var, j in parts:
            w = np.where(j, 1 / (var + OWN_VAR), 0)
            num, den = num + b * w, den + w
        if np.ndim(den) == 0:
            return np.zeros((2, parts_len)), np.full(parts_len, np.inf)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(den > 0, num / den, 0), np.where(den > 0, 1 / den, np.inf)


class Atlas:
    def __init__(self, name, B: Bulk, seed=0, sets=0, still=None):
        self.name, self.B = name, B
        if name in MORE:
            f, self.organ = MORE[name]
            t = I.F.table(f)
            lab = t.cell.str.split(":").str[-1]
            part = np.where(lab.str.contains("ciliary|trabecular|head_|nerve_"), lab.str.split("_").str[0], "")
            plain = lab.str.replace(r"^(ciliary|trabecular|head|nerve)_", "", regex=True)
            t["cell"] = [next((k for k, p in NAMES if re.search(p, v)), None) for v in plain]
            t = t[t.cell.notna()]
            t["cell"] = t.cell + np.where(part[t.index] == "", "", "|" + pd.Series(part[t.index], index=t.index).astype(str))      # two places of one eye: two units
            g = [c for c in t if c not in S.META]
            first = t.groupby(["donor", "cell"], sort=False)                           # cell types that go under one name: molecules added
            t = pd.concat([first[["stratum", "age", "male", "study"]].first(), first[["n_cells", "depth"]].sum(), first[g].sum()], axis=1).reset_index()
        else:
            t = S.table(name)
            self.organ = S.ATLASES[name][0]
            if name == "lung Natri":
                t = t[t.donor.isin(W.split(name)[W.DONOR])]                            # donors that are not in the other lung atlas
        t = t[(t.n_cells >= S.MIN_CELLS) & (t.depth >= S.MIN_DEPTH) & (t.cell != "erythroid cell")]
        genes, self.u = [c for c in t.columns if c not in S.META], []
        for cell, q in t.groupby("cell"):
            q = q[q.stratum.map(q.stratum.value_counts()) >= 3].drop_duplicates("donor")
            if len(q) < LEAST:
                continue
            E = C.Expression.from_counts(q[genes].reset_index(drop=True), q.depth.to_numpy(float), min_cpm=5)
            b = L.basis(np.c_[np.ones(len(q)), S.design(q)])
            y = E.y.to_numpy(float).copy()
            y -= b @ (b.T @ y)
            use = ~E.y.columns.isin(list(C.EXCLUDED))
            U, d = L.main_axes(y[:, use], min(S.AXES, len(q) // 8))
            z = y - U @ (U.T @ y)                                                      # genes without the main axes
            at = B.genes.get_indexer(E.y.columns)
            k = at >= 0
            load = np.zeros((U.shape[1], len(B.genes)))
            load[:, at[k]] = ((U / d).T @ y)[:, k] * use[k]
            Q = np.c_[b, U]
            quiet = use & E.y.columns.isin(still)
            n, v = len(q), np.maximum((z**2).mean(0), 1e-9)
            K = (z[:, quiet] / np.sqrt(v[quiet])) @ (z[:, quiet] / np.sqrt(v[quiet])).T / max(quiet.sum(), 1)
            V = np.linalg.inv(np.eye(n) + RHO * K)
            V *= (n - Q.shape[1]) / np.trace(V - Q @ (Q.T @ V))
            Y, level = np.zeros((n, len(B.genes)), np.float32), np.full(len(B.genes), np.nan)
            Y[:, at[k]], level[at[k]] = z[:, k], E.level.to_numpy()[k]
            keep = E.y.columns[E.counts >= 3]
            self.u.append(dict(cell=cell, family=D.ONE_NAME.get(cell.split("|")[0], cell.split("|")[0]), donor=q.donor.to_numpy(), stratum=q.stratum.to_numpy(), y0=pd.DataFrame(y, columns=E.y.columns), counts=E.counts, keep=set(keep), Q=Q, V=V,
                               tr=float(np.trace(V - Q @ (Q.T @ V))), free=n - Q.shape[1], Y=Y, VY=(V @ Y).astype(np.float32), level=level, load=load, v=np.maximum((Y * (V @ Y)).sum(0) / max(n - Q.shape[1] - 2, 1), 1e-9)))
        if len(self.u) < 4:                                                            # a state read without one cell type needs at least three others
            self.u = []
            return
        self.donors = pd.Index(sorted({d for u in self.u for d in u["donor"]}))
        top = np.nanmax(np.stack([np.nan_to_num(u["level"], nan=-99) for u in self.u]), 0)
        mean = pd.concat([np.log(u["counts"] + 1) for u in self.u], axis=1).dropna().mean(1)
        self.sets = [C.Waveform(tuple(s), C.CLOCK.amp, C.CLOCK.psi, name="set") for s in I.pseudo_clock_genes(mean, sets, np.random.default_rng([6320, seed]), genes=C.CLOCK.genes)] if sets else []
        need = set(C.CLOCK.genes) | {g for w in self.sets for g in w.genes}
        for u in self.u:
            u["at"], u["good"] = self.donors.get_indexer(u["donor"]), np.nan_to_num(u["level"], nan=-99) >= np.maximum(top + I.LEVEL, -90)
            u["y0"] = u["y0"].loc[:, u["y0"].columns.isin(need)]

    def states(self, w=C.CLOCK, plant=None):
        """(h: cell types x donors, each read without the cell type itself; score of all; its error)."""
        x = np.full((len(self.u), len(self.donors)), np.nan, complex)
        for i, u in enumerate(self.u):
            c = C.restrict(w, u["keep"] & set(u["y0"].columns))
            if len(c.genes) >= 10:
                x[i, u["at"]] = C._set_terms(C.Expression(u["y0"][list(c.genes)], None, u["counts"]), c, np.zeros(len(u["donor"])))[0]
        z, v = I.Atlas.factor(x)
        k = np.isfinite(x).any(1)
        size = float(np.sqrt(np.sum(np.abs(z[k]) ** 2 / v[k]) / np.sum(1 / v[k])))     # one unit of the state -> units of the clock genes' rhythm, as in GTEx
        h, every, noise = I.Atlas.scores(self, x, z, v)
        return h * size, every * size, noise * size**2

    def order(self, rng):
        """Donors exchanged within strata, one exchange for all cell types."""
        key, stratum = rng.random(len(self.donors)), {}
        for u in self.u:
            stratum.update(zip(u["at"], u["stratum"]))
        s, to = np.array([stratum[i] for i in range(len(self.donors))]), np.arange(len(self.donors))
        for v in np.unique(s):
            j = np.flatnonzero(s == v)
            to[j] = j[np.argsort(key[j])]
        return to


def prior(b, var, rounds=40):
    """(part of the genes that are daily, their mean squared slope): most genes have no day, the others a normal one; EM over all genes."""
    k = np.isfinite(var)
    q, v = np.sum(b[:, k] ** 2, 0) / 2, var[k] / 2
    p, t = .15, max(np.quantile(q - v, .95), 1e-9)
    for _ in range(rounds):
        r = belong(q, v, p, t)
        w = r / (v + t) ** 2
        p, t = float(np.clip(r.mean(), .002, .9)), float(max(np.sum(w * (q - v)) / max(w.sum(), 1e-12), 1e-3 * np.median(v)))
    return p, 2 * t


def belong(q, v, p, t):
    with np.errstate(over="ignore", invalid="ignore"):
        return 1 / (1 + (1 - p) / p * (v + t) / v * np.exp(-q * (1 / v - 1 / (v + t))))


def expect(b, var, at, cov=None):
    """Expected slope of every gene given the slope read, its noise and the prior `at`; with cov (of the errors of b and of the slopes it is held against): also what these shared
    errors add to their product (Stein)."""
    p, t = at[0], at[1] / 2
    ok = np.isfinite(var)
    v = np.where(ok, var, 1) / 2
    r = np.where(ok, belong(np.sum(b**2, 0) / 2, v, p, t), 0)
    s = t / (t + v)
    if cov is None:
        return b * r * s
    J = s * (r * np.eye(2)[:, :, None] + r * (1 - r) * (1 / v - 1 / (v + t)) * b[:, None] * b[None])
    return b * r * s, np.where(ok, np.einsum("abg,bag->g", J, cov), 0)


def off(b, V):
    return b - (b @ V.T) @ V if len(V) else b


class Unit:
    KEYS = ("gene", "cell", "own")

    def __init__(self, A, i, B: Bulk, low=MAKES, organ=None):
        """`organ`: another organ in the place of the atlas' own, which is then left out of all predictions."""
        self.A, self.i, self.u = A, i, A.u[i]
        u, b, skip = self.u, organ or A.organ, A.organ if organ else None
        self.k, self.name = u["family"], f"{A.name} | {u['cell']}"
        same, other = B.others(self.k, b, True, skip), B.others(self.k, b, False, skip)
        self.has_own = b in B.organs
        two = B.twice(same)                                                            # made by the cell type in two other organs: one predicts, the other says what the prediction is worth
        self.J = np.flatnonzero(u["good"] & two & ((B.made[b][self.k] >= low) & np.isfinite(B.full[b][1]) if self.has_own else True))
        self.n, self.with_gene = len(self.J), int(B.twice(other)[self.J].sum())
        if self.n < 10:
            return
        J, V = self.J, u["load"]
        cut = lambda r: off(r, V)                                                      # noqa: E731  the cells were read without their main axes: neither has them the prediction
        self.w = 1 / u["v"][J]
        self.keys = [k for k in self.KEYS if k != "own" or self.has_own]
        # Every prediction is learned in four fifths of the donors, and (cell, gene) without one organ of its list in turn; M: what these same predictions are worth
        # against each programme, read in the last fifth of the donors (and in the organ left out). The atlas meets the mean of these predictions; P: their products.
        # Both for genes that other cells make in two other organs (1) and for the rest (0), where the gene's part cannot be read.
        both = B.twice(other)[J]
        self.M, pred = np.zeros((2, 3, 3)), np.zeros((3, 2, self.n))
        for f in range(B.P.n_folds):
            p, y, own = np.zeros((3, 2, self.n)), np.zeros((3, 2, self.n)), np.zeros((3, self.n))      # own: product of a prediction with its own programme
            for i, q in ((1, same), (0, other)):
                if not q:
                    continue
                den, at = np.zeros(self.n), prior(*B.mean([(*B.fold[c][f][:2], v) for c, v in q.items()]))
                for a, j in q.items():
                    x, there = B.mean([(*B.fold[c][f][:2], v) for c, v in q.items() if c != a and not near(a, c)], len(B.genes))
                    c = np.where(j & np.isfinite(there), 1 / (B.full[a][1] + OWN_VAR), 0)[J]
                    x, r = cut(expect(x, there, at))[:, J], cut(B.fold[a][f][2])[:, J]
                    p[i], y[i], own[i], den = p[i] + c * x, y[i] + c * r, own[i] + c * np.sum(x * r, 0), den + c
                d = np.where(den > 0, 1 / np.maximum(den, 1e-12), 0)
                p[i], y[i], own[i] = p[i] * d, y[i] * d, own[i] * d
            if self.has_own:
                l, vl, r, cov = B.fold[b][f]
                x, both_lost = expect(l, vl, B.prior[b][f], cov)
                p[2], y[2] = cut(x)[:, J], cut(r)[:, J]
                own[2] = np.sum(p[2] * y[2], 0) - both_lost[J]
            pred += p / B.P.n_folds
            for s, j in enumerate((~both, both)):
                m = np.einsum("g,iag,jag->ij", self.w * j, p, y)
                m[np.diag_indices(3)] = (own * self.w * j).sum(1)
                self.M[s] += m
        self.P = np.stack([np.einsum("g,iag,jag->ij", self.w * j, pred, pred) for j in (~both, both)])
        self.index = [i for i, k in enumerate(self.KEYS) if k in self.keys]
        self.pred = pred[self.index]
        self.Q = np.stack([u["VY"][:, J] @ (self.w * p).T for p in self.pred])         # predictions x donors x 2
        self.there = float(np.nanmean(np.where(np.stack(list(same.values()))[:, J], np.stack([B.made[a][self.k][J] for a in same]), np.nan)))         # share made by the cell type in the other organs, and here
        self.here = float(np.mean(B.made[b][self.k][J])) if self.has_own else self.there
        self.scale = B.size[b] if self.has_own else float(np.mean(list(B.size.values())))

    def plant(self, beta):
        """2 x 2 per prediction: what slopes `beta` (2 x genes, per unit of the clock) in the cells bring; see `T`."""
        J = self.J
        return np.stack([off(beta, self.u["load"])[:, J] @ (self.w * p).T for p in self.pred])

    def T(self, h, every, noise, order=None, true=None, X=None):
        """One number per prediction, in units of the bulk's programme. `true`, `X`: a state of every donor with planted slopes on it (`plant`)."""
        u = self.u
        at = u["at"] if order is None else order[u["at"]]
        a, b, e = h[self.i, at], every[at], noise[at]
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() < LEAST:
            return np.full(len(self.keys), np.nan)
        a, b = (L.two(np.where(ok, v, 0)) for v in (a, b))
        q = u["Q"] if ok.all() else np.linalg.qr(np.c_[u["Q"], np.eye(len(ok))[:, ~ok]])[0]
        a, b = (v - q @ (q.T @ v) for v in (a, b))
        raw = b.T @ u["V"] @ b
        w, R = np.linalg.eigh(raw - np.eye(2) * u["tr"] * e[ok].mean())
        inv = (R / np.maximum(w, .05 * np.trace(raw))) @ R.T
        out = np.einsum("ab,na,knb->k", inv, a, self.Q)
        if X is not None:
            r = np.where(ok[:, None], true[at], 0)
            r = r - q @ (q.T @ r)
            out = out + np.einsum("ab,na,nm,mc,kcb->k", inv, a, u["V"], r, X)
        return out / self.scale


def units(A, B, organ=None):
    """Units of an atlas: supporting cell types with enough genes that they make here and in two other organs."""
    U = [Unit(A, i, B, organ=organ) for i, u in enumerate(A.u) if u["family"] in CELLS]
    return [u for u in U if u.n >= MIN_GENES]


def worth(U):
    """F of every unit: what its predictions bring per unit of the gene's, the cell type's and the organ's part in the cells. One rule for all units: each programme is
    predicted by the same mixture of the predictions (weighted least squares over all units, M on P), so that F of a unit does not carry the noise of its own M."""
    for own in (True, False):
        V = [u for u in U if u.has_own == own]
        if not V:
            continue
        k = V[0].index
        P, M = (sum(getattr(u, m)[:, k][:, :, k] / u.w.mean() for u in V) for m in ("P", "M"))
        g, c = k.index(0), k.index(1)
        rule = [None, np.linalg.solve(P[1] + 1e-9 * np.trace(P[1]) * np.eye(len(k)), M[1])]
        l = [i for i in range(len(k)) if i != g]                                       # genes that the cell type makes wherever they are made: no prediction from other cells
        r = np.zeros((len(k), len(k)))
        r[np.ix_(l, l)] = np.linalg.solve(P[0][np.ix_(l, l)] + 1e-9 * np.trace(P[0]) * np.eye(len(l)), M[0][np.ix_(l, l)])
        r[:, g] = r[:, c] * np.clip(M[1][c, g] / M[1][c, c], 0, 1)                     # the gene's part of what a cell type shares between organs, as in the other genes
        rule[0] = r
        for u in V:
            m = np.zeros((len(k), 3))
            m[:, k] = sum(u.P[s][np.ix_(k, k)] @ rule[s] for s in (0, 1))
            cell = (m[:, 1] - m[:, 0]) / u.there
            u.F = np.stack([m[:, 0], cell, (m[:, 2] - m[:, 0] - u.here * cell) / u.here if own else np.zeros(len(k))], 1)
    return U


def draws(A, U, n, rng, w=C.CLOCK):
    """T of all units of an atlas, draws x numbers, with no real link: donors' states exchanged within strata. `w`: set of genes that the state is read from."""
    s = A.states(w)
    return np.array([np.concatenate([u.T(*s, order=A.order(rng)) for u in U]) for _ in range(n)])


class Pool:
    """Weighted least squares of T on F over atlases. blocks: [(units, T: numbers, T0: exchanged draws x numbers)]. kept = (gene, cell type, organ)."""

    PARTS = dict(three=np.eye(3), two=np.array([[1., 0], [1, 0], [0, 1]]), one=np.ones((3, 1)))      # gene, cell type, organ; what the cell type shares between organs, organ; all alike

    def __init__(self, blocks, parts="three", ridge=.1):
        self.b, D_ = [], self.PARTS[parts]
        for U, t, t0 in blocks:
            F = np.concatenate([u.F for u in U])
            ok = np.isfinite(t) & np.isfinite(t0).all(0) & (np.nanstd(t0, 0) > 0)      # a prediction of nothing says nothing
            F, t, t0 = F[ok] @ D_, t[ok], t0[:, ok]
            S = np.cov(t0.T).reshape(len(t), len(t))
            d = np.sqrt(np.diag(S))
            S = S * (1 - ridge) + np.diag(ridge * d**2)                                # draws are finite
            W = np.linalg.inv(S)
            self.b.append((F.T @ W @ F, F.T @ W @ t, F.T @ W @ t0.T))
        self.N, self.r = sum(b[0] for b in self.b), sum(b[1] for b in self.b)

    def fit(self, without=None):
        N, r = self.N, self.r
        if without is not None:
            N, r = N - self.b[without][0], r - self.b[without][1]
        return np.linalg.solve(N, r)

    def null(self):
        n = min(b[2].shape[1] for b in self.b)
        return np.linalg.solve(self.N, sum(b[2][:, :n] for b in self.b)).T

    def error(self):
        """Atlases left out in turn, never below the exchanged draws."""
        full = self.fit()
        J = np.array([self.fit(k) for k in range(len(self.b))])
        n = len(J)
        return np.sqrt(np.maximum((n - 1) / n * np.sum((J - full) ** 2, 0), self.null().var(0)))
