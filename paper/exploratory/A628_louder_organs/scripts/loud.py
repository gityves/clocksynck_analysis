"""A628: does the same kind of cell swing more in an organ with a stronger clock?

    A = maps628.atlas()                       who makes a gene's mRNA, per GTEx tissue
    G = {g: Group(g, A) for g in STATES}      sudden deaths, intensive care: rhythm of every gene and strength of every organ's own clock, both as slopes on the
                                              clock state of the donor's other organs
    M = Made(G, A)                            genes that one kind of supporting cell makes (share of the mRNA >= 0.6) in at least two organs; tissues whose clock
                                              mRNA comes mostly from that kind of cell are left out for it (smooth muscle in the walls of artery, gut, uterus)
    K = {c: curves(...)}                      per kind of cell and organ: likelihood of the log amplitude u of its rhythm
    x                                         log strength of every organ's own clock, `calibrated` for its error
    Slope([(x, curves, tau), ...], perm)      s: amplitude ~ strength ** s, test and interval

Two readings of s. *between*: organs against each other, mean of the two states. *change*: what an organ's clock loses or gains in intensive care against what its
supporting cells lose or gain; same organ, same genes, same kind of cell, so whatever is fixed in an organ drops out. *both*: one s for the two.

Size. A gene belongs to a class (how rhythmic it is), an organ stretches all classes by one factor exp(u); so every gene is its own control, compared between the
organs that make it, and a few very rhythmic genes do not decide. An organ whose rhythms cannot be read has a flat curve and no say.
Slope. u = m + s x + scatter (SD tau, fixed beforehand; every kind of cell has its own m). Test and interval: strengths exchanged between organs, the same exchange
for all kinds of cell (score test at every s; values that are not rejected make the interval), so neither tau nor scatter shared by the cells of an organ matters
for its validity.
The same functions read animals taken at recorded hours (`animals.Timed`), where both slopes are waves on the hour.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A624_makers/scripts"), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contexts as X  # noqa: E402
import daily as D  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

CELLS = ["fibroblast", "endothelium", "smooth muscle", "macrophage"]
STATES = ("sudden", "icu")
MADE, LEAST, DONORS = .6, 10, 50                                                       # share of the mRNA; genes per tissue; donors per tissue
MOST = .5                                                                              # a kind of cell that makes this much of a tissue's clock mRNA is that tissue's clock, not a supporting cell
TRAITS = ["age", "male", "ischaemic", "rin"]
CLASS = np.r_[0, 4.0 ** np.arange(-2, 5)]                                              # rhythm variance of a gene, in steps of 4 (one class without rhythm)
STEP = .1
U = np.round(np.arange(-3.5, 3.501, STEP), 1)                                          # log amplitude of an organ
GRID = np.round(np.arange(-4.0, 6.001, .05), 2)                                        # s
TAU = dict(between=.35, change=.3)                                                     # scatter expected between organs (A293: a factor of 1.4), and between two states of one organ


# ---- tissues -----------------------------------------------------------------------------------------------------------------------------


def own_clock(t, group, m):
    """(clock state of the tissue itself, its error), read as `contexts.Body` does (which skips glands and sex organs)."""
    y, counts = X.expression(t.info["tissue"], m)
    r = m[m.hardy.isin(X.GROUPS[group]) & (m.tissue == t.info["tissue"])].set_index("donor")
    y, w = y.loc[r.index], C.restrict(C.CLOCK, y.columns)
    q, z = np.linalg.qr(np.c_[np.ones(len(r)), X.design(r)])[0], y[list(w.genes)].to_numpy(float)
    v, s = C._set_terms(C.Expression(pd.DataFrame(z - q @ (q.T @ z), index=r.index, columns=list(w.genes)), None, counts), w, np.zeros(len(r)))
    return pd.Series(v, index=r.index).loc[t.person].to_numpy(), np.eye(2) * float(np.mean(np.abs(v) ** 2) - max(s.mean(), 0)) / 2


class Group:
    """Donors of one manner of death. Tissues outside brain, blood and testis that have a map; amounts of the cell types out of genes and states (A624)."""

    def __init__(self, group, atlas, m=None, least=DONORS, amounts=True):
        m = X.meta() if m is None else m
        T = [t for t in X.organs(m, group, least=least) if t.info["tissue"] in atlas.share and t.organ != "brain"]
        self.group, self.P, self.meta = group, D.Panel(T, atlas, amounts=amounts), m
        self.names, self.organ, self.genes = self.P.names, self.P.organ, self.P.genes
        self.own = [L.two(own_clock(t, group, m)[0]) for t in T]
        self.set()

    def set(self, states=None, slopes=None, strength=None):
        """As read; or (power) planted: `states` (true, read) per tissue, `slopes` 2 x genes, `strength` log amplitude of the organ's own clock."""
        T, self.state = self.P.t, []                                                   # (body's clock, organ's clock, room left by the design), design taken out
        if states is None:
            self.P.set()
        else:
            self.P.set([r for _, r in states], [(t, b) for (t, _), b in zip(states, slopes)])
        for i, t in enumerate(T):
            B = L.basis(np.c_[np.ones(len(t.person)), t.design])
            pair = (L.two(t.states[0][0]), self.own[i]) if states is None else (states[i][1], self.own[i] + np.exp(strength[i]) * states[i][0])
            h, x = (v[:, 0] + 1j * v[:, 1] for v in (w - B @ (B.T @ w) for w in pair))
            self.state.append((h, x, np.clip(1 - np.sum(B**2, 1), .05, 1), float(np.trace(t.states[0][1]))))

    def halves(self, r):
        """r-th split of the donors: the panel's 20 groups of donors, 10 to each half."""
        p = np.random.default_rng([628, r]).permutation(self.P.n_groups)
        return p[: len(p) // 2], p[len(p) // 2:]

    def cells(self, part):
        """Mask over the panel's cells of donors."""
        return np.isin(np.arange(self.P.n_folds * self.P.n_groups) % self.P.n_groups, np.arange(self.P.n_groups) if part is None else part)

    def strength(self, part=None):
        """(log amplitude of every tissue's own clock per unit of the body's, its error); the error of the slope is taken out of its square."""
        out = []
        for i, (h, x, q, noise) in enumerate(self.state):
            k = np.ones(len(h), bool) if part is None else np.isin(self.P.G[i], part)
            h, x, q = h[k], x[k], q[k].sum()
            raw, S = np.vdot(h, h).real, np.vdot(h, h).real - q * noise
            c = np.vdot(h, x)
            e = np.sum(np.abs(x - c / raw * h) ** 2) / max(q - 1, 1) * raw / S**2
            out.append((.5 * np.log(max(abs(c / S) ** 2 - e, .05 * abs(c / S) ** 2, 1e-6)), np.sqrt(e / 2) / abs(c / S)))
        return tuple(np.array(out).T)

    def squares(self, i, part=None, cell=None):
        """Per gene of tissue i: squared slope on the body's clock, its error per axis."""
        k = self.cells(part)
        b, _, S, v = self.P.beta(i, k)
        Si = np.linalg.inv(S)
        return np.sum(b**2, 0), v * np.trace(Si @ self.P.hh[i][k].sum(0) @ Si) / 2

    def rest(self, i, part=None):
        """Per gene: variance between donors that is not the clock's."""
        return self.P.beta(i, self.cells(part))[3]

    def traits(self, i, genes=None):
        """{age, sex, time after death, RNA quality: (slopes per SD of the trait, their error variance)} at equal amounts of the cell types (each other, centre and
        class of death taken out; main axes left in). `genes`: these (nan: not measured) instead of the panel's genes of tissue i."""
        t = self.P.t[i]
        r = self.meta[self.meta.hardy.isin(X.GROUPS[self.group]) & (self.meta.tissue == t.info["tissue"])].set_index("donor").loc[t.person]
        F = r[TRAITS].astype(float)
        F = (F - F.mean()).fillna(0)
        F = F.loc[:, F.std() > 1e-9]
        Y = t.Y.copy()
        Y.columns = [D.canonical(c) for c in Y.columns]
        Y = Y.loc[:, ~Y.columns.duplicated()]
        amount = D.Panel.amount(Y, np.zeros((len(Y), 0)), self.P.atlas.own[t.info["tissue"]])[1]
        others = L.basis(np.c_[np.ones(len(F)), amount, t.design[:, F.shape[1]:]])     # contexts.design: these traits first
        y, f = Y.reindex(columns=self.genes[i] if genes is None else genes).to_numpy(float), (F / F.std()).to_numpy()
        y, f = y - others @ (others.T @ y), f - others @ (others.T @ f)
        inv = np.linalg.inv(f.T @ f)
        b = inv @ f.T @ y
        v = ((y - f @ b) ** 2).sum(0) / (len(y) - others.shape[1] - f.shape[1])
        return {n: (b[j], v * inv[j, j]) for j, n in enumerate(F)}

    def own_size(self):
        """Log spread between donors of every tissue's own clock state, what its clock genes share: a strength that does not use the body's clock."""
        out = []
        for t in self.P.t:
            v, noise = own_clock(t, self.group, self.meta)
            out.append(.5 * np.log(max(np.mean(np.abs(v) ** 2) - np.trace(noise), 1e-6)))
        return np.array(out)


# ---- genes ---------------------------------------------------------------------------------------------------------------------------------


def clock_share(atlas, tissue, cell):
    """Part of a tissue's clock mRNA that a kind of cell makes; clock genes weighted as in the clock state (squared amplitude)."""
    s = atlas.common[tissue]
    w = pd.Series(np.asarray(C.CLOCK.amp) ** 2, index=C.CLOCK.genes)
    w = w[[g for g in w.index if g in s.index]]
    return float((s.loc[w.index, cell] * w).sum() / w.sum()) if cell in s else 0.0


class Made:
    """share[cell]: genes x tissues, part of the mRNA that this kind of cell makes, nan where it makes less than MADE. The same genes for both states."""

    def __init__(self, G, atlas, made=MADE, strict=False, cells=CELLS):
        self.tissues = sorted({t for g in G.values() for t in g.names})
        at = {t: o for g in G.values() for t, o in zip(g.names, g.organ)}
        self.organ = [at[t] for t in self.tissues]
        self.organs, self.cells, self.share = sorted(set(self.organ)), cells, {}
        genes = {t: next(g.genes[g.names.index(t)] for g in G.values() if t in g.names) for t in self.tissues}
        for c in cells:
            W = {}
            for t in self.tissues:
                s = atlas.common[t]
                if c not in s or clock_share(atlas, t, c) >= MOST:
                    continue
                s = s[c].reindex(genes[t])
                if strict:                                                             # A624's own genes: share >= 0.8, three times any other cell type
                    s = s.where(atlas.own[t].reindex(genes[t]).map(lambda k: D.ONE_NAME.get(k, k), na_action="ignore") == c)
                s = s[s >= made]
                if len(s) >= LEAST:
                    W[t] = s
            W = pd.DataFrame(W).reindex(columns=self.tissues)
            organs = W.notna().T.groupby(np.array(self.organ)).any().T
            self.share[c] = W[organs.sum(1) >= 2].sort_index()

    def table(self, G, cell, values):
        """[genes x tissues of the group, ...] from `values(i, cell)`, a tuple of arrays over the genes of tissue i; squares become squares per mRNA of the cell."""
        W, F = self.share[cell].reindex(columns=G.names), None
        for i in np.flatnonzero(W.notna().sum(0) >= LEAST):
            v = values(i, cell)
            F = [np.full(W.shape, np.nan) for _ in v] if F is None else F
            at = G.genes[i].get_indexer(W.index)
            k = (at >= 0) & W.iloc[:, i].notna().to_numpy()
            for f, a in zip(F, v):
                f[k, i] = a[at[k]] / W.iloc[:, i].to_numpy()[k] ** 2
        return F

    def by_organ(self, names, u):
        """Tissue values -> one per organ of `self.organs` (mean over its tissues; nan: none)."""
        at = dict(zip(self.tissues, self.organ))
        s = pd.Series(u, index=[at[t] for t in names]).groupby(level=0).mean()
        return s.reindex(self.organs).to_numpy(float)


# ---- size of a kind of cell's rhythm in every organ ---------------------------------------------------------------------------------------


def curves(B2, noise, unit, axes=2, rounds=300, prior=1.0):
    """(units x U: log likelihood of the log amplitude, fit). B2: squared slope of every gene (rows) in every tissue (sum over `axes`; nan: not made there),
    noise: its error per axis, unit: organ (or organ in one state) of every tissue; tissues of one unit share its amplitude.

    With chance rho a gene keeps its class from tissue to tissue, otherwise it draws a new one; rho and the size of the classes are learned from all tissues together
    (EM; `prior`, SD of u, keeps a unit without readable rhythm finite there). The curve of a unit takes the classes of its genes from all other units."""
    ok, unit = np.isfinite(B2), np.asarray(unit)
    n_units = unit.max() + 1
    y, n = np.where(ok, B2, 0.0)[:, :, None], np.where(ok, noise, 1.0)[:, :, None]
    ok3, pi, rho, u = ok[:, :, None], np.full(len(CLASS), 1 / len(CLASS)), .5, np.zeros(n_units)
    floor = np.sum(np.where(ok3, axes * n, 0)) / ok.sum()
    base = max(np.sum(np.where(ok3, y - axes * n, 0)) / ok.sum(), 1e-3 * floor) / axes  # variance per axis of class "1"

    def density(u):
        V = base * np.exp(2 * u)[..., None] * CLASS + n
        lf = np.where(ok3, -.5 * axes * np.log(V) - y / (2 * V), 0.0)
        return V, lf

    for it in range(rounds):
        V, lf = density(u[unit][None])                                                 # genes x tissues x classes
        f = np.exp(lf - lf.max(2, keepdims=True))
        h = (f @ pi)[:, :, None]
        e = rho * f + (1 - rho) * h                                                    # genes x tissues x class of the gene
        le = np.where(ok3, np.log(e), 0)
        lw = np.log(pi) + le.sum(1)
        w = np.exp(lw - lw.max(1, keepdims=True))
        w = (w / w.sum(1, keepdims=True))[:, None]
        same = rho * f / e
        new = np.where(ok, np.sum(w * (1 - same), 2), 0)[:, :, None]                   # chance that the class was drawn anew
        fresh = np.where(ok3, new * pi * f / h, 0)
        r = np.where(ok3, w * same, 0) + fresh                                         # class of the gene in the tissue
        q = (V - n) / V                                                                # part of the variance that the unit stretches
        g1 = np.bincount(unit, np.sum(r * q * (y / V - axes), (0, 2)), n_units) - u / prior**2
        g2 = np.bincount(unit, 2 * axes * np.sum(r * q**2, (0, 2)), n_units) + 1 / prior**2
        step = np.clip(g1 / g2, -.5, .5)
        if it > 20 and np.max(np.abs(step - step.mean())) < 2e-3:
            break
        pi = w.sum((0, 1)) + fresh.sum((0, 1)) + 1e-3
        pi, rho, u = pi / pi.sum(), float(np.clip(1 - new.sum() / ok.sum(), .02, .98)), u + step
        base *= np.exp(2 * u.mean())
        u = u - u.mean()
    out = np.zeros((n_units, len(U)))
    others = lw[:, None] - np.stack([le[:, unit == o].sum(1) for o in range(n_units)], 1)      # genes x units x classes: what the other units say
    others = np.exp(others - others.max(2, keepdims=True))
    others /= others.sum(2, keepdims=True)
    for j, v in enumerate(U):
        _, lf = density(np.full((1, len(unit)), v))
        top = lf.max(2, keepdims=True)
        f = np.exp(lf - top)
        p = np.sum(others[:, unit] * (rho * f + (1 - rho) * (f @ pi)[:, :, None]), 2)
        out[:, j] = np.bincount(unit, np.where(ok, np.log(p) + top[:, :, 0], 0).sum(0), n_units)
    return out - out.max(1, keepdims=True), dict(rho=rho, rhythm=float(axes * base * np.sum(pi * CLASS)), classes=pi, u=u)


def level(V, unit, error=.05):
    """`curves` of a quantity that is read without error (half the log of variances): unit effects, gene effects taken out by least squares."""
    y, unit = .5 * np.log(np.maximum(V, 1e-12)), np.asarray(unit)
    ok, u = np.isfinite(y), np.zeros(unit.max() + 1)
    y = np.where(ok, y, 0)
    for _ in range(300):
        g = ((y - u[unit]) * ok).sum(1) / np.maximum(ok.sum(1), 1)
        new = np.bincount(unit, ((y - g[:, None]) * ok).sum(0)) / np.maximum(np.bincount(unit, ok.sum(0)), 1)
        new -= new.mean()
        if np.max(np.abs(new - u)) < 1e-6:
            break
        u = new
    return -((U - u[:, None]) ** 2) / (2 * error**2), dict(u=u)


class Sizes:
    """Curves of one log amplitude for all organs: .state[s] (organs x U, nan rows: not read there), .between, .change, and .u, its best values (states x organs).
    columns: list of (state, organ, arrays over the genes); how(arrays genes x columns ..., unit) -> (curves, fit)."""

    def __init__(self, M, G, columns, how):
        keys = sorted({(s, o) for s, o, _ in columns})
        unit = [keys.index((s, o)) for s, o, _ in columns]
        c, self.fit = how(*(np.stack(v, 1) for v in zip(*(v for *_, v in columns))), unit)
        self.state, self.u = np.full((len(G), len(M.organs), len(U)), np.nan), np.full((len(G), len(M.organs)), np.nan)
        for (s, o), v, u in zip(keys, c, self.fit["u"]):
            self.state[s, M.organs.index(o)], self.u[s, M.organs.index(o)] = v, u
        self.between, self.change = (self.state[0],) * 2
        if len(G) == 2:
            self.change = contrast(self.state[1], self.state[0])
            d = np.nanmean(self.u[1] - self.u[0])
            half = np.round(np.arange(-15, 16) * STEP, 1)                              # half the difference between the states, about d (SD 0.5)
            out = np.full((len(M.organs), len(U), len(half)), np.nan)
            for j, v in enumerate(half):
                a, b = (shifted(self.state[s], w) for s, w in ((0, -v), (1, v)))
                out[:, :, j] = np.where(np.isfinite(a), a, 0) + np.where(np.isfinite(b), b, 0) - (2 * v - d) ** 2 / (2 * .5**2)
            self.between = np.where(np.isfinite(self.state).any(0), total(out), np.nan)


def sizes(M, G, cell, values, axes=2, how=None):
    """`Sizes` of the genes that one kind of cell makes; `values(g, i, cell)`: (squares, errors) over the genes of tissue i of group g, or with `how` one quantity."""
    columns = []
    for s, g in enumerate(G.values()):
        T = M.table(g, cell, lambda i, c: values(g, i, c))                             # noqa: B023
        if T is not None:
            columns += [(s, g.organ[i], [v[:, i] for v in T]) for i in np.flatnonzero(np.isfinite(T[0]).sum(0) >= LEAST)]
    return Sizes(M, G, columns, how or (lambda y, n, unit: curves(y, n, unit, axes)))


def common_factor(b, var, unit, rounds=200):
    """`curves` of the factor by which a unit scales known signed effects (genes x tissues b, error variance var; nan: not measured); genes disagree: errors widened
    to their misfit."""
    ok, unit = np.isfinite(b) & np.isfinite(var), np.asarray(unit)
    w, b, u = np.where(ok, 1 / np.where(ok, var, 1), 0), np.where(ok, b, 0), np.zeros(unit.max() + 1)
    for _ in range(rounds):
        a = np.exp(u)[unit]
        g = (w * b * a).sum(1) / np.maximum((w * a**2).sum(1), 1e-12)                  # effect of every gene
        num, den = (np.bincount(unit, (w * z).sum(0)) for z in (b * g[:, None], np.repeat(g[:, None] ** 2, len(unit), 1)))
        new = np.log(np.maximum(num / den, .03))
        new -= new.mean()
        if np.max(np.abs(new - u)) < 1e-6:
            break
        u = new
    chi = (w * (b - g[:, None] * np.exp(u)[unit]) ** 2).sum() / (ok.sum() - len(g) - len(u))
    c = -.5 / max(chi, 1) * np.stack([np.bincount(unit, (w * (b - g[:, None] * np.exp(v)) ** 2).sum(0)) for v in U], 1)
    return c - c.max(1, keepdims=True), dict(u=u, chi=float(chi), effect=g)


def shifted(c, v):
    """Curve at u + v (beyond the grid: its last value)."""
    j = np.clip(np.arange(len(U)) + int(round(v / STEP)), 0, len(U) - 1)
    return c[:, j]


def total(c):
    top = c.max(-1, keepdims=True)
    return (np.log(np.exp(c - top).sum(-1, keepdims=True)) + top)[..., 0]


def contrast(a, b):
    """Curve of the difference of two log amplitudes, a - b, their common level unknown."""
    return total(np.stack([shifted(a, d) for d in U], 1) + b[:, None, :])               # organs x d x v: a(v + d) + b(v)


# ---- the slope ---------------------------------------------------------------------------------------------------------------------------


def strengths(M, G, own=False):
    """{"between": x, "change": x} over organs, `calibrated`; "raw", "error": states x organs. An organ is the mean of its tissues, and as well read as one of them.
    `own`: spread of the organ's own clock in place of its slope on the body's clock (taken as read without error)."""
    pair = [(v := g.own_size(), 0 * v) if own else g.strength() for g in G.values()]
    x, e = (np.stack([M.by_organ(g.names, v[j]) for g, v in zip(G.values(), pair)]) for j in (0, 1))
    both = np.isfinite(x).all(0)
    c = x - x[:, both].mean(1, keepdims=True)
    n = np.maximum(np.isfinite(c).sum(0), 1)
    out = dict(raw=x, error=e, between=calibrated(np.where(np.isfinite(c).any(0), np.nansum(c, 0) / n, np.nan), np.sqrt(np.nansum(e**2, 0)) / n))
    if len(x) == 2:
        out["change"] = calibrated(x[1] - x[0], np.sqrt((e**2).sum(0)))
    return out


def calibrated(x, error):
    """Strengths drawn to their mean by their reliability, so that their error does not flatten a slope."""
    k = np.isfinite(x)
    m, v = x[k].mean(), x[k].var(ddof=1)
    true = max(v - np.mean(error[k] ** 2), .1 * v)
    return np.where(k, m + true / (true + np.where(k, error, 1) ** 2) * (x - m), np.nan)


def exchanges(n_organs, n, rng):
    """First row: as it is."""
    return np.vstack([np.arange(n_organs), [rng.permutation(n_organs) for _ in range(n)]])


class Slope:
    """blocks: list of (x over organs, [curves organs x U, one per kind of cell], tau). Every curve has its own level m; one s for all. Slopes of data sets that
    share no organ list are added: one s, exchanges drawn for each."""

    M_GRID, MU = np.round(np.arange(-2.5, 2.501, .05), 2), np.round(np.arange(-7, 7.001, .05), 2)

    def __init__(self, blocks, perm, grid=GRID):
        self.grid, self.T, self.organs = grid, 0.0, 0
        for x, C_, tau in blocks:
            has = np.isfinite(x) & np.any([np.isfinite(c).all(1) for c in C_], 0)
            if has.sum() < 4:
                continue
            sub = np.argsort(np.argsort(perm[:, has], 1), 1)                           # the same exchange among the organs that have a strength
            xs = x[has] - x[has].mean()
            seen = np.zeros(has.sum(), bool)
            for c in C_:
                c = c[has]
                k = np.isfinite(c).all(1)
                if k.sum() < 4:                                                        # nothing to compare
                    continue
                seen |= k
                psi = np.zeros((len(grid), has.sum()))
                psi[:, k] = self._score(c[k], xs[k], tau)
                self.T = self.T + psi @ xs[sub].T                                      # s x exchanges
            self.organs = max(self.organs, int(seen.sum()))

    def __add__(self, other):
        out = object.__new__(Slope)
        out.grid, out.T, out.organs = self.grid, self.T + other.T, self.organs + other.organs
        return out

    def _score(self, c, x, tau):
        """s x organs: derivative of the log likelihood by the expected log amplitude m + s x, m at its best for every s."""
        K = np.exp(-((U[None] - self.MU[:, None]) ** 2) / (2 * tau**2))                # expected value x U
        w = np.exp(c) @ K.T
        psi = ((np.exp(c) * U) @ K.T / np.maximum(w, 1e-300) - self.MU) / tau**2       # organs x expected value
        at = (self.M_GRID[None, :, None] + self.grid[:, None, None] * x - self.MU[0]) / (self.MU[1] - self.MU[0])      # s x m x organs
        j = np.clip(at.astype(int), 0, len(self.MU) - 2)
        f, o = np.clip(at - j, 0, 1), np.arange(len(x))
        v = psi[o, j] * (1 - f) + psi[o, j + 1] * f
        g = v.sum(2)                                                                   # falls with m
        i = np.clip((g > 0).sum(1), 1, len(self.M_GRID) - 1)
        r = np.arange(len(self.grid))
        a = np.clip(g[r, i - 1] / np.where(g[r, i - 1] == g[r, i], 1, g[r, i - 1] - g[r, i]), 0, 1)[:, None]
        return v[r, i - 1] * (1 - a) + v[r, i] * a

    def read(self):
        """(estimate, lower and upper 95 % limit, two-sided p of 0)."""
        if np.ndim(self.T) == 0:
            return np.nan, np.nan, np.nan, np.nan
        t = self.T[:, 0]
        like = np.r_[0, np.cumsum((t[1:] + t[:-1]) / 2)]                               # its derivative by s is the statistic
        est = self.grid[np.argmax(like)]
        p = (np.abs(self.T) >= np.abs(t)[:, None] - 1e-12).mean(1)
        keep = np.r_[self.grid[p > .05], est]
        return float(est), float(keep.min()), float(keep.max()), float(p[np.argmin(np.abs(self.grid))])
