"""Strength of the body's rhythm and of an organ's own clock noise as functions of donor covariates (maximum likelihood).

Clock states beta_dk (donor d, organ k; clock plane, 2 numbers) with known measurement covariance S_dk:

    beta_dk = m_k + D_k x_d + M(G_k) f_d + u_dk + e_dk
    f_d  ~ N(0, Sigma exp(a . x_d))      the rhythm the donor's organs share: a = change of its log variance per unit x
    u_dk ~ N(0, psi_k exp(g . x_d) I)    the organ's own variation:           g = change of its log variance per unit x
    e_dk ~ N(0, S_dk)                    counting noise (and gene-level noise, when given)

M(G) rotates and scales (gain |G|, offset arg G). METHOD 3b in these terms: a change of drive moves a and leaves g at 0;
a change of damping gives g = a / 2; diluting the whole state (fewer clock cells) gives g = a.
The means may shift with x (D_k), so a covariate that displaces the clock genes without turning them is not read as
strength. The normal law of f sets the weighting only; intervals and p values come from donor resampling and permutation.

    d = States.from_dataset(ds, x)                   # x: donor x covariate table
    fit = estimate(d)                                # fit.a, fit.g (per covariate), fit.log_S (per organ, at x = 0)
    boot = estimate(d, weights=draws, start=fit)     # one row of donor weights per resample, solved together
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
import pandas as pd
import torch

torch.set_default_dtype(torch.float64)


@dataclass
class States:
    beta: np.ndarray  # donor x organ x 2 (0 where absent)
    cov: np.ndarray  # donor x organ x 3: xx, xy, yy of the measurement covariance
    seen: np.ndarray  # donor x organ, bool
    x: np.ndarray  # donor x covariate (the origin is the reference donor)
    donors: np.ndarray
    organs: list
    names: list

    @classmethod
    def from_dataset(cls, ds, x: pd.DataFrame, organs=None, min_organs: int = 3) -> "States":
        """States of a `clocksync.Dataset` for the donors of `x` with at least `min_organs` organs."""
        data = ds.data
        organs = list(organs or ds.compartments)
        x = x.dropna()
        ids = pd.Index(x.index.astype(str))
        keep = np.isin(data.compartment, organs) & np.isin(data.resection.astype(str), ids)
        i, k = ids.get_indexer(data.resection[keep].astype(str)), pd.Index(organs).get_indexer(data.compartment[keep])
        beta, cov, seen = np.zeros((len(ids), len(organs), 2)), np.zeros((len(ids), len(organs), 3)), np.zeros((len(ids), len(organs)), bool)
        beta[i, k], seen[i, k] = data.beta[keep], True
        cov[i, k] = np.stack([data.V[keep][:, 0, 0], data.V[keep][:, 0, 1], data.V[keep][:, 1, 1]], 1)
        ok = seen.sum(1) >= min_organs
        return cls(beta[ok], cov[ok], seen[ok], x.to_numpy(float)[ok], ids[ok].to_numpy(), organs, list(x.columns))

    def with_x(self, x) -> "States":
        return replace(self, x=np.asarray(x, float))

    def take(self, rows) -> "States":
        return replace(self, beta=self.beta[rows], cov=self.cov[rows], seen=self.seen[rows], x=self.x[rows], donors=self.donors[rows])

    def with_gene_noise(self, ds, groups: pd.Series) -> "States":
        """Gene-level noise added to the measurement covariance: tau2 of every organ and donor group, from the residuals off the
        clock plane. The own noise psi is then the variation of the clock state itself."""
        from clocksync._core.plane import gene_noise
        study, cov = ds.study, self.cov.copy()
        group = groups.set_axis(groups.index.astype(str)).reindex(self.donors).to_numpy()
        for j, organ in enumerate(self.organs):
            L = study.L[organ]
            for g in pd.unique(group):
                donors = self.donors[(group == g) & self.seen[:, j]]
                rows = (study.compartment == organ) & np.isin(study.resection, donors)
                if rows.sum() > 3:
                    noise = gene_noise(study.counts[rows], study.depth[rows], L, study.waveform) * L @ L.T
                    cov[(group == g) & self.seen[:, j], j] += [noise[0, 0], noise[0, 1], noise[1, 1]]
        return replace(self, cov=cov)


@dataclass
class Strength:
    a: np.ndarray  # batch x covariate: log variance of the shared rhythm per unit x
    g: np.ndarray  # batch x covariate: log variance of the own noise per unit x
    log_S: np.ndarray  # batch x organ: log(|G_k|^2 tr Sigma) at x = 0 (the organ's shared variance)
    log_psi: np.ndarray  # batch x organ
    loglik: np.ndarray
    params: dict


def _exp(x):
    """exp with its argument kept within +-30: a trial step of the optimiser that goes too far gives a large finite loss and is taken back,
    where an overflow would end the fit in NaN. No fitted value comes near the limits."""
    return torch.exp(torch.clamp(x, -30.0, 30.0))


def _loglik(p, t):
    """Marginal log likelihood per batch and donor (Woodbury on the 2-dimensional shared state)."""
    scale = _exp(torch.einsum("bp,bdp->bd", p["g"], t["x"]))[:, :, None] * _exp(p["log_psi"])[:, None, :]
    rxx, rxy, ryy = scale + t["cov"][..., 0], t["cov"][..., 1], scale + t["cov"][..., 2]
    det = rxx * ryy - rxy ** 2
    ixx, ixy, iyy = ryy / det, -rxy / det, rxx / det
    r = t["beta"] - p["m"][:, None] - torch.einsum("bkcp,bdp->bdkc", p["D"], t["x"])
    gx, gy = p["G"][:, None, :, 0], p["G"][:, None, :, 1]  # M(G) = [[gx, -gy], [gy, gx]]
    rx, ry = r[..., 0], r[..., 1]
    ex, ey = ixx * rx + ixy * ry, ixy * rx + iyy * ry
    w = t["seen"]
    bx, by = (w * (gx * ex + gy * ey)).sum(-1), (w * (-gy * ex + gx * ey)).sum(-1)
    jxx = (w * (gx * gx * ixx + 2 * gx * gy * ixy + gy * gy * iyy)).sum(-1)
    jyy = (w * (gy * gy * ixx - 2 * gx * gy * ixy + gx * gx * iyy)).sum(-1)
    jxy = (w * (-gx * gy * ixx + (gx * gx - gy * gy) * ixy + gx * gy * iyy)).sum(-1)
    # Sigma = L L' exp(eta): prior precision
    eta = torch.einsum("bp,bdp->bd", p["a"], t["x"])
    l1, l2, l3 = _exp(p["L"][:, 0]), p["L"][:, 1], _exp(p["L"][:, 2])
    sxx, sxy, syy = l1 ** 2, l1 * l2, l2 ** 2 + l3 ** 2
    ds = sxx * syy - sxy ** 2
    q = _exp(-eta)
    axx, axy, ayy = (syy / ds)[:, None] * q + jxx, (-sxy / ds)[:, None] * q + jxy, (sxx / ds)[:, None] * q + jyy
    da = axx * ayy - axy ** 2
    quad = (w * (rx * ex + ry * ey)).sum(-1) - (ayy * bx ** 2 - 2 * axy * bx * by + axx * by ** 2) / da
    logdet = (w * torch.log(det)).sum(-1) + torch.log(ds)[:, None] + 2 * eta + torch.log(da)
    return -0.5 * (quad + logdet)


def _start(d: States, batch: int, trend_means: bool) -> dict:
    """Moment start: organ means and variances, gains 1 rotated to the organ seen in most donors."""
    K, P = len(d.organs), d.x.shape[1]
    n = np.maximum(d.seen.sum(0), 1)
    m = (d.beta * d.seen[..., None]).sum(0) / n[:, None]
    r = (d.beta - m) * d.seen[..., None]
    z = r[..., 0] + 1j * r[..., 1]
    ref = int(np.argmax(n))
    G = np.ones((K, 2)) * [1.0, 0.0]
    for k in range(K):
        both = d.seen[:, k] & d.seen[:, ref]
        c = np.mean(z[both, k] * np.conj(z[both, ref])) if both.sum() > 5 and k != ref else 1.0
        G[k] = [np.cos(np.angle(c)), np.sin(np.angle(c))]
    v = np.maximum((np.abs(z) ** 2).sum(0) / n - (d.cov[..., 0] + d.cov[..., 2]).sum(0) / n, 1e-3)
    s = np.log(np.sqrt(np.median(v) / 4))
    out = dict(m=m, D=np.zeros((K, 2, P)), G=G, log_psi=np.log(v / 4), L=np.array([s, 0.0, s]), a=np.zeros(P), g=np.zeros(P))
    return {k: np.repeat(np.asarray(v_, float)[None], batch, 0) for k, v_ in out.items()}


def estimate(d: States, weights=None, x=None, start: Strength | None = None, fixed=(), trend_means=True,
             max_iter: int = 400, tol: float = 1e-7) -> Strength:
    """ML fit. `weights` (batch x donor): donor weights, e.g. bootstrap counts. `x` (batch x donor x covariate): covariates
    per batch, e.g. permutations. `fixed`: parameters held at their start ("a", "g"; tuples ("a", j) fix one covariate)."""
    w = np.ones((1, len(d.donors))) if weights is None else np.atleast_2d(np.asarray(weights, float))
    X = d.x[None] if x is None else np.asarray(x, float)
    B = max(len(w), len(X))
    ex = lambda v: torch.as_tensor(np.broadcast_to(v, (B,) + v.shape[1:]).copy())  # noqa: E731
    t = dict(beta=torch.as_tensor(d.beta)[None], cov=torch.as_tensor(d.cov)[None],
             seen=torch.as_tensor(d.seen.astype(float))[None], x=ex(X))
    w = ex(w)
    p0 = _start(d, B, trend_means) if start is None else \
        {k: np.repeat(v[:1], B, 0) if len(v) == 1 else v for k, v in start.params.items()}
    p = {k: torch.as_tensor(np.array(v)).requires_grad_(not (k in fixed or (k == "D" and not trend_means)))
         for k, v in p0.items()}
    mask = {k: torch.ones_like(p[k]) for k in ("a", "g")}
    for f in fixed:
        if isinstance(f, tuple):
            mask[f[0]][:, f[1]] = 0.0
    free = [v for v in p.values() if v.requires_grad]
    total = w.sum()

    def params():
        return {**p, "a": p["a"] * mask["a"], "g": p["g"] * mask["g"]}
    opt = torch.optim.LBFGS(free, lr=1.0, max_iter=max_iter, tolerance_grad=tol, tolerance_change=1e-11, history_size=30,
                            line_search_fn="strong_wolfe")

    def closure():
        opt.zero_grad()
        loss = -(w * _loglik(params(), t)).sum() / total * B
        if not torch.isfinite(loss):  # a trial step out of range: refused, so that the line search takes a shorter one
            for v in free:
                v.grad = torch.zeros_like(v)
            return torch.full_like(loss, 1e12)
        loss.backward()
        return loss
    opt.step(closure)
    with torch.no_grad():
        q = params()
        ll = (w * _loglik(q, t)).sum(1).numpy()
        q = {k: v.detach().numpy().copy() for k, v in q.items()}
    trS = np.exp(q["L"][:, 0]) ** 2 + q["L"][:, 1] ** 2 + np.exp(q["L"][:, 2]) ** 2
    return Strength(q["a"], q["g"], np.log((q["G"] ** 2).sum(-1)) + np.log(trS)[:, None], q["log_psi"], ll, q)


def bootstrap_weights(n: int, draws: int, rng, strata=None) -> np.ndarray:
    """Donor counts of `draws` bootstrap resamples (within `strata`)."""
    s = np.zeros(n, int) if strata is None else pd.factorize(np.asarray(strata))[0]
    out = np.zeros((draws, n))
    for q in np.unique(s):
        i = np.flatnonzero(s == q)
        for b in range(draws):
            np.add.at(out[b], rng.choice(i, len(i)), 1.0)
    return out


def simulate(d: States, params: dict, rng, radius_sd: float = 0.3) -> States:
    """States drawn at `d`'s design from fitted parameters: donor phases uniform, log-normal radii (not normal, as in life)."""
    n, K = d.seen.shape
    L = params["L"]
    chol = np.array([[np.exp(L[0]), 0.0], [L[1], np.exp(L[2])]])
    th, r = rng.uniform(0, 2 * np.pi, n), np.exp(rng.normal(0, radius_sd, n) - radius_sd ** 2)
    f = (np.stack([np.cos(th), np.sin(th)], 1) * (r * np.sqrt(2))[:, None]) @ chol.T
    f = f * np.exp(d.x @ params["a"] / 2)[:, None]
    G = params["G"]
    shared = np.stack([f[:, :1] * G[:, 0] - f[:, 1:] * G[:, 1], f[:, :1] * G[:, 1] + f[:, 1:] * G[:, 0]], -1)
    own = rng.normal(size=(n, K, 2)) * np.exp((params["log_psi"][None] + (d.x @ params["g"])[:, None]) / 2)[..., None]
    c = d.cov
    l1 = np.sqrt(np.maximum(c[..., 0], 1e-12))
    l2 = c[..., 1] / l1
    l3 = np.sqrt(np.maximum(c[..., 2] - l2 ** 2, 1e-12))
    z = rng.normal(size=(n, K, 2))
    noise = np.stack([l1 * z[..., 0], l2 * z[..., 0] + l3 * z[..., 1]], -1)
    mean = params["m"][None] + np.einsum("kcp,dp->dkc", params["D"], d.x)
    return replace(d, beta=np.where(d.seen[..., None], mean + shared + own + noise, 0.0))


# ---- a turning clock beside a displacement -----------------------------------------------------------------------------------
@dataclass
class TwoParts:
    """What the organs of a donor share, split into a clock that turns and a displacement along one axis:

        beta_dk = m_k + D_k x_d + M(G_k) f_d + r_k u s_d + own + counting noise
        f_d ~ N(0, exp(a . x_d) I)   the clock: donors' phases spread round the day, so it has no preferred axis
        s_d ~ N(0, exp(b . x_d))     a donor state (e.g. glucocorticoids) that moves every organ along one direction u

    The clock turns each organ's offset into its covariance with the others; a displacement is real-valued along u and shows in the
    pseudo-covariance E[z_j z_k], which a turning clock leaves at 0. Scales sit in G_k and r_k (values at x = 0)."""
    a: np.ndarray  # batch x covariate: log variance of the clock per unit x
    b: np.ndarray  # batch x covariate: log variance of the displacement per unit x
    g: np.ndarray  # batch x covariate: log variance of the own noise per unit x
    log_clock: np.ndarray  # batch x organ: log(2 |G_k|^2), the organ's clock variance at x = 0
    log_displacement: np.ndarray  # batch x organ: log(r_k^2)
    log_psi: np.ndarray
    loglik: np.ndarray
    params: dict

    @property
    def displacement_share(self) -> np.ndarray:
        """Displacement over clock plus displacement at x = 0, median over organs."""
        c, d = np.exp(self.log_clock), np.exp(self.log_displacement)
        return np.median(d / (c + d), axis=1)


def _loglik_two(p, t):
    scale = _exp(torch.einsum("bp,bdp->bd", p["g"], t["x"]))[:, :, None] * _exp(p["log_psi"])[:, None, :]
    rxx, rxy, ryy = scale + t["cov"][..., 0], t["cov"][..., 1], scale + t["cov"][..., 2]
    det = rxx * ryy - rxy ** 2
    ixx, ixy, iyy = ryy / det, -rxy / det, rxx / det
    r = t["beta"] - p["m"][:, None] - torch.einsum("bkcp,bdp->bdkc", p["D"], t["x"])
    gx, gy, c, s = p["G"][..., 0], p["G"][..., 1], torch.cos(p["theta"]), torch.sin(p["theta"])
    load = torch.stack([torch.stack([gx, -gy, p["r"] * c], -1), torch.stack([gy, gx, p["r"] * s], -1)], -2)  # B x K x 2 x 3
    w = t["seen"]
    ex, ey = ixx * r[..., 0] + ixy * r[..., 1], ixy * r[..., 0] + iyy * r[..., 1]
    e = torch.stack([ex, ey], -1) * w[..., None]
    b = torch.einsum("bkcq,bdkc->bdq", load, e)
    info = torch.stack([torch.stack([ixx, ixy], -1), torch.stack([ixy, iyy], -1)], -2) * w[..., None, None]
    J = torch.einsum("bkcq,bdkce,bkeh->bdqh", load, info, load)
    clock, disp = torch.einsum("bp,bdp->bd", p["a"], t["x"]), torch.einsum("bp,bdp->bd", p["b"], t["x"])
    prior = torch.stack([_exp(-clock), _exp(-clock), _exp(-disp)], -1)
    chol = torch.linalg.cholesky(J + torch.diag_embed(prior))
    half = torch.linalg.solve_triangular(chol, b[..., None], upper=False)[..., 0]
    quad = (r[..., 0] * e[..., 0] + r[..., 1] * e[..., 1]).sum(-1) - (half ** 2).sum(-1)
    logdet = (w * torch.log(det)).sum(-1) + 2 * clock + disp + 2 * torch.log(torch.diagonal(chol, dim1=-2, dim2=-1)).sum(-1)
    return -0.5 * (quad + logdet)


def estimate_two(d: States, weights=None, x=None, start: TwoParts | None = None, fixed=(), max_iter: int = 400,
                 angles=(0.0, 0.25, 0.5, 0.75)) -> TwoParts:
    """ML fit of `TwoParts`. Without a `start`, one fit per starting direction of the displacement (`angles`, in units of pi) and
    the best kept. `weights`, `x`, `fixed` as in `estimate` (parameters "a", "b", "g")."""
    if start is None:
        one = estimate(d, fixed=("a", "g"))
        base = {k: v[0] for k, v in one.params.items()}
        size = np.sqrt(np.exp(one.log_S[0]) / 2)
        unit = (base["G"][:, 0] + 1j * base["G"][:, 1]) / np.abs(base["G"][:, 0] + 1j * base["G"][:, 1])
        fits = []
        for angle in angles:
            P = d.x.shape[1]
            p0 = dict(m=base["m"], D=base["D"], G=np.column_stack([unit.real, unit.imag]) * 0.8 * size[:, None], r=0.6 * size,
                      theta=np.array([angle * np.pi]), log_psi=base["log_psi"], a=np.zeros(P), b=np.zeros(P), g=np.zeros(P))
            fits.append(_fit_two(d, {k: np.asarray(v, float)[None] for k, v in p0.items()}, None, None, fixed, max_iter))
        start = max(fits, key=lambda f: f.loglik[0])
        if weights is None and x is None:
            return start
    return _fit_two(d, start.params, weights, x, fixed, max_iter)


def _fit_two(d, p0, weights, x, fixed, max_iter) -> TwoParts:
    w = np.ones((1, len(d.donors))) if weights is None else np.atleast_2d(np.asarray(weights, float))
    X = d.x[None] if x is None else np.asarray(x, float)
    B = max(len(w), len(X))
    ex = lambda v: torch.as_tensor(np.broadcast_to(v, (B,) + v.shape[1:]).copy())  # noqa: E731
    t = dict(beta=torch.as_tensor(d.beta)[None], cov=torch.as_tensor(d.cov)[None], seen=torch.as_tensor(d.seen.astype(float))[None], x=ex(X))
    w = ex(w)
    p = {k: ex(np.asarray(v, float)).requires_grad_(k not in fixed) for k, v in p0.items()}
    mask = {k: torch.ones_like(p[k]) for k in ("a", "b", "g")}
    for f in fixed:
        if isinstance(f, tuple):
            mask[f[0]][:, f[1]] = 0.0

    def params():
        return {**p, **{k: p[k] * mask[k] for k in mask}}
    free = [v for v in p.values() if v.requires_grad]
    opt = torch.optim.LBFGS(free, lr=1.0, max_iter=max_iter, tolerance_grad=1e-7,
                            tolerance_change=1e-11, history_size=30, line_search_fn="strong_wolfe")

    def closure():
        opt.zero_grad()
        loss = -(w * _loglik_two(params(), t)).sum() / w.sum() * B
        if not torch.isfinite(loss):  # a trial step out of range: refused, so that the line search takes a shorter one
            for v in free:
                v.grad = torch.zeros_like(v)
            return torch.full_like(loss, 1e12)
        loss.backward()
        return loss
    opt.step(closure)
    with torch.no_grad():
        q = params()
        ll = (w * _loglik_two(q, t)).sum(1).numpy()
        q = {k: v.detach().numpy().copy() for k, v in q.items()}
    return TwoParts(q["a"], q["b"], q["g"], np.log(2 * (q["G"] ** 2).sum(-1)), np.log(q["r"] ** 2 + 1e-300), q["log_psi"], ll, q)


def simulate_two(d: States, params: dict, rng, radius_sd: float = 0.3) -> States:
    """States drawn from `TwoParts` parameters at `d`'s design: donor phases uniform with log-normal radii, normal displacements."""
    n, K = d.seen.shape
    phase, radius = rng.uniform(0, 2 * np.pi, n), np.exp(rng.normal(0, radius_sd, n) - radius_sd ** 2) * np.sqrt(2)
    f = radius * np.exp(1j * phase) * np.exp(d.x @ params["a"] / 2)
    s = rng.normal(size=n) * np.exp(d.x @ params["b"] / 2)
    G, u = params["G"][:, 0] + 1j * params["G"][:, 1], np.exp(1j * params["theta"][0])
    shared = f[:, None] * G + s[:, None] * params["r"] * u
    base = simulate(d, dict(params, G=np.zeros_like(params["G"]), L=np.zeros(3)), rng, radius_sd)
    return replace(d, beta=np.where(d.seen[..., None], base.beta + np.stack([shared.real, shared.imag], -1), 0.0))
