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


@dataclass
class Strength:
    a: np.ndarray  # batch x covariate: log variance of the shared rhythm per unit x
    g: np.ndarray  # batch x covariate: log variance of the own noise per unit x
    log_S: np.ndarray  # batch x organ: log(|G_k|^2 tr Sigma) at x = 0 (the organ's shared variance)
    log_psi: np.ndarray  # batch x organ
    loglik: np.ndarray
    params: dict


def _loglik(p, t):
    """Marginal log likelihood per batch and donor (Woodbury on the 2-dimensional shared state)."""
    scale = torch.exp(torch.einsum("bp,bdp->bd", p["g"], t["x"]))[:, :, None] * torch.exp(p["log_psi"])[:, None, :]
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
    l1, l2, l3 = torch.exp(p["L"][:, 0]), p["L"][:, 1], torch.exp(p["L"][:, 2])
    sxx, sxy, syy = l1 ** 2, l1 * l2, l2 ** 2 + l3 ** 2
    ds = sxx * syy - sxy ** 2
    q = torch.exp(-eta)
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
