"""One-step NB likelihood on counts with a latent host phase on a circular grid (spec `docs/alternative_method/clocksync_spec.pdf` §6, A458).

    log mu_ikg = log N_ik + s_ik + m_kg + A_g a_k r_i cos(phi_i + theta_k + delta_ik - psi_g),   X_ikg ~ NB(mu_ikg, alpha_g)
    phi_i ~ vM(phibar, kappa_0),   delta_ik ~ vM(0, kappa_k)

phi and delta share one J-point grid, so phi_j + delta_l falls on the grid at (j + l) mod J: the per-sample NB log-likelihood is
computed once per grid angle and the sum over delta is a circular log-convolution. The marginal likelihood is exact on the grid
and maximised by L-BFGS over all parameters (anchor compartment: a = 1, theta = 0).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import torch

W = 2 * np.pi / 24


@dataclass
class OneStepFit:
    compartments: list
    amplitude: np.ndarray  # a_k, relative to the anchor
    theta: np.ndarray  # radians; the compartment's clock reads later by theta / W hours
    kappa: np.ndarray  # own-deviation concentration per compartment
    kappa0: float
    phibar: float
    host_phase: np.ndarray  # posterior circular mean of phi_i (radians), per donor
    host_R: np.ndarray  # posterior resultant length of phi_i
    loglik: float
    n_iter: int
    converged: bool

    @property
    def offset_h(self) -> np.ndarray:
        return self.theta / W

    @property
    def own_R(self) -> np.ndarray:
        """Mean resultant length of the own deviation, I1(kappa) / I0(kappa)."""
        from scipy.special import i0e, i1e

        return i1e(self.kappa) / i0e(self.kappa)


def _vm_log(kappa, mu, grid):
    """Log von Mises weights normalised on the grid; kappa broadcast over leading dims."""
    e = kappa[..., None] * torch.cos(grid - mu[..., None])
    return e - torch.logsumexp(e, -1, keepdim=True)


class _Model(torch.nn.Module):
    def __init__(self, X, logN, mask, A, psi, ref, J):
        super().__init__()
        n, K, G = X.shape
        self.X, self.logN, self.mask, self.A, self.psi, self.ref = X, logN, mask, A, psi, ref
        self.grid = torch.arange(J, dtype=X.dtype) * (2 * np.pi / J)
        j = torch.arange(J)
        self.shift = (j[:, None] + j[None, :]) % J  # [j, l] -> grid index of phi_j + delta_l
        free = torch.ones(K, dtype=X.dtype)
        free[ref] = 0
        self.free = free
        y = torch.log((X + 0.5) / logN.exp()[..., None])
        w = mask[..., None].to(X.dtype)
        m0 = (y * w).sum(0) / w.sum(0).clamp(min=1)
        s0 = ((y - m0) * w).mean(-1)
        p = lambda v: torch.nn.Parameter(torch.as_tensor(v, dtype=X.dtype).clone())
        self.loga, self.theta = p(torch.zeros(K)), p(torch.zeros(K))
        self.logkap = p(torch.full((K,), np.log(4.0)))
        self.logk0, self.phibar = p(0.0), p(0.0)
        self.logr, self.s, self.m = p(torch.zeros(n)), p(s0), p(m0)
        self.logalpha = p(torch.full((G,), np.log(0.1)))

    def sample_ll(self):
        """NB log-likelihood (n, K, J) of each pseudobulk at each grid angle of phi + delta (lgamma(x + 1) dropped)."""
        a = (self.loga * self.free).exp()
        th = self.theta * self.free
        r = (self.logr - self.logr.mean()).exp()
        ang = self.grid[None, :, None] + th[:, None, None] - self.psi[None, None, :]  # (K, J, G)
        clock = self.A * a[:, None, None] * torch.cos(ang)  # (K, J, G)
        eta = (self.logN + self.s)[..., None, None] + self.m[None, :, None, :] + r[:, None, None, None] * clock[None]
        x = self.X[:, :, None, :]
        rr = (-self.logalpha).exp()
        lse = torch.logaddexp(rr.log(), eta)  # log(r + mu)
        ll = torch.lgamma(x + rr) - torch.lgamma(rr) + rr * (rr.log() - lse) + x * (eta - lse)
        return ll.sum(-1)

    def forward(self):
        LL = self.sample_ll()  # (n, K, J)
        J = LL.shape[-1]
        lpk = _vm_log(self.logkap.exp(), torch.zeros_like(self.logkap), self.grid)  # (K, L)
        Q = torch.logsumexp(LL[:, :, self.shift] + lpk[None, :, None, :], -1)  # (n, K, J): delta summed out
        Q = Q * self.mask[..., None].to(Q.dtype)
        lp0 = _vm_log(self.logk0.exp(), self.phibar, self.grid)  # (J,)
        post = lp0 + Q.sum(1)  # (n, J)
        return torch.logsumexp(post, -1).sum(), post


def fit(X, depth, mask, amp, psi, ref: int, compartments, J: int = 96, max_iter: int = 2000,
        starts_h=(0.0, 6.0, 12.0, 18.0)) -> OneStepFit:
    """X: (n, K, G) counts (any value where mask is False), depth: (n, K), mask: (n, K) bool, amp / psi: waveform (G,)."""
    dt = torch.float64
    X = torch.as_tensor(np.nan_to_num(np.asarray(X, float)), dtype=dt)
    logN = torch.as_tensor(np.log(np.where(mask, depth, 1.0)), dtype=dt)
    mask = torch.as_tensor(np.asarray(mask, bool))
    A, P = torch.as_tensor(amp, dtype=dt), torch.as_tensor(psi, dtype=dt)
    best = None
    for h in starts_h:
        mdl = _Model(X, logN, mask, A, P, ref, J)
        with torch.no_grad():
            mdl.phibar.fill_(h * W)
        opt = torch.optim.LBFGS(mdl.parameters(), lr=1, max_iter=max_iter, tolerance_grad=1e-6, tolerance_change=1e-10,
                                history_size=20, line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            loss = -mdl()[0]
            loss.backward()
            return loss

        opt.step(closure)
        st = opt.state[opt._params[0]]
        with torch.no_grad():
            ll, post = mdl()
        ll = float(ll)
        if np.isfinite(ll) and (best is None or ll > best[0]):
            best = (ll, mdl, post, st.get("n_iter", 0))
    ll, mdl, post, it = best
    with torch.no_grad():
        p = torch.softmax(post, -1)
        z = (p * torch.exp(1j * mdl.grid.to(torch.complex128))).sum(-1).numpy()
        free = mdl.free.numpy()
        return OneStepFit(list(compartments), np.exp(mdl.loga.numpy() * free), np.angle(np.exp(1j * mdl.theta.numpy() * free)),
                          np.exp(mdl.logkap.numpy()), float(np.exp(mdl.logk0)), float(mdl.phibar) % (2 * np.pi),
                          np.angle(z) % (2 * np.pi), np.abs(z), ll, int(it), int(it) < max_iter)


def from_table(table, genes, compartments=None):
    """Long table (donor, compartment, depth, genes...) -> X (n, K, G), depth (n, K), mask (n, K), donors, compartments."""
    comps = list(compartments) if compartments is not None else sorted(table.compartment.unique())
    donors = sorted(table.donor.unique())
    di, ki = {d: i for i, d in enumerate(donors)}, {k: i for i, k in enumerate(comps)}
    t = table[table.compartment.isin(comps)]
    X = np.zeros((len(donors), len(comps), len(genes)))
    N = np.ones((len(donors), len(comps)))
    M = np.zeros((len(donors), len(comps)), bool)
    ii, kk = t.donor.map(di).to_numpy(), t.compartment.map(ki).to_numpy()
    X[ii, kk] = t[list(genes)].to_numpy(float)
    N[ii, kk] = t.depth.to_numpy(float)
    M[ii, kk] = True
    return X, N, M, donors, comps


def simulate(n, K, amp, psi, rng, theta, a, kappa, kappa0=3.0, phibar=0.0, depth=2e7, alpha=0.05, r_sd=0.2, m=None):
    """Counts from the model (all donors in all compartments)."""
    from scipy.stats import vonmises

    G = len(amp)
    phi = vonmises.rvs(kappa0, loc=phibar, size=n, random_state=rng)
    delta = np.stack([vonmises.rvs(kappa[k], size=n, random_state=rng) for k in range(K)], 1)
    r = np.exp(rng.normal(0, r_sd, n))
    m = rng.normal(np.log(2e-5), 1.0, (K, G)) if m is None else m
    s = rng.normal(0, 0.1, (n, K))
    N = depth * np.exp(rng.normal(0, 0.3, (n, K)))
    eta = (np.log(N) + s)[..., None] + m[None] + (r[:, None, None] * a[None, :, None] * amp[None, None]
                                                  * np.cos(phi[:, None, None] + theta[None, :, None] + delta[..., None] - psi))
    mu = np.exp(eta)
    X = rng.negative_binomial(1 / alpha, 1 / (1 + alpha * mu))
    return X, N, np.ones((n, K), bool), phi
