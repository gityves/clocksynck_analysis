"""A569: is a clock a better explanation of the 14 genes' covariance than two arms that move on their own?"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A567_two_sided_pattern/scripts")]
import a567 as A  # noqa: E402
import numpy as np  # noqa: E402

OUT = HERE.parents[1] / "output"
GENES = A.GENES
AMP, PSI = np.asarray(A.WF.amp, float), np.asarray(A.WF.psi, float)
MORNING = A.PEAK < 13
ONE = np.ones((len(GENES), 1))
CLOCK = np.column_stack([AMP * np.cos(PSI), AMP * np.sin(PSI), ONE])
RIVAL = np.column_stack([AMP * MORNING, AMP * ~MORNING, ONE])
MASK = {"clock": np.array([[1, 1, 0], [1, 1, 0], [0, 0, 1.0]]), "rival": np.eye(3)}


def fit(C, L, mask, freedom, n_iter=400):
    """EM for covariance L S L' + D with loadings L known, over a batch of covariances (b x p x p): (log-likelihood, Sigma)."""
    C = np.asarray(C, float).reshape(-1, L.shape[0], L.shape[0])
    v = np.einsum("bii->bi", C)
    S, D = np.repeat((0.3 * mask * np.eye(3))[None], len(C), 0), 0.6 * v
    S[:, 2, 2] = 0.1 * v.mean(1)
    eye = np.eye(L.shape[0])
    for _ in range(n_iter):
        sigma = L @ S @ L.T + D[:, :, None] * eye
        B = S @ L.T @ np.linalg.inv(sigma)
        BC = B @ C
        E = S - B @ L @ S + BC @ np.swapaxes(B, 1, 2)  # full second moment: D needs it unmasked
        D = np.maximum(v - 2 * np.einsum("ik,bki->bi", L, BC) + np.einsum("ik,bkl,il->bi", L, E, L), 1e-3 * v)
        S = E * mask
    sigma = L @ S @ L.T + D[:, :, None] * eye
    ll = -0.5 * freedom * (np.linalg.slogdet(sigma)[1] + np.einsum("bij,bji->b", np.linalg.inv(sigma), C))
    return ll, sigma


def contrast(C, freedom):
    (a, sa), (b, sb) = fit(C, CLOCK, MASK["clock"], freedom), fit(C, RIVAL, MASK["rival"], freedom)
    return a - b, sa, sb


def rival_test(y, n_strata=1, n_boot=199, rng=None):
    """y: samples x 14 log fractions, offset removed on other genes, centred within strata."""
    rng = np.random.default_rng(rng)
    f = len(y) - n_strata
    T, clock, rival = contrast(y.T @ y / f, f)
    draws = {}
    for name, sigma in (("rival", rival[0]), ("clock", clock[0])):
        x = rng.standard_normal((n_boot, f, len(GENES))) @ np.linalg.cholesky(sigma).T
        draws[name] = contrast(np.swapaxes(x, 1, 2) @ x / f, f)[0]
    p_rival, p_clock = (1 + (draws["rival"] >= T[0]).sum()) / (n_boot + 1), (1 + (draws["clock"] <= T[0]).sum()) / (n_boot + 1)
    call = {(True, False): "two arms", (False, True): "one arm", (True, True): "neither", (False, False): "not decided"}[(p_rival < 0.05, p_clock < 0.05)]
    return dict(T=T[0], p_rival=p_rival, p_clock=p_clock, call=call)
