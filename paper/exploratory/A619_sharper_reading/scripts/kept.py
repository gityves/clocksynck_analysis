"""Share that is kept, cases over controls, for cohorts within diseases (A619). Solved on a grid, no sampler.

    theta = log size of the rhythm, case / control;  a moment of an arm (P = Re E[y x*], or S, the clock's own variance) goes with exp(2 theta)
    cohort ~ N(disease, tau);   disease ~ mean + omega t(4 df)

The variance of a moment belongs to the size that is assumed, not to the one observed: else quiet clocks look certain or lose their weight."""
import numpy as np
from scipy import stats

TH = np.arange(-3, 1.5001, .02)
LEVEL = np.linspace(np.log(.02), np.log(3), 61)                          # log moment of the controls, any value equally likely
TAU = np.array([0, .03, .06, .09, .12, .16, .2, .25, .3, .4])
OMEGA = np.array([.02, .05, .08, .11, .15, .2, .25, .3, .4])
MEAN = np.arange(-.4, .41, .04)
Z95 = 1.645
_K = {t: (lambda k: k / k.sum(1, keepdims=True))(np.exp(-.5 * ((TH[:, None] - TH[None]) / t) ** 2)) for t in TAU[1:]}


def _logsum(v, axis):
    m = v.max(axis, keepdims=True)
    return np.squeeze(m, axis) + np.log(np.exp(v - m).sum(axis))


def moment_variance(m, tx, ty, noise, n, cross):
    """Variance of a mean moment over n persons with normal states. cross: P with total variances tx, ty; else S = total variance - noise."""
    return (tx * ty + m**2) / 2 / n if cross else (noise + m) ** 2 / n


def likelihood(e, tx, ty, n, extra, rho, cross, structure=0.0) -> np.ndarray:
    """Log-likelihood over TH from the moments e = (case, control) of one cohort; tx, ty: total variances of the two states per arm; n: effective
    persons per arm; extra: spread over that of normal states; rho: correlation of the two arms (pairs); structure: variance of the change between the
    arms that is not sampling (cell mix, inflammation), half for each arm."""
    p = np.exp(LEVEL)[:, None]
    q = p * np.exp(2 * TH)[None]
    noise = np.maximum(tx - e, .02 * tx)
    v1 = extra * moment_variance(q, tx[0], ty[0], noise[0], n[0], cross) + structure / 2
    v0 = np.broadcast_to(extra * moment_variance(p, tx[1], ty[1], noise[1], n[1], cross) + structure / 2, q.shape)
    c = rho * np.sqrt(v1 * v0)
    a, b, det = e[0] - q, np.broadcast_to(e[1] - p, q.shape), v1 * v0 - c * c
    return _logsum(-.5 * (v0 * a * a - 2 * c * a * b + v1 * b * b) / det - .5 * np.log(det), 0)


def cohort(z, w, boot, pairs, cross, x2, y2=None, sets=None) -> dict:
    """What `likelihood` needs, from per-sample terms. z: terms whose weighted mean is the moment; w: arms x samples; boot: draws x samples (counts);
    sets: samples x sets, z for matched gene sets in place of the clock: how much more it changes between the arms than sampling explains is `structure`."""
    y2 = x2 if y2 is None else y2
    scale = np.sqrt((w.sum(0) @ x2) * (w.sum(0) @ y2)) / w.sum()
    s = w.sum(1)
    mean = lambda v: w @ v / s                                                      # noqa: E731
    e, tx, ty, n = mean(z) / scale, np.maximum(mean(x2) / (w.sum(0) @ x2 / w.sum()), .05), np.maximum(mean(y2) / (w.sum(0) @ y2 / w.sum()), .05), s**2 / (w**2).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        b = np.array([(boot * a) @ z / (boot @ a) for a in w]) / scale
    b = b[:, np.isfinite(b).all(0)]
    v = np.array([moment_variance(e[i], tx[i], ty[i], max(tx[i] - e[i], .02 * tx[i]), n[i], cross) for i in (0, 1)])
    extra = float(np.clip(np.exp(np.mean(np.log(b.var(1) / v))), .5, 3))
    out = dict(e=e, tx=tx, ty=ty, n=n, extra=extra, rho=float(np.clip(np.corrcoef(b)[0, 1], -.3, .95)) if pairs else 0.0, cross=cross)
    if sets is not None:
        with np.errstate(invalid="ignore", divide="ignore"):
            d = np.subtract(*[((boot * a) @ sets) / (boot @ a)[:, None] for a in w])
        out["structure"] = float(max(np.mean(np.subtract(*(w @ sets / s[:, None])) ** 2) - np.nanmean(np.nanvar(d, 0)), 0) / scale**2)
    return out


def spread_out(l, tau):
    """Likelihood of the disease's value from that of a cohort: the cohort may lie tau away."""
    if tau == 0:
        return l
    m = l.max()
    return m + np.log(_K[tau] @ np.exp(l - m) + 1e-300)


def disease(L, tau_weights):
    """Likelihood of one disease's value from its own cohorts L, the spread between cohorts averaged over `tau_weights` (from `fit`)."""
    T = np.array([sum(spread_out(l, t) for l in L) for t in TAU])
    p = tau_weights @ np.exp(T - T.max(1, keepdims=True))
    return p / p.max()


def fit(L, group):
    """L: cohorts x TH; group: disease of each. -> diseases, own (diseases x TH, likelihood from the disease's own cohorts, top = 1), drawn (posterior
    with the other diseases), hyper: means and one-sided limits of mean, omega, tau; tau_weights for `disease`."""
    group = np.asarray(group)
    names = list(dict.fromkeys(group))
    T = np.array([[sum(spread_out(L[i], t) for i in np.flatnonzero(group == d)) for d in names] for t in TAU])            # tau x diseases x TH
    prior = np.array([[stats.t.logpdf((TH - m) / o, 4) - np.log(o) for m in MEAN] for o in OMEGA])
    v = T[:, :, None, None] + prior[None, None]
    e = _logsum(v, -1)
    lp = e.sum(1) + stats.norm.logpdf(TAU, 0, .2)[:, None, None] + stats.norm.logpdf(OMEGA, 0, .3)[None, :, None] + stats.norm.logpdf(MEAN, 0, .3)[None, None]
    h = np.exp(lp - lp.max())
    h /= h.sum()
    own = np.einsum("t,tdx->dx", h.sum((1, 2)), np.exp(T - T.max(2, keepdims=True)))
    post = np.exp(v - v.max(-1, keepdims=True))
    drawn = np.einsum("tom,tdomx->dx", h, post / post.sum(-1, keepdims=True))
    m = h.sum((0, 1))
    c = np.cumsum(m)
    hyper = dict(mean=float(m @ MEAN), mean_sd=float(np.sqrt(m @ (MEAN - m @ MEAN) ** 2)), mean_lower=float(np.interp(.05, c, MEAN + .02)), mean_upper=float(np.interp(.95, c, MEAN + .02)),
                 omega=float(h.sum((0, 2)) @ OMEGA), tau=float(h.sum((1, 2)) @ TAU), tau_weights=h.sum((1, 2)))
    return names, own / own.max(1, keepdims=True), drawn, hyper


def own_limits(p, widen=1.0):
    """(estimate, lower, upper): one-sided 95 % limits from the likelihood of the disease's own cohorts."""
    ok = TH[p >= np.exp(-(Z95 * widen) ** 2 / 2)]
    return float(TH[p.argmax()]), float(ok.min()), float(ok.max())


def drawn_limits(p):
    c = np.cumsum(p) / p.sum()
    return tuple(float(np.interp(a, c, TH)) for a in (.5, .05, .95))
