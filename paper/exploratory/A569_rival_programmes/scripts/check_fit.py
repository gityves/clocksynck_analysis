"""A569 code check: EM of rival.py against a direct optimiser, and its monotone rise, on GTEx tissues and simulated tables. No call is read."""
import numpy as np
import rival as R
from scipy.optimize import minimize


def direct(C, name, f, starts=4):
    L, best = R.CLOCK if name == "clock" else R.RIVAL, -np.inf
    v = np.diag(C)

    def sigma(t):
        if name == "clock":
            K = np.array([[t[0], 0, 0], [t[1], t[2], 0], [0, 0, t[3]]])
            d = t[4:]
        else:
            K, d = np.diag(t[:3]), t[3:]
        return L @ K @ K.T @ L.T + np.diag(np.maximum(v * np.exp(d), 1e-3 * v))

    def loss(t):
        s = sigma(t)
        return 0.5 * (np.linalg.slogdet(s)[1] + np.trace(np.linalg.solve(s, C)))
    k = 4 if name == "clock" else 3
    for i in range(starts):
        r = minimize(loss, np.r_[np.random.default_rng(i).normal(0, 0.7, k), np.full(14, -0.7)], method="L-BFGS-B", options=dict(maxiter=3000, maxfun=200000))
        best = max(best, -f * r.fun)
    return best


def report(label, y, f):
    C = y.T @ y / f
    for name, L in (("clock", R.CLOCK), ("rival", R.RIVAL)):
        path = [float(R.fit(C, L, R.MASK[name], f, k)[0][0]) for k in (1, 5, 25, 100, 400, 1600)]
        print(f"{label:24s} {name:6s} EM 400: {path[4]:.3f}  1600: {path[5]:.3f}  direct {direct(C, name, f):.3f}  monotone {all(np.diff(path) > -1e-6)}", flush=True)


if __name__ == "__main__":
    A = R.A
    from common import gtex
    for tissue in ("Heart - Left Ventricle", "Esophagus - Mucosa", "Lung"):
        pb, _ = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
        ref = [c for c in pb.columns if c not in A.META and c not in A.GENES]
        from time_of_day import adjusted
        q = adjusted(pb[A.GENES], pb[ref], pb.depth, np.zeros(len(pb)))[0]
        q = q - q.mean(0)
        report(tissue, q, len(q) - 1)
    rng = np.random.default_rng(3)
    for s in (0.3, 1.5):
        y = s * np.cos(rng.uniform(0, 6.28, (65, 1)) - R.PSI) * R.AMP + rng.normal(0, 0.25, (65, 14))
        report(f"simulated x{s}", y - y.mean(0), 64)
