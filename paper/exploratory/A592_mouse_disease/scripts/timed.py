"""Clock and outputs at known hours, two arms: how much of its daily swing does each keep, and do the outputs stay at their place
against the clock?

For a complex state z (clock plane: 14 clock genes; output plane: a programme learned in other healthy animals), the daily
amplitude of an arm is the coefficient a of e^{iwt} in z = m + a e^{iwt} + b e^{-iwt}. With x the clock and y the outputs:

    clock kept      a_x(case) / a_x(control)                       modulus: amplitude kept; angle: hours the clock is ahead (+)
    outputs kept    a_y(case) / a_y(control)
    kappa           outputs kept / clock kept                      1 = the outputs do what the clock does; modulus < 1: they lose
                                                                   more than the clock; angle: hours they leave their place

Intervals: residuals of an arm resampled jointly over clock and outputs (animals), or persons resampled (repeated sampling).
p: arm labels exchanged within the hour (animals) or between persons. Companions: the programme's waveform on expression-matched
genes; compared on D = a_y(case) - clock kept * a_y(control), the part of the outputs' change the clock does not explain, each set's
D over its own size when arm labels are exchanged.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from clocksync.waveform import HOURS  # noqa: E402
from common import clock_outputs as C  # noqa: E402


def _row(hours):
    t = np.asarray(hours, float) * C.W24
    D = np.c_[np.ones(len(t)), np.exp(1j * t), np.exp(-1j * t)]
    P = np.linalg.pinv(D)
    return P[1], D @ P


class Animals:
    """One sample per animal: arms of a design with replicates per hour."""

    def __init__(self, hours, case):
        self.t, self.case = np.asarray(hours, float), np.asarray(case, bool)
        self.arms = [np.flatnonzero(self.case), np.flatnonzero(~self.case)]
        self.fit = [_row(self.t[k]) for k in self.arms]

    def amplitudes(self, Z, case=None):
        """Z: samples x states -> (case, control) x states."""
        if case is None:
            return np.array([h @ Z[k] for k, (h, _) in zip(self.arms, self.fit)])
        return np.array([_row(self.t[k])[0] @ Z[k] for k in (np.flatnonzero(case), np.flatnonzero(~case))])

    def boot(self, Z, n, rng):
        out = []
        for k, (h, F) in zip(self.arms, self.fit):
            r = Z[k] - F @ Z[k]
            i = rng.integers(0, len(k), size=(n, len(k)))
            out.append(h @ Z[k] + np.einsum("j,ijs->is", h, r[i]) * np.sqrt(len(k) / max(len(k) - 3, 1)))
        return np.stack(out, 1)                                                       # draws x (case, control) x states

    def permuted(self, rng):
        c = self.case.copy()
        for v in np.unique(self.t):
            k = np.flatnonzero(self.t == v)
            c[k] = c[rng.permutation(k)]
        return c


class Persons:
    """Repeated sampling: every person (in every arm) has at least three hours; a person's own mean is removed. When the same persons
    are in both arms, persons are resampled as pairs and labels are exchanged within the person."""

    def __init__(self, hours, case, person):
        t, case, person = np.asarray(hours, float), np.asarray(case, bool), np.asarray(person).astype(str)
        ids = np.unique(person)
        self.paired = all(len(set(case[person == p])) == 2 for p in ids)
        units = [(p, c) for p in ids for c in (True, False) if np.sum((person == p) & (case == c)) >= 3]
        if self.paired:
            keep = [p for p in ids if (p, True) in units and (p, False) in units]
            units = [(p, c) for p in keep for c in (True, False)]
        self.who = [np.flatnonzero((person == p) & (case == c)) for p, c in units]
        self.pcase = np.array([c for _, c in units])
        self.h = [_row(t[k])[0] for k in self.who]

    def _each(self, Z):
        return np.array([h @ Z[k] for h, k in zip(self.h, self.who)])

    def amplitudes(self, Z, case=None):
        c, A = self.pcase if case is None else case, self._each(Z)
        return np.array([A[c].mean(0), A[~c].mean(0)])

    def boot(self, Z, n, rng):
        A = self._each(Z)
        k1, k0 = np.flatnonzero(self.pcase), np.flatnonzero(~self.pcase)
        i1 = rng.integers(0, len(k1), size=(n, len(k1)))
        i0 = i1 if self.paired else rng.integers(0, len(k0), size=(n, len(k0)))
        return np.stack([A[k1][i1].mean(1), A[k0][i0].mean(1)], 1)

    def permuted(self, rng):
        if not self.paired:
            return rng.permutation(self.pcase)
        flip = np.repeat(rng.random(len(self.pcase) // 2) < .5, 2)
        return np.where(flip, ~self.pcase, self.pcase)


hours_of = lambda z: np.angle(z) * HOURS                                              # noqa: E731


def compare(X, clock, programme, design, labels, n_sets=200, n_boot=2000, n_perm=2000, seed=(592,)):
    """One contrast. X: Expression of all samples; labels: arm (genes are centred within it)."""
    clock, w = C.restrict(clock, X.level.index), C.restrict(programme, X.level.index)
    sets = [w, *C.matched_programmes(X, w, n_sets, [*seed, 1])]
    Z = np.array([C._set_terms(X, v, labels)[0] for v in (clock, *sets)]).T            # samples x (clock, outputs, companions)
    a = design.amplitudes(Z)
    rng = np.random.default_rng([*seed, 2])
    b = design.boot(Z[:, :2], n_boot, rng)
    stat = lambda v: (v[..., 0, 0] / v[..., 1, 0], v[..., 0, 1] / v[..., 1, 1])       # noqa: E731
    ck, ok = stat(a)
    kap = ok / ck
    bc, bo = stat(b)
    bk = bo / bc
    null = np.array([design.amplitudes(Z, design.permuted(rng)) for _ in range(n_perm)])
    nc, no = stat(null)
    nk = no / nc
    left = lambda v: v[..., 0, 1:] - (v[..., 0, 0] / v[..., 1, 0])[..., None] * v[..., 1, 1:]      # noqa: E731
    D = np.abs(left(a)) / np.sqrt(np.mean(np.abs(left(null)) ** 2, 0))
    se = lambda i, j: float(np.sqrt(np.mean(np.abs(b[:, i, j] - a[i, j]) ** 2) / 2))  # noqa: E731
    size = lambda k: np.hypot(np.log(np.abs(k)), np.angle(k))                         # noqa: E731
    pv = lambda o, n: float((1 + np.sum(n >= o)) / (1 + len(n)))                      # noqa: E731

    def ci(v, o):                                                                     # angle interval around the estimate
        d = np.angle(v / o)
        return tuple((np.angle(o) + np.quantile(d, [.025, .975])) * HOURS)

    q = lambda v: tuple(np.quantile(np.abs(v), [.025, .975]))                         # noqa: E731
    return dict(genes=len(w.genes), clock_genes=len(clock.genes), samples=len(Z),
                clock_snr_control=abs(a[1, 0]) / se(1, 0), clock_snr_case=abs(a[0, 0]) / se(0, 0), outputs_snr_control=abs(a[1, 1]) / se(1, 1), outputs_snr_case=abs(a[0, 1]) / se(0, 1),
                outputs_companion_p=pv(abs(a[1, 1]), np.abs(a[1, 2:])),
                clock_kept=abs(ck), clock_lo=q(bc)[0], clock_hi=q(bc)[1], clock_shift_h=hours_of(ck), clock_shift_lo=ci(bc, ck)[0], clock_shift_hi=ci(bc, ck)[1],
                outputs_kept=abs(ok), outputs_lo=q(bo)[0], outputs_hi=q(bo)[1], outputs_shift_h=hours_of(ok),
                kappa=abs(kap), kappa_lo=q(bk)[0], kappa_hi=q(bk)[1], se_log=float(np.std(np.log(np.abs(bk)))), leave_h=hours_of(kap), leave_lo=ci(bk, kap)[0], leave_hi=ci(bk, kap)[1],
                p_change=pv(size(kap), size(nk)), p_loss=pv(-np.log(abs(kap)), -np.log(np.abs(nk))), p_leave=pv(abs(np.angle(kap)), np.abs(np.angle(nk))),
                p_clock=pv(size(ck), size(nc)), p_companion=pv(D[0], D[1:]))
