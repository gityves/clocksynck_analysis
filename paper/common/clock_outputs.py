"""Outputs against their tissue's clock (A580): one tissue per person is enough, no sampling time is used.

Two gene sets are read in the same samples: the 14 clock genes, and a programme of other rhythmic genes with known peak times
and amplitudes. Each gives a complex state per sample (clock plane projector: arg = phase, modulus = strength): x (clock) and
y (outputs). With E over the persons of one group, centred within strata:

    slope      b = E[y x*] / E|x|^2                outputs per unit of measured clock state. arg b: hours the outputs run ahead (+)
                                                   or late (-) of their usual place against the clock
    alignment  r = E[y x*] / sqrt(E|x|^2 E|y|^2)   share of the outputs' variation along their daily axes that goes with the clock
    clock      S_x, rel = S_x / E|x|^2             variance the 14 genes share, and its share of the measured variance
    gain       b / rel                             slope without the noise of the clock reading (1 = as in the reference)

The two sets share no gene, so counting noise cancels in E[y x*]. S_x removes the noise of single genes by the method of moments
(one factor plane + independent gene noise). A slope does not depend on how variable the outputs are for other reasons, an
alignment does. A clock that is read less well, or that moves less, lowers slope and alignment alike: read `rel` with them.
What none of them removes is variation that every gene of a library shares (cell composition, tissue quality). It is judged
against companions: the programme's waveform on expression-matched genes (`matched_programmes`).

    X = Expression.from_counts(counts, depth) | .from_log2(x) | .from_tpm(x)
    S = scores(X, clock, [programme, *companions], labels)   # per-sample terms: everything below is a ratio of their means
    reading(S, rows), baseline(S, rows)                      # one group
    contrast(S, case, strata)                                # case against control, labels permuted within strata
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES, pseudo_clock_genes
from clocksync._core.plane import gene_weights
from clocksync._core.plane import projector as plane_projector
from clocksync._core.responsive_broad import RESPONSIVE_BROAD
from clocksync.genes import CLOCK_GENES
from clocksync.waveform import HOURS, Waveform, gtex

EXCLUDED = set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(RESPONSIVE_BROAD) | set(CLOCK_GENES)
W24 = 2 * np.pi / 24


@dataclass
class Expression:
    """Natural-log expression (samples x genes). `level`: mean level per gene (companions are matched on it); `counts`: median
    counts per gene, for the projector's weights (None: unweighted, arrays and TPM)."""
    y: pd.DataFrame
    level: pd.Series
    counts: pd.Series | None = None

    @classmethod
    def from_counts(cls, counts: pd.DataFrame, depth=None, min_cpm: float = 1.0) -> "Expression":
        counts = counts.loc[:, ~counts.columns.duplicated()]
        depth = counts.sum(1).to_numpy(float) if depth is None else np.asarray(depth, float)
        c = counts.to_numpy(np.float32)
        cpm = np.median(c / depth[:, None], 0) * 1e6
        keep = (cpm >= min_cpm) | np.isin(counts.columns, CLOCK_GENES)
        y = np.log(np.maximum(c[:, keep], 0.5) / depth[:, None]).astype(np.float32)
        g = counts.columns[keep]
        return cls(pd.DataFrame(y, index=counts.index, columns=g), pd.Series(y.mean(0), index=g),
                   pd.Series(np.median(c[:, keep], 0), index=g))

    @classmethod
    def from_log2(cls, x: pd.DataFrame, quantile: float = 0.25) -> "Expression":
        """Arrays: log2 intensities; genes below the `quantile` of the mean level are dropped (not measured), clock genes kept."""
        x = x.loc[:, ~x.columns.duplicated()]
        m = x.mean(0)
        keep = (m >= m.quantile(quantile)) | x.columns.isin(CLOCK_GENES)
        y = (x.loc[:, keep] * np.log(2.0)).astype(np.float32)
        return cls(y, y.mean(0))

    @classmethod
    def from_tpm(cls, x: pd.DataFrame, min_tpm: float = 1.0) -> "Expression":
        x = x.loc[:, ~x.columns.duplicated()]
        keep = (x.median(0) >= min_tpm) | x.columns.isin(CLOCK_GENES)
        y = np.log(x.loc[:, keep].clip(lower=0) + 0.1).astype(np.float32)
        return cls(y, y.mean(0))

    def rows(self, keep) -> "Expression":
        return Expression(self.y.loc[keep], self.level, self.counts)

    def adjusted(self, design: pd.DataFrame | np.ndarray) -> "Expression":
        """Linear effect of the columns of `design` (centred; missing = mean) removed from every gene."""
        D = pd.DataFrame(design).astype(float)
        D = D.fillna(D.mean()).to_numpy()
        D = D[:, D.std(0) > 0]
        if not D.shape[1]:
            return self
        Q = np.c_[np.ones(len(D)), (D - D.mean(0)) / D.std(0)]
        B = np.linalg.lstsq(Q, self.y.to_numpy(float), rcond=None)[0]
        return Expression((self.y - Q[:, 1:] @ B[1:]).astype(np.float32), self.level, self.counts)


    def without_axes(self, k: int, exclude=(), labels=None) -> "Expression":
        """The `k` main axes of the samples' expression (cell mix, tissue quality) removed from every gene. The axes come from genes
        outside `exclude` and the listed clock-like and responsive genes, centred within `labels` (arm x stratum), so that they are
        learned neither from the genes under study nor from the difference between the arms."""
        if k == 0:
            return self
        lab = np.zeros(len(self.y), int) if labels is None else pd.factorize(np.asarray(labels))[0]
        y = self.y.to_numpy(float).copy()
        for v in np.unique(lab):
            y[lab == v] -= y[lab == v].mean(0)
        use = ~np.isin(self.y.columns, list(EXCLUDED | set(exclude)))
        U = np.linalg.svd(y[:, use], full_matrices=False)[0][:, :k]
        return Expression((self.y - U @ (U.T @ y)).astype(np.float32), self.level, self.counts)


# ---- programmes -------------------------------------------------------------------------------------------------------------------


def cosinor(y: np.ndarray, hours) -> pd.DataFrame:
    """Per column of y (samples x genes): complex amplitude c = amp e^{i phase}, p of the F test, residual SD, SE of c (per axis)."""
    from scipy import stats
    t = np.asarray(hours, float) * W24
    X = np.c_[np.ones(len(t)), np.cos(t), np.sin(t)]
    B = np.linalg.lstsq(X, y, rcond=None)[0]
    rss, tss, n = ((y - X @ B) ** 2).sum(0), ((y - y.mean(0)) ** 2).sum(0), len(t)
    F = (tss - rss) / 2 / (rss / (n - 3))
    s2 = rss / (n - 3)
    inv = np.linalg.inv(X.T @ X)
    return pd.DataFrame(dict(re=B[1], im=B[2], amp=np.hypot(B[1], B[2]), hour=np.arctan2(B[2], B[1]) / W24 % 24, F=F,
                             p=stats.f.sf(F, 2, n - 3), sd=np.sqrt(s2), se=np.sqrt(s2 * (inv[1, 1] + inv[2, 2]) / 2)))


def rhythmic_programme(X: Expression, hours, n_genes: int = 100, q: float = 0.05, min_genes: int = 20, name="outputs",
                       exclude=EXCLUDED) -> Waveform | None:
    """The `n_genes` most clearly rhythmic genes outside `exclude`, with their peak times and amplitudes (known hours)."""
    from scipy import stats
    use = [g for g in X.y.columns if g not in exclude]
    c = cosinor(X.y[use].to_numpy(float), hours)
    ok = np.flatnonzero(stats.false_discovery_control(c.p.to_numpy(), method="bh") <= q)
    if len(ok) < min_genes:
        return None
    top = ok[np.argsort(-c.F.to_numpy()[ok])[:n_genes]]
    return Waveform(tuple(np.array(use)[top]), c.amp.to_numpy()[top], c.hour.to_numpy()[top] * W24, name=name)


def shared_programme(min_tissues: int = 3, min_r: float = 0.8) -> Waveform:
    """The pan-tissue programme of A488: genes rhythmic in >= 3 of 12 GTEx tissues (A100, sudden deaths) that peak at the same time
    in them, outside the clock-like and responsive genes; median amplitude, circular mean peak time."""
    from common.paths import PAPER
    t = pd.read_csv(PAPER / "results/figure_3/output/gtex_cues/a100_rhythmic_pairs.csv.gz")
    t = t[~t.gene.isin(set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES))]
    t = t.assign(e=np.exp(1j * t.acro_h.to_numpy() * W24))
    g = t.groupby("gene").agg(tissues=("tissue", "nunique"), amp=("amp_fast", "median"), z=("e", lambda x: np.mean(x)))
    g = g[(g.tissues >= min_tissues) & (np.abs(g.z) >= min_r)]
    return Waveform(tuple(g.index), g.amp.to_numpy(float), np.angle(g.z.to_numpy()), name="shared")


def restrict(w: Waveform, genes) -> Waveform:
    """The waveform on the genes that are measured."""
    here = [i for i, g in enumerate(w.genes) if g in genes]
    return Waveform(tuple(w.genes[i] for i in here), np.asarray(w.amp)[here], np.asarray(w.psi)[here], name=w.name)


def matched_programmes(X: Expression, w: Waveform, n_sets: int, rng) -> list[Waveform]:
    """The programme's amplitudes and peak times on expression-matched genes that are not clock-like."""
    sets = pseudo_clock_genes(X.level, n_sets, np.random.default_rng(rng), genes=w.genes)
    return [Waveform(tuple(s), w.amp, w.psi, name=w.name) for s in sets]


def shuffled_programmes(w: Waveform, n_sets: int, rng) -> list[Waveform]:
    """The programme's own genes with (amplitude, peak time) pairs exchanged among them."""
    rng = np.random.default_rng(rng)
    out = []
    for _ in range(n_sets):
        k = rng.permutation(len(w.genes))
        out.append(Waveform(w.genes, np.asarray(w.amp)[k], np.asarray(w.psi)[k], name=w.name))
    return out


# ---- states ----------------------------------------------------------------------------------------------------------------------


def _set_terms(X: Expression, w: Waveform, labels) -> tuple[np.ndarray, np.ndarray]:
    """(state, shared variance term) per sample of one gene set, centred within `labels`. E[term] = variance of the state without
    gene-own noise, for a state equal in all directions."""
    genes = list(w.genes)
    y = X.y[genes].to_numpy(float)
    y = y - y.mean(1, keepdims=True)
    y = _centre(y, labels)
    L = plane_projector(w, None if X.counts is None else gene_weights(X.counts[genes].to_numpy(float)[None]))
    z = y @ (L[0] + 1j * L[1])
    G, l2 = len(genes), np.sum(L**2, 0)
    c = (l2 - l2.sum() / ((1 - 1 / G) * G**2)) / (1 - 2 / G)   # sum_g c_g y_g^2 estimates sum_g |l_g|^2 sigma_g^2
    W = w.X - w.X.mean(0)
    h = float(np.sum(c * np.sum(W**2, 1)) / 2)
    return z, (np.abs(z) ** 2 - y**2 @ c) / (1 - h)


def state_covariance(X: Expression, w: Waveform, labels) -> tuple[np.ndarray, np.ndarray]:
    """(M, N), real 2 x 2: covariance of one gene set's state without gene-own noise, and that noise. Unlike `_set_terms` neither is taken as
    equal on the two axes: clock genes peak at two opposite times, so the state is read less well on one axis than on the other."""
    genes = list(w.genes)
    y = X.y[genes].to_numpy(float)
    y = _centre(y - y.mean(1, keepdims=True), labels)
    L = plane_projector(w, None if X.counts is None else gene_weights(X.counts[genes].to_numpy(float)[None]))
    G, W, C = len(genes), w.X - w.X.mean(0), np.cov(y @ L.T, rowvar=False, bias=True)
    pairs, v = [(0, 0), (0, 1), (1, 1)], np.mean(y**2, 0)
    A, b = np.eye(3), np.zeros(3)
    for i, (r, s) in enumerate(pairs):
        l2 = L[r] * L[s]
        c = (l2 - l2.sum() / ((1 - 1 / G) * G**2)) / (1 - 2 / G)                      # sum_g c_g y_g^2 estimates sum_g L_rg L_sg sigma_g^2 plus the state's own part
        b[i] = C[r, s] - v @ c
        A[i] -= [c @ W[:, 0] ** 2, 2 * c @ (W[:, 0] * W[:, 1]), c @ W[:, 1] ** 2]
    m = np.linalg.solve(A, b)
    M = np.array([[m[0], m[1]], [m[1], m[2]]])
    return M, C - M


def _centre(y: np.ndarray, labels) -> np.ndarray:
    labels = np.asarray(labels)
    y = np.array(y, copy=True)
    for v in np.unique(labels):
        k = labels == v
        y[k] -= y[k].mean(0)
    return y


@dataclass
class Scores:
    """Per-sample terms of one clock against S programmes: p (n x S) = y x*, q (n) for S_x, r (n x S) for S_y, y2 = |y|^2."""
    p: np.ndarray
    q: np.ndarray
    r: np.ndarray
    y2: np.ndarray
    x: np.ndarray
    y: np.ndarray      # state of programme 0
    names: list


def scores(X: Expression, clock: Waveform, programmes: list[Waveform], labels) -> Scores:
    """`labels`: the groups within which every gene is centred (arm x stratum: a mean difference is never read as alignment)."""
    x, q = _set_terms(X, restrict(clock, X.y.columns), labels)
    p, r, y2, first = [], [], [], None
    for w in programmes:
        y, ry = _set_terms(X, w, labels)
        first = y if first is None else first
        p.append(y * np.conj(x))
        r.append(ry)
        y2.append(np.abs(y) ** 2)
    return Scores(np.array(p).T, q, np.array(r).T, np.array(y2).T, x, first, [w.name for w in programmes])


# ---- readings --------------------------------------------------------------------------------------------------------------------


MIN_REL = 0.1    # floor of the clock's reliability in a gain (relabelled and resampled groups only: read groups are gated higher)


def _moments(S: Scores, W: np.ndarray) -> dict:
    """Weighted means over samples (rows of W sum to 1): slope b, alignment r, gain a (one column per programme) and rel of the clock."""
    P, X2, Y2 = W @ S.p, W @ np.abs(S.x) ** 2, W @ S.y2
    rel = (W @ S.q) / X2
    return dict(b=P / X2[:, None], r=P / np.sqrt(X2[:, None] * Y2), a=P / X2[:, None] / np.maximum(rel, MIN_REL)[:, None], rel=rel, x2=X2, y2=Y2)


def reading(S: Scores, rows=slice(None), j: int = 0) -> dict:
    n = len(S.q[rows])
    w = np.zeros(len(S.q))
    w[rows] = 1 / n
    m = _moments(S, w[None])
    b, r, rel = m["b"][0, j], m["r"][0, j], m["rel"][0]
    return dict(n=n, slope=abs(b), shift_h=float(np.angle(b) * HOURS), align=abs(r), clock_rel=rel, clock_sd=float(np.sqrt(max(rel, 0) * m["x2"][0])),
                gain=abs(b) / rel if rel > 0 else np.nan, output_rel=float(S.r[rows, j].mean() / m["y2"][0, j]), b=b, r=r)


def _p(observed, null) -> float:
    return float((1 + np.sum(null >= observed)) / (1 + len(null)))


def contrast(S: Scores, case, strata=None, n_perm: int = 2000, n_boot: int = 2000, rng=None, pairs=None) -> dict:
    """Case against control for programme 0, the other programmes being its companions.

    Change of the alignment, dr = r_case - r_control (complex, turned so that the pooled alignment is real): its real part is a
    loss (-) or gain of alignment, its imaginary part a shift. Permutation p (labels exchanged within strata): p_any for |dr|,
    p_align and p_shift for its parts; p_slope for the slope ratio; p_clock for a change of the clock's own reliability. p_companion: share of the companions
    whose |dr| is at least as large. The same for the gain a = b / rel, which does not change when the clock is read less well or
    moves less: change = (a_case - a_control) / a_pooled (real part: relative gain, imaginary part: shift in radians), p_change for
    its modulus, p_gain for the log ratio, p_change_companion among the companions on the scale of the programme's pooled gain.
    Effect sizes with 95 % intervals (persons resampled within arm and stratum): shift (h), slope
    ratio, ratio of the clock's reliability and of its spread. `pairs`: the person of each sample when everyone gives one sample to
    each arm: labels are then swapped within persons, and persons resampled."""
    rng, case = np.random.default_rng(rng), np.asarray(case, bool)
    strata = np.zeros(len(case), int) if strata is None else pd.factorize(np.asarray(strata))[0]

    def two(C, w=1.0):
        """Moments of the cases and of the controls for each row of labels C (and sample weights w)."""
        return [_moments(S, W / W.sum(1, keepdims=True)) for W in (w * C, w * ~C)]

    pool = _moments(S, np.ones((1, len(case))) / len(case))
    turn, a0 = np.exp(-1j * np.angle(pool["r"][0])), pool["a"][0, 0]
    a, c = two(case[None])
    m = {k: np.concatenate([a[k], c[k]]) for k in a}
    dr, drel, da = (m["r"][0] - m["r"][1]) * turn, m["rel"][0] - m["rel"][1], (m["a"][0] - m["a"][1]) / a0
    groups = [np.flatnonzero(strata == v) for v in np.unique(strata)]
    if pairs is None:
        P = np.tile(case, (n_perm, 1))
        for k in groups:
            P[:, k] = rng.permuted(np.tile(case[k], (n_perm, 1)), axis=1)
    else:
        unit, persons = pd.factorize(np.asarray(pairs))
        P = case ^ (rng.random((n_perm, len(persons))) < 0.5)[:, unit]
    a, c = two(P)
    null, null_rel = (a["r"] - c["r"]) * turn, a["rel"] - c["rel"]
    null_slope, null_gain = (np.log(np.abs(a[k][:, 0] / c[k][:, 0])) for k in ("b", "a"))
    null_a = (a["a"][:, 0] - c["a"][:, 0]) / a0
    w = np.zeros((n_boot, len(case)))
    if pairs is not None:
        w = rng.multinomial(len(persons), np.ones(len(persons)) / len(persons), size=n_boot)[:, unit].astype(float)
    for v in np.unique(strata) if pairs is None else ():
        for arm in (True, False):
            k = np.flatnonzero((strata == v) & (case == arm))
            if len(k):
                w[:, k] = rng.multinomial(len(k), np.ones(len(k)) / len(k), size=n_boot)
    a, c = two(np.tile(case, (n_boot, 1)), w)
    B = dict(ratio=a["b"][:, 0] / c["b"][:, 0], rel=np.c_[a["rel"], c["rel"]], sd=np.c_[a["rel"] * a["x2"], c["rel"] * c["x2"]],
             dr=(a["r"][:, 0] - c["r"][:, 0]) * turn[0], gain=np.log(np.abs(a["a"][:, 0] / c["a"][:, 0])), da=(a["a"][:, 0] - c["a"][:, 0]) / a0)
    D = m["b"][0, 0] / m["b"][1, 0]
    sh = np.angle(B["ratio"] / D) * HOURS + np.angle(D) * HOURS
    with np.errstate(invalid="ignore", divide="ignore"):
        lrel, lsd = (np.log(B[k][:, 0] / B[k][:, 1]) for k in ("rel", "sd"))
        rel_ratio, sd2 = m["rel"][0] / m["rel"][1], (m["rel"] * m["x2"])
    q = lambda v: (float(np.nanquantile(v, .025)), float(np.nanquantile(v, .975)))   # noqa: E731
    ls = np.log(np.abs(B["ratio"]))
    return dict(
        n_case=int(case.sum()), n_control=int((~case).sum()), align_case=float(abs(m["r"][0, 0])), align_control=float(abs(m["r"][1, 0])),
        d_align=float(dr[0].real), d_align_se=float(np.std(B["dr"].real)), d_quad=float(dr[0].imag), d_quad_se=float(np.std(B["dr"].imag)),
        slope_ratio=float(abs(D)), slope_lo=float(np.exp(q(ls)[0])), slope_hi=float(np.exp(q(ls)[1])), log_slope_se=float(np.std(ls)),
        shift_h=float(np.angle(D) * HOURS), shift_lo=q(sh)[0], shift_hi=q(sh)[1], shift_se=float(np.std(sh)),
        rel_case=float(m["rel"][0]), rel_control=float(m["rel"][1]), rel_ratio=float(rel_ratio), rel_lo=float(np.exp(q(lrel)[0])),
        rel_hi=float(np.exp(q(lrel)[1])), clock_var_ratio=float(sd2[0] / sd2[1]), clock_var_lo=float(np.exp(q(lsd)[0])),
        clock_var_hi=float(np.exp(q(lsd)[1])), output_var_ratio=float(m["y2"][0, 0] / m["y2"][1, 0]),
        p_any=_p(abs(dr[0]), np.abs(null[:, 0])), p_align=_p(abs(dr[0].real), np.abs(null[:, 0].real)),
        p_shift=_p(abs(dr[0].imag), np.abs(null[:, 0].imag)), p_clock=_p(abs(drel), np.abs(null_rel)),
        p_slope=_p(abs(np.log(abs(D))), np.abs(null_slope)),
        gain_ratio=float(abs(m["a"][0, 0] / m["a"][1, 0])), gain_lo=float(np.exp(q(B["gain"])[0])), gain_hi=float(np.exp(q(B["gain"])[1])),
        log_gain_se=float(np.std(B["gain"])), change_re=float(da[0].real), change_re_se=float(np.std(B["da"].real)), change_im=float(da[0].imag),
        change_im_se=float(np.std(B["da"].imag)), p_change=_p(abs(da[0]), np.abs(null_a)),
        p_gain=_p(abs(np.log(abs(m["a"][0, 0] / m["a"][1, 0]))), np.abs(null_gain)),
        p_change_companion=_p(abs(da[0]), np.abs(da[1:])) if len(da) > 1 else np.nan,
        p_companion=_p(abs(dr[0]), np.abs(dr[1:])) if len(dr) > 1 else np.nan,
        companion_align=float(np.median(dr[1:].real)) if len(dr) > 1 else np.nan,
        null_sd=float(np.sqrt(np.mean(np.abs(null[:, 0]) ** 2) / 2)), dr=dr, da=da, null=null, null_a=null_a)


def baseline(S: Scores, rows=slice(None), n_boot: int = 1000, rng=None) -> dict:
    """Do the outputs follow the clock in this group at all? `reading` of programme 0 with bootstrap SEs, and the share of the
    companions with at least its alignment."""
    rng, n = np.random.default_rng(rng), len(S.q[rows])
    idx = np.arange(len(S.q))[rows]
    out = reading(S, rows)
    W = np.zeros((n_boot, len(S.q)))
    for i in range(n_boot):
        W[i] = np.bincount(rng.choice(idx, n), minlength=len(S.q)) / n
    m = _moments(S, W)
    w = np.zeros((1, len(S.q)))
    w[0, idx] = 1 / n
    comp = np.abs(_moments(S, w)["r"][0, 1:])
    out.update(align_se=float(np.std(np.abs(m["r"][:, 0]))), shift_se=float(np.std(np.angle(m["b"][:, 0] / out["b"]) * HOURS)),
               p_companion=_p(out["align"], comp) if len(comp) else np.nan,
               companion_median=float(np.median(comp)) if len(comp) else np.nan,
               companion_q95=float(np.quantile(comp, .95)) if len(comp) else np.nan)
    return out


# ---- two clocks (A605) ---------------------------------------------------------------------------------------------------------------


def two_clocks(S1, S2, D, u1, u2) -> dict:
    """Outputs y = a x1 + b x2 + rest, read against two clocks that agree in part. S1, S2: shared variances of the clocks (without
    the noise of their genes, `_set_terms`), D = Re E[x1 x2*], u1, u2 = Re E[y x1*], Re E[y x2*]. `sign` has the sign of a - b and
    is a polynomial in the moments: no division by S1 S2 - D^2, which is near 0 when the clocks agree."""
    det = S1 * S2 - D**2
    with np.errstate(divide="ignore", invalid="ignore"):
        a, b = (S2 * u1 - D * u2) / det, (S1 * u2 - D * u1) / det
    return dict(a=a, b=b, det=det, sign=(S2 + D) * u1 - (S1 + D) * u2)


CLOCK = gtex()
