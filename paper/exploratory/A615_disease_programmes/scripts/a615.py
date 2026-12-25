"""A615 (registered in paper/docs/registered_experiments.md): what disease takes from the common and from the own part of an organ's daily programme,
and what it adds. Cohorts of A582, A589, A591, A596, A597 (tumours: A586), read on the yardstick of A612 (other people, other libraries).

    python power615.py                      # first: exchanged states, planted losses
    python a615.py companions [--jobs 6]    # other programmes read like the clock, before the clock itself is read: ../output/companions.csv
    python a615.py companions --outside      # the same with the yardstick of the donors' other organs: ../output/companions_outside.csv
    python a615.py score                    # ../output/{tests,cohorts,classes,health,timed,new_table,new_classes}.csv
    python a615.py as_measured              # ../output/as_measured.csv: main axes of expression left in, everywhere
    python a615.py post_hoc                 # ../output/posthoc_sets.csv: without psoriasis, other inflamed skin, the heart (sets chosen after scoring)
Aggregates only."""
import copy
import re
import sys
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlas as T  # noqa: E402
import contexts as X  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

import a582 as A  # noqa: E402  (on the path through contexts)
import contrasts as K  # noqa: E402
from bundle import ROOT  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, MIN_REL, MIN_CLOCK, N_BOOT = 615, .3, 10, 2000
CLOCK_FACTORS = ("ARNTL", "CLOCK", "NR1D1", "NR1D2", "NFIL3", "DBP", "PER1", "PER2", "PER3", "CRY1", "CRY2", "RORA", "RORB", "RORC", "BHLHE40", "BHLHE41", "TEF", "HLF", "NPAS2")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


DISEASE = [("psoriasis", "^psoriasis"), ("atopic dermatitis", "^atopic dermatitis"), ("scleroderma", "^scleroderma"), ("hidradenitis", "^hidradenitis"), ("inflammatory bowel disease", "^ulcerative colitis|^inflammatory bowel"),
           ("hypertrophic cardiomyopathy", "HCM|^hypertrophic"), ("fibrosis in fatty liver", "fibrosis [23]-4|NAFLD"), ("fatty liver", "^fatty liver"), ("hepatitis B", "^hepatitis B"), ("myositis", "myositis"),
           ("myotonic dystrophy", "^myotonic"), ("sarcopenia", "^sarcopenia"), ("reflux disease", "^reflux"), ("atherosclerosis", "^atherosclerosis|plaque")]


def disease(name, cls):
    """One label per disease, from the cohort's name (the classes of the earlier entries hold catch-alls such as "skin"); fixed before scoring."""
    return next((d for d, pattern in DISEASE if re.search(pattern, name)), cls)


def contrasts(organs, cancer=False):
    """Contrasts of the earlier entries whose tissue has a yardstick, one per series (pool as registered there)."""
    new = K.new_cohorts(ROOT, shared=EXP / "A597_own_outputs/output/shared_samples.csv")
    c = K.CANCER + K.CANCER2 if cancer else K.CONTRASTS + K.SECOND + K.THIRD + K.ALZHEIMER + K.FIBROSIS + new
    return [dict(k, organ=X.organ(k["gtex"])) for k in c if k["gtex"] is not None and k["pool"] and X.organ(k["gtex"]) in organs]


@dataclass
class Cohort:
    name: str
    cls: str
    organ: str
    tissue: L.Tissue
    counts: object
    case: np.ndarray
    stratum: np.ndarray
    unit: np.ndarray
    pairs: bool
    source: str
    context: L.Context = None

    def clean(self, genes, Y=None):
        """Context with the design and the main axes taken out; every gene kept (the clock's own are needed for the state)."""
        t = self.tissue if Y is None else T.with_(self.tissue, Y)
        self.context = L.Context(t, None, C.EXCLUDED, axes_from=genes)
        return self

    def arms(self, n, rng, exchange=False):
        """(case, control): 1 + n draws x samples; persons resampled within arm and stratum, or labels exchanged within stratum (pairs: within person)."""
        rng = np.random.default_rng(rng)
        first = np.stack([self.case, ~self.case]).astype(float)
        m = len(self.case)
        if self.pairs:
            k = self.unit.max() + 1
            if exchange:
                P = self.case ^ (rng.random((n, k)) < .5)[:, self.unit]
                draws = np.stack([P, ~P]).astype(float)
            else:
                draws = first[:, None] * rng.multinomial(k, np.ones(k) / k, size=n)[:, self.unit]
        elif exchange:
            P = np.tile(self.case, (n, 1))
            for v in np.unique(self.stratum):
                k = np.flatnonzero(self.stratum == v)
                P[:, k] = rng.permuted(P[:, k], axis=1)
            draws = np.stack([P, ~P]).astype(float)
        else:
            W = np.zeros((n, m))
            for v in np.unique(self.stratum):
                for a in (True, False):
                    k = np.flatnonzero((self.stratum == v) & (self.case == a))
                    W[:, k] = rng.multinomial(len(k), np.ones(len(k)) / len(k), size=n)
            draws = first[:, None] * W
        return np.concatenate([first[:, None], draws], 1)


def cohort(c):
    """Samples, expression, design (arm x stratum, age, sex) of one contrast; no state yet."""
    meta = pd.read_csv(ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str})
    m, case, strata = K.select(meta, c)
    if case.sum() < 5 or (~case).sum() < 5:
        return None
    E = A.expression(c["bundle"], m["sample"])
    st = np.zeros(len(case), int) if strata is None else pd.factorize(strata)[0]
    lab = pd.factorize(np.array([f"{a}|{b}" for a, b in zip(case, st)]))[0]
    cov = A.covariates(m).reset_index(drop=True)
    cov = cov.fillna(cov.mean())
    cov = cov.loc[:, cov.std() > 0]
    D = np.c_[np.eye(lab.max() + 1)[lab][:, 1:], ((cov - cov.mean()) / cov.std()).to_numpy()]
    if len(C.restrict(C.CLOCK, E.y.columns).genes) < MIN_CLOCK:
        return None
    t = L.Tissue(c["name"], c["organ"], m.person.astype(str).to_numpy(), E.y.reset_index(drop=True).astype(np.float32), [(np.zeros(len(case), complex), None)], D, X.AXES, dict(set="disease"))
    return Cohort(c["name"], disease(c["name"], c["cls"]), c["organ"], t, E.counts, np.asarray(case, bool), st, pd.factorize(m.person)[0], c["design"] == "pairs", c["source"])


def read_clock(h: Cohort, waveform, offset):
    """The cohort's own clock as its state, in the time of the body."""
    c = copy.copy(h.context)
    L.own_clock(c, waveform, h.counts)
    R = L.turn(np.exp(-1j * offset))
    c.h, c.noise = [c.h[0] @ R.T], [R @ c.noise[0] @ R.T]
    return c


def draws(h: Cohort, n, seed):
    """Weights and membership of the arms, 2 x draws x samples each: as observed, n times persons resampled, n times labels exchanged."""
    U = h.arms(n, [SEED, *seed, 1])
    if not n:
        return U, U
    X_ = h.arms(n, [SEED, *seed, 2], exchange=True)[:, 1:]
    return np.concatenate([U, X_], 1), np.concatenate([np.broadcast_to(U[:, :1], U.shape), X_], 1)


def arm_equations(c, U, D, M, regressors, scale):
    """Normal matrix and right side of both arms together (k of cases first). Design and axes are taken out of both arms at once, which carries a part of
    each arm's state into the other (squared entries of the projection between the arms); left alone it would shrink every difference between them. Both
    arms count the same (half the harmonic mean of what they tell), so that a cohort whose clock hardly varies in one arm weighs little in both.
    M: per arm (products of state and scores, draws x scores x 2 x 2; S; size); regressors(S): draws x k x scores x 4; scale: 1 / noise of the scores."""
    H2, mean = (c.basis @ c.basis.T) ** 2, [S / (u @ c.q)[:, None, None] for (_, S, _), u in zip(M, U)]      # mean: covariance of the true state per sample
    N, b, info = [], [], []
    for a, (C_, S, size) in enumerate(M):
        leak = np.sum(U[a] * (D[1 - a] @ H2), 1)[:, None, None] * mean[1 - a]
        mine, other = regressors(S - leak), regressors(leak)
        A_ = np.concatenate([other, mine] if a else [mine, other], 1)
        N.append(np.einsum("diqx,djqx,q->dij", A_, A_, scale) / size[:, None, None])
        b.append(np.einsum("diqx,dqx,q->di", A_, C_.reshape(*C_.shape[:2], 4), scale) / size[:, None])
        info.append(np.einsum("diqx,diqx,q->d", mine, mine, scale) / size)
    f = [info[1 - a] / (info[0] + info[1]) for a in (0, 1)]
    return sum(v[:, None, None] * x for v, x in zip(f, N)), sum(v[:, None] * x for v, x in zip(f, b))


def terms(h: Cohort, c, Y, U, D):
    """Equations for (k_common, k_own) of cases and controls: draws x 8 x 8, draws x 8 (cases first; common re, im, own re, im)."""
    R = L.Reading(c, Y, h.organ)
    ref = R.reference()[0]
    M = [(m[:, :2], S, size) for m, S, size in (R.moments(u) for u in U)]
    return arm_equations(c, U, D, M, lambda S: R.regressors(S, ref), R.scale[:2])


def solved(E):
    """Cases, controls: draws x (common, own), complex, over the cohorts of the list E."""
    x = np.linalg.solve(sum(e[0] for e in E), sum(e[1] for e in E)[..., None])[..., 0]
    return [x[:, [k, k + 2]] + 1j * x[:, [k + 1, k + 3]] for k in (0, 4)]


def pooled(E):
    return [k.real for k in solved(E)]


def log_ratios(k):
    """draws x (common, own, own minus common): log case / control, floor at a twentieth."""
    r = np.log(np.maximum(k[0], .05) / np.maximum(k[1], .05))
    return np.c_[r, r[:, 1] - r[:, 0]]


def readable(c, h):
    """The clock is read in both arms: variance without error over all variance >= 0.3."""
    a = np.stack([h.case, ~h.case]).astype(float)
    S = np.trace(c.S(a), axis1=1, axis2=2)
    d = np.stack([np.sum(w[:, None] * (c.h[0] - w @ c.h[0] / w.sum()) ** 2) for w in a])
    return bool(np.min(S / d) >= MIN_REL)


# ---- H615.3: rhythms a disease adds ------------------------------------------------------------------------------------------------------


def change(h: Cohort, c, genes, cut=.003, drop=()):
    """Per gene, slope on the clock in cases minus controls, weighted as a programme (2 x genes on the list `genes`; 0 where p >= cut)."""
    col = c.genes.get_indexer(genes)
    y = np.where(col >= 0, c.y[:, np.maximum(col, 0)], 0).astype(float)
    B, V = [], []
    for a in (h.case, ~h.case):
        d = c.h[0][a] - c.h[0][a].mean(0)
        S, raw = c.S(a[None].astype(float))[0], np.linalg.inv(d.T @ d)
        if np.linalg.eigvalsh(S)[0] < .1 * np.linalg.eigvalsh(d.T @ d)[0]:             # an arm whose clock hardly varies along one axis says nothing about slopes
            return None
        inv, m = np.linalg.inv(S), d.T @ y[a]
        v = np.maximum((y[a] ** 2).sum(0) - np.einsum("ag,ab,bg->g", m, raw, m), 0) / max(a.sum() * c.q.mean() - 3, 3)
        B.append(inv @ m)
        V.append(np.einsum("ab,g->abg", inv @ (d.T @ d) @ inv, v))
    D, V = B[0] - B[1], V[0] + V[1]
    det = V[0, 0] * V[1, 1] - V[0, 1] ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.nan_to_num((V[1, 1] * D[0] ** 2 + V[0, 0] * D[1] ** 2 - 2 * V[0, 1] * D[0] * D[1]) / det)
        w = np.nan_to_num(1 / (V[0, 0] + V[1, 1]), posinf=0)
    keep = (col >= 0) & (z > -2 * np.log(cut)) & ~np.isin(genes, list(drop))
    return D * w * keep


def new_table(cohorts, contexts, Y, k, rng, n_null=200, drop=()):
    """(i, j): the change learned in cohort i, read in cohort j of the same organ, off the yardstick, over its SD with labels exchanged. k: per cohort
    (case, control) k_common, k_own complex. nan: other organ or the same cohort."""
    genes, n = Y.genes, len(cohorts)
    P = [change(h, c, genes, drop=drop) for h, c in zip(cohorts, contexts)]
    M = np.full((n, n), np.nan)
    for j, (h, c) in enumerate(zip(cohorts, contexts)):
        src = [i for i in range(n) if i != j and cohorts[i].organ == h.organ and P[i] is not None and np.any(P[i])]
        if not src or P[j] is None:
            continue
        R = L.Reading(c, Y, h.organ, programme=np.stack([P[i] for i in src]))
        G, e = R.reference(lam=L.Reading(c, Y, h.organ).reference()[1])[0][0], R.e     # G: (common, own) x sources x 2 x 2
        W = h.arms(n_null, [SEED, j, int(rng.integers(1 << 30))], exchange=True)
        r = []
        for a in (0, 1):
            S = c.S(W[a])
            d = c.h[0] - (W[a] @ c.h[0] / W[a].sum(1, keepdims=True))[:, None]
            m = np.einsum("dn,dna,nsx->dsax", W[a], d, e, optimize=True)
            known = np.einsum("pxy,psyz->sxz", L.turn(k[j][a]), G)
            r.append(np.trace(m - S[:, None] @ known, axis1=2, axis2=3) / np.trace(S, axis1=1, axis2=2)[:, None])
        d = r[0] - r[1]
        M[src, j] = (d[0] - d[1:].mean(0)) / d[1:].std(0)
    return M


def information(h: Cohort, c):
    """What a cohort can tell: harmonic size of its arms times the reliability of its clock."""
    return c.reliability / (1 / h.case.sum() + 1 / (~h.case).sum())


def within_minus_between(M, cls, organ, size, rng, n_perm=5000):
    """Mean of M for pairs of one disease minus pairs of different diseases of one organ (weights: root of the product of the two cohorts' `size`,
    chosen on simulated rhythms); disease labels exchanged between the cohorts of an organ."""
    cls, organ, rng = np.asarray(cls), np.asarray(organ), np.random.default_rng(rng)
    ok, w = np.isfinite(M), np.sqrt(np.outer(size, size))
    mean = lambda k: np.sum((w * M)[k]) / np.sum(w[k])                                 # noqa: E731

    def stat(v):
        same = v[:, None] == v[None]
        return mean(ok & same) - mean(ok & ~same)
    null = []
    for _ in range(n_perm):
        v = cls.copy()
        for o in np.unique(organ):
            i = np.flatnonzero(organ == o)
            v[i] = v[rng.permutation(i)]
        null.append(stat(v))
    s = cls[:, None] == cls[None]
    return dict(within=mean(ok & s), between=mean(ok & ~s), pairs=int((ok & s).sum()), difference=stat(cls), z=z_of(stat(cls), null), p=(1 + np.sum(np.array(null) >= stat(cls))) / (n_perm + 1))


# ---- companion clocks -----------------------------------------------------------------------------------------------------------------------


def companions(sudden, genes, n_genes=14):
    """Other programmes that a sample carries, as clocks: 50 processes (Hallmark) and the targets of every factor that is not of the clock (ChIP-Atlas, 100
    genes bound best). Random genes of the clock's level (registered) share no state: the median set can be read in 8 of 123 cohorts, the clock in 114.
    Of each set the 14 genes that share most, expressed in every organ at levels like the clock's, with their two main axes in healthy GTEx organs
    (within tissues, gene-own variance out) in the place of amplitude and hour; clock-like and responsive genes never."""
    from common import tf_activity as F
    from common.paths import DATA
    level = pd.concat([t.Y.mean() for t in sudden], axis=1).dropna().mean(axis=1)
    a, b = level.reindex(C.CLOCK.genes).dropna().agg(["min", "max"])
    ok = level.index[(level >= a) & (level <= b) & ~level.index.isin(list(C.EXCLUDED)) & level.index.isin(genes)]
    y = np.concatenate([c.y[:, c.genes.get_indexer(ok)] for c in T.contexts_of(sudden, ok)]).astype(float)
    sets = {v[0].replace("HALLMARK_", "").replace("_", " ").lower(): v[2:] for v in (line.rstrip("\n").split("\t") for line in open(DATA / "reference/h.all.v2024.1.Hs.symbols.gmt"))}
    B = F.binding("hg38")
    sets |= {f"targets of {f}": B[f].nlargest(100).index for f in B.columns if f not in CLOCK_FACTORS}

    def axes(k, scaled):
        """Loadings (complex) of the genes k on the two main axes of what they share."""
        v = y[:, k] - y[:, k].mean(1, keepdims=True)
        if scaled:
            v = v / v.std(0)
        S = v.T @ v / len(v)
        own = np.diag(S).copy()
        for _ in range(20):                                                            # gene-own variance out (principal factors)
            e, u = np.linalg.eigh(S - np.diag(own))
            f = u[:, -2:] * np.sqrt(np.maximum(e[-2:], 0))
            own = np.maximum(np.diag(S) - (f**2).sum(1), .05 * np.diag(S))
        return f[:, 1] + 1j * f[:, 0]
    out = []
    for name, g in sets.items():
        k = np.flatnonzero(ok.isin(g))
        if len(k) < 2 * n_genes:
            continue
        k = k[np.argsort(-np.abs(axes(k, True)))[:n_genes]]
        if any(len(set(ok[k]) & set(w.genes)) > n_genes // 2 for w in out):             # the same programme under another name
            continue
        z = axes(k, False)
        out.append(type(C.CLOCK)(tuple(ok[k]), np.abs(z), np.angle(z), name=name))
    return out


def companion_yardstick(m, sudden, waveform, genes, seed):
    """Yardstick of a companion clock: its state in the donor's other organs, its own genes left out of the programmes. Returns (yardstick, offset); None if
    it cannot be read from outside in at least 12 organs."""
    body = X.Body("sudden", m, genes=waveform)
    tissues, own = [], {}
    for t in sudden:
        h, noise = body.outside(t.info["tissue"])
        at = h.index.get_indexer(t.person)
        keep = at >= 0
        if keep.sum() < 50:
            continue
        v = h.to_numpy()[at[keep]]
        u = copy.copy(t)
        u.person, u.Y, u.design, u.states = np.asarray(t.person)[keep], t.Y[keep], t.design[keep], [(v, noise)]
        tissues.append(u)
        if t.info["tissue"] in body.x:
            x = body.x[t.info["tissue"]].reindex(u.person).to_numpy()
            Q = L.basis(np.c_[np.ones(keep.sum()), u.design])
            a, b = (z - Q @ (Q.T @ z) for z in (v, x))
            own[t.organ] = own.get(t.organ, 0) + complex(np.vdot(a, b))
    g = [x for x in genes if x not in set(waveform.genes)]
    if len({t.organ for t in tissues}) < 12:
        return None, None
    return T.yardstick(tissues, g, seed), {o: float(np.angle(z)) for o, z in own.items()}


def healthy(sudden, genes):
    """GTEx organs ready for the state of any gene set in the same library: (tissue, context with every gene, counts)."""
    return [(t, L.Context(t, None, C.EXCLUDED, axes_from=genes), X.expression(t.info["tissue"])[1]) for t in sudden]


def own_yardstick(organs_, waveform, genes, seed):
    """Yardstick learned from the state of the gene set in the organ itself (same library, as in the cohorts); None if it is read in fewer than 12 organs.
    Programmes that the donor's other organs teach are hardly kept elsewhere for any set but the clock (companions_outside.csv), so a loss in cases can
    be compared between the clock and other programmes only on this yardstick."""
    tissues = []
    for t, c0, counts in organs_:
        if len(C.restrict(waveform, set(c0.genes)).genes) >= MIN_CLOCK:
            c = L.own_clock(copy.copy(c0), waveform, counts)
            if c.reliability >= MIN_REL:
                tissues.append(T.with_(t, states=[(c.h[0], c.noise[0])]))
    if len({t.organ for t in tissues}) < 12:
        return None
    return T.yardstick(tissues, [x for x in genes if x not in set(waveform.genes)], seed)


# ---- scoring -----------------------------------------------------------------------------------------------------------------------------------


def health(Y):
    """Healthy GTEx organs read by their own clock in the same library (state 1), against the body's clock: how far that reading differs by itself."""
    rows, W = [], Y.weights(1000, SEED)
    for o in Y.organs:
        i = Y.organs.index(o)
        B, ref = Y.slopes([e[:, 0, i] for e in Y.E], W, 1)[i], Y.reference(o, W)[0]    # draws x parts x 2 x 2; draws x (common, own) x parts x 2 x 2
        if np.isnan(B).any():
            continue
        M = np.stack([ref[:, :, :2], L.J @ ref[:, :, :2]], 2).reshape(len(ref), 4, 2, 4)
        scale = 1 / np.sum(ref[0, :, :2] ** 2, (0, 2, 3))
        k = L.solve(np.einsum("diqx,djqx,q->dij", M, M, scale), np.einsum("diqx,dqx,q->di", M, B[:, :2].reshape(len(B), 2, 4), scale))
        rows.append(dict(organ=o, turned_h=np.angle(k[0, 0]) * 12 / np.pi, **T.line(k)))
    return pd.DataFrame(rows)


def score_cohorts(hs, cs, Y, n, seed):
    """Terms (observed, n resampled, n with exchanged labels) of all cohorts."""
    return [terms(h, c, Y, *draws(h, n, [seed, i])) for i, (h, c) in enumerate(zip(hs, cs))]


def result(E, n):
    k = pooled(E)
    r = log_ratios(k)
    q, z = L.interval(r[:n + 1]), r[n + 1:]
    out = dict(cohorts=len(E))
    for j, name in enumerate(("common", "own", "own_over_common")):
        out |= {name: np.exp(r[0, j]), f"{name}_lo": np.exp(q[0, j]), f"{name}_hi": np.exp(q[1, j]), f"{name}_p": (1 + np.sum(z[:, j] <= r[0, j])) / (n + 1), f"{name}_z": z_of(r[0, j], z[:, j])}
        if j < 2:
            out |= {f"case_{name}": k[0][0, j], f"control_{name}": k[1][0, j]}
    return out


_Z = {}


def companion(i, n=200):
    """One companion programme through the whole reading, as the clock: yardstick, cohorts, what cases keep, changes shared within a disease."""
    from clocksync.config import limit_threads
    limit_threads(2)
    warnings.filterwarnings("ignore")
    wave = _Z["waves"][i]
    if _Z["outside"]:
        Y, offset = companion_yardstick(_Z["meta"], _Z["sudden"], wave, _Z["genes"], i)
    else:
        Y, offset = own_yardstick(_Z["healthy"], wave, _Z["genes"], i), {}
    hs, cs = [], []
    for h in _Z["cohorts"] if Y is not None else []:
        if h.organ in Y.organs and len(C.restrict(wave, set(h.context.genes)).genes) >= MIN_CLOCK:
            c = read_clock(h, wave, offset.get(h.organ, 0.0))
            if readable(c, h):
                hs.append(h), cs.append(c)
    first = dict(companion=i, name=wave.name, cohorts=len(hs), organs=0 if Y is None else len(Y.organs))
    if len(hs) < 20:
        log("companion", i, wave.name, "not readable")
        return first | dict(readable=False)
    E = score_cohorts(hs, cs, Y, n, 1000 + i)
    p = pooled(E)
    r = log_ratios(p)
    k = [[x[0] for x in solved([[v[:1] for v in e]])] for e in E]
    M = new_table(hs, cs, Y, k, np.random.default_rng([SEED, i]), 60, drop=wave.genes)
    t = within_minus_between(M, [h.cls for h in hs], [h.organ for h in hs], [information(h, c) for h, c in zip(hs, cs)], i, 500)
    log("companion", i, wave.name, "done")
    parts = ("common", "own", "own_over_common")
    return first | dict(readable=True, reliability=np.median([c.reliability for c in cs]), **{f"control_{a}": p[1][0, j] for j, a in enumerate(parts[:2])}, **{f"control_{a}_se": p[1][1:n + 1, j].std() for j, a in enumerate(parts[:2])},
                        **{a: r[0, j] for j, a in enumerate(parts)}, **{f"{a}_se": r[1:n + 1, j].std() for j, a in enumerate(parts)}, **{f"{a}_z": z_of(r[0, j], r[n + 1:, j]) for j, a in enumerate(parts)},
                        new=t["difference"], new_z=t["z"], new_within=t["within"])


def among(r, se, clock, clock_se):
    """Is the clock's log ratio lower than those of the companion programmes? Their mean and true spread (sampling noise out: DerSimonian-Laird), one-sided p."""
    from scipy.stats import norm
    ok = np.isfinite(r) & np.isfinite(se) & (se > 0)
    r, w = r[ok].to_numpy(), 1 / se[ok].to_numpy() ** 2
    m = np.sum(w * r) / w.sum()
    tau2 = max((np.sum(w * (r - m) ** 2) - (len(r) - 1)) / (w.sum() - np.sum(w**2) / w.sum()), 0)
    v = 1 / (1 / w + tau2)
    m, sm = np.sum(v * r) / v.sum(), 1 / np.sqrt(v.sum())
    return dict(companions=len(r), companion_mean=np.exp(m), companion_mean_lo=np.exp(m - 1.96 * sm), companion_mean_hi=np.exp(m + 1.96 * sm), companion_spread=np.sqrt(tau2), p_companion=float(norm.cdf((clock - m) / np.sqrt(tau2 + sm**2 + clock_se**2))))


def z_of(value, null):
    return float((value - np.mean(null)) / np.std(null))


TIMED = [("type 2 diabetes, fat", "adipose_t2d_gse104674", "T2D", "lean healthy", "fat", -1), ("type 2 diabetes, myotubes", "myotube_t2d_gse182117", "T2D_CTL", "NGT_CTL", "muscle", 12),
         ("high glucose and insulin, myotubes", "myotube_t2d_gse182117", "NGT_HGI", "NGT_CTL", "muscle", 12), ("palmitate, myotubes", "myotube_palmitate_gse205677", "NGT_PAL", "NGT_CTL", "muscle", 12),
         ("CLOCK knock-down, myotubes", "myotube_sync_gse109825", "siClock", "siControl", "muscle", 12), ("hepatitis C, human liver in mice", "hcv_chimeric_liver_gse200811", "HCV", "uninfected", "liver", -1),
         ("sun-exposed against protected skin", "skin_photoexposed_gse326530", "photoexposed", "photoprotected", "skin", -1)]


def timed(Y, offset, n=1000):
    """Series with known hours: k of both arms, per unit of the arm's own clock."""
    rows = []
    for name, bundle, case, control, organ, first in TIMED:
        for arm in (case, control):
            t = X.human([(bundle, arm, organ, first)], "timed")
            if t:
                c = T.contexts_of([X.turned(t[0], offset[organ])], Y.genes)
                rows.append(dict(series=name, arm=arm, case=arm == case, organ=organ, samples=len(c[0].person), persons=len(set(c[0].person)), clock=abs(t[0].info["clock"]), **T.kept(c, Y, n, [SEED, len(rows)])))
    return pd.DataFrame(rows)


def run_companions(jobs, outside):
    import multiprocessing as mp
    Z = T.load(groups=(), elsewhere=False)
    hs = [h.clean(Z["genes"]) for h in (cohort(c) for c in contrasts(Z["organs"])) if h is not None]
    _Z.update(meta=Z["meta"], sudden=[T.with_(t, states=t.states[:1]) for t in Z["sudden"]], genes=Z["genes"], cohorts=hs, waves=companions(Z["sudden"], Z["genes"]), outside=outside, healthy=None if outside else healthy(Z["sudden"], Z["genes"]))
    number = len(_Z["waves"])
    log(len(hs), "cohorts;", number, "companions")
    R = []
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=8) as pool:
        for x in pool.imap_unordered(companion, range(number)):                        # saved after every companion
            R.append(x)
            pd.DataFrame(R).to_csv(OUT / ("companions_outside.csv" if outside else "companions.csv"), index=False)
    Q = pd.DataFrame(R)
    Q = Q[Q.readable]
    print(len(Q), "of", number, "can be read; cohorts read:", Q.cohorts.median(), "reliability:", round(Q.reliability.median(), 2))
    print(Q[["cohorts", "reliability", "control_common", "control_own", "common", "own", "own_over_common", "common_se", "own_se", "new_z"]].quantile([.05, .5, .95]).round(2).to_string())


def as_measured(n=1000):
    """The pooled readings with the main axes of expression (cell mix, quality) left in the yardstick and in the cohorts."""
    X.AXES = 0
    Z = T.load(groups=(), elsewhere=False, axes=0)
    Y, rows = T.yardstick([T.with_(t, states=t.states[:1]) for t in Z["sudden"]], Z["genes"]), []
    for cancer in (False, True):
        hs = [h.clean(Z["genes"]) for h in (cohort(c) for c in contrasts(Z["organs"], cancer=cancer)) if h is not None]
        cs = [read_clock(h, C.CLOCK, Z["offset"][h.organ]) for h in hs]
        k = [i for i, (h, c) in enumerate(zip(hs, cs)) if readable(c, h)]
        E = dict(zip(k, score_cohorts([hs[i] for i in k], [cs[i] for i in k], Y, n, 2)))
        for name, inside in (("tumours", lambda h: True),) if cancer else (("all", lambda h: True), ("without inflamed skin", lambda h: h.organ != "skin"), ("psoriasis", lambda h: h.cls == "psoriasis")):
            rows.append(dict(set=name, **result([E[i] for i in k if inside(hs[i])], n)))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "as_measured.csv", index=False)
    print(t.round(3).T.to_string())


def post_hoc(n=N_BOOT):
    """Sets of cohorts chosen after scoring, on the registered yardstick."""
    Z = T.load(groups=(), elsewhere=False, second="own")
    Y = T.yardstick(Z["sudden"], Z["genes"], learn=(0,), groups=T.GROUPS)
    hs = [h.clean(Z["genes"]) for h in (cohort(c) for c in contrasts(Z["organs"])) if h is not None]
    cs = [read_clock(h, C.CLOCK, Z["offset"][h.organ]) for h in hs]
    k = [i for i, (h, c) in enumerate(zip(hs, cs)) if readable(c, h)]
    hs, rows = [hs[i] for i in k], []
    E, hcm = score_cohorts(hs, [cs[i] for i in k], Y, n, 0), "hypertrophic cardiomyopathy"
    for name, inside in (("all (as registered)", lambda h: True), ("without psoriasis", lambda h: h.cls != "psoriasis"), ("inflamed skin without psoriasis", lambda h: h.organ == "skin" and h.cls != "psoriasis"),
                         ("psoriasis", lambda h: h.cls == "psoriasis"), ("psoriasis, pairs of one person", lambda h: h.cls == "psoriasis" and h.pairs), ("psoriasis, without the two largest cohorts", lambda h: h.cls == "psoriasis" and h.case.sum() < 81),
                         ("heart", lambda h: h.organ == "heart"), ("heart without hypertrophic cardiomyopathy", lambda h: h.organ == "heart" and h.cls != hcm), ("all without psoriasis and hypertrophic cardiomyopathy", lambda h: h.cls not in ("psoriasis", hcm))):
        j = [i for i, h in enumerate(hs) if inside(h)]
        rows.append(dict(set=name, cases=sum(int(hs[i].case.sum()) for i in j), controls=sum(int((~hs[i].case).sum()) for i in j), **result([E[i] for i in j], n)))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "posthoc_sets.csv", index=False)
    print(t.round(3).T.to_string())


def main():
    import argparse
    import json

    from clocksync.config import limit_threads
    from statsmodels.stats.multitest import multipletests
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["companions", "score", "as_measured", "post_hoc"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--outside", action="store_true", help="companions: yardstick from the state in the donor's other organs, as for the clock")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(8)
    if a.stage == "companions":
        return run_companions(a.jobs, a.outside)
    if a.stage == "as_measured":
        return as_measured()
    if a.stage == "post_hoc":
        return post_hoc()
    gate, n, rng = json.load(open(OUT / "gate.json")), N_BOOT, np.random.default_rng(SEED)
    Z = T.load(groups=(), elsewhere=False, second="own")
    genes, sudden = Z["genes"], Z["sudden"]
    Y = T.yardstick(sudden, genes, learn=(0,), groups=T.GROUPS)
    health(Y).to_csv(OUT / "health.csv", index=False)
    timed(Y, Z["offset"]).to_csv(OUT / "timed.csv", index=False)
    log("yardstick and healthy organs done")
    all_ = [cohort(c) for c in contrasts(Z["organs"])]
    hs = [h.clean(genes) for h in all_ if h is not None]
    cs = [read_clock(h, C.CLOCK, Z["offset"][h.organ]) for h in hs]
    ok = [readable(c, h) for h, c in zip(hs, cs)]
    R, D_ = [h for h, o in zip(hs, ok) if o], [c for c, o in zip(cs, ok) if o]
    log(len(R), "cohorts read of", len(hs))
    E = score_cohorts(R, D_, Y, n, 0)
    main_ = result(E, n)
    Yo = own_yardstick(healthy(sudden, genes), C.CLOCK, genes, 0)                      # the clock read like its companions: each organ's own clock teaches
    co = [read_clock(h, C.CLOCK, 0.0) for h in R]
    Eo = score_cohorts(R, co, Yo, n, 0)
    alike = result(Eo, n)
    log("cohorts read on both yardsticks")
    cases, controls = sum(int(h.case.sum()) for h in R), sum(int((~h.case).sum()) for h in R)
    sub = [dict(set="all", cases=cases, controls=controls, **main_), dict(set="all, yardstick from the organ's own clock", cases=cases, controls=controls, **alike)]
    pick = lambda name, k: sub.append(dict(set=name, cases=sum(int(R[i].case.sum()) for i in k), controls=sum(int((~R[i].case).sum()) for i in k), **result([E[i] for i in k], n))) if len(k) else None      # noqa: E731
    pick("controls collected like the cases", [i for i, h in enumerate(R) if h.source == "same"])
    pick("without inflamed skin", [i for i, h in enumerate(R) if h.organ != "skin"])
    for o in sorted({h.organ for h in R}):
        pick(f"organ: {o}", [i for i, h in enumerate(R) if h.organ == o])
    for v in sorted({h.cls for h in R}):
        pick(f"disease: {v}", [i for i, h in enumerate(R) if h.cls == v])
    per = [dict(name=h.name, cls=h.cls, organ=h.organ, cases=int(h.case.sum()), controls=int((~h.case).sum()), source=h.source, reliability=c.reliability, **{k: v for k, v in result([e], n).items() if k != "cohorts"}) for h, c, e in zip(R, D_, E)]
    pd.DataFrame(per).to_csv(OUT / "cohorts.csv", index=False)
    log("cohorts scored")
    # new rhythms
    k = [[x[0] for x in solved([[v[:1] for v in e]])] for e in E]
    M = new_table(R, D_, Y, k, rng, 200)
    cls, organ, size = [h.cls for h in R], [h.organ for h in R], np.array([information(h, c) for h, c in zip(R, D_)])
    new = within_minus_between(M, cls, organ, size, rng, 10000)
    pd.DataFrame(M, index=[h.name for h in R], columns=[h.name for h in R]).to_csv(OUT / "new_table.csv")
    rows = []
    for v in sorted(set(cls)):
        i = np.array([x == v for x in cls])
        if i.sum() > 1:
            in_, out_ = M[np.ix_(i, i)], M[np.ix_(~i, i)]
            rows.append(dict(cls=v, cohorts=int(i.sum()), pairs=int(np.isfinite(in_).sum()), within=np.nanmean(in_) if np.isfinite(in_).any() else np.nan, between=np.nanmean(out_) if np.isfinite(out_).any() else np.nan))
    pd.DataFrame(rows).to_csv(OUT / "new_classes.csv", index=False)
    log("new rhythms scored")
    # tumours
    hc = [h for h in (cohort(c) for c in contrasts(Z["organs"], cancer=True)) if h is not None]
    cc = [read_clock(h.clean(genes), C.CLOCK, Z["offset"][h.organ]) for h in hc]
    keep = [i for i, (h, c) in enumerate(zip(hc, cc)) if readable(c, h)]
    if keep:
        Et = score_cohorts([hc[i] for i in keep], [cc[i] for i in keep], Y, n, 1)
        sub.append(dict(set="tumours against the same organ of the person", cases=sum(int(hc[i].case.sum()) for i in keep), controls=sum(int((~hc[i].case).sum()) for i in keep), **result(Et, n)))
        for j, i in enumerate(keep):
            sub.append(dict(set=f"tumour: {hc[i].name}", cases=int(hc[i].case.sum()), controls=int((~hc[i].case).sum()), **result([Et[j]], n)))
    pd.DataFrame(sub).to_csv(OUT / "classes.csv", index=False)
    log("tumours scored")
    Q = pd.read_csv(OUT / "companions.csv")
    Q = Q[Q.readable.astype(bool)]
    held = Q[(Q.control_common > 3 * Q.control_common_se) & (Q.control_own > 3 * Q.control_own_se)]      # a ratio needs something in the controls (rule set before scoring)
    t = []
    for h, what, k in (("H615.1", "own part, case / control", "own"), ("H615.2", "own over common part, case / control", "own_over_common"), ("shown", "common part, case / control", "common")):
        q = among(held[k], held[f"{k}_se"], np.log(alike[k]), (np.log(alike[f"{k}_hi"]) - np.log(alike[f"{k}_lo"])) / 3.92)
        t.append(dict(test=h, what=what, value=main_[k], lo=main_[f"{k}_lo"], hi=main_[f"{k}_hi"], z=main_[f"{k}_z"], p=main_[f"{k}_p"], as_companions=alike[k], as_companions_lo=alike[f"{k}_lo"], as_companions_hi=alike[f"{k}_hi"],
                      **q))
    q = Q.new_z.dropna()
    ko = [[x[0] for x in solved([[v[:1] for v in e]])] for e in Eo]
    no = within_minus_between(new_table(R, co, Yo, ko, rng, 200), cls, organ, size, rng, 5000)
    t.insert(2, dict(test="H615.3", what="change shared within a disease, minus between diseases", value=new["difference"], within=new["within"], between=new["between"], pairs=new["pairs"], z=new["z"], p=new["p"], as_companions=no["z"],
                     p_companion=(1 + (q >= no["z"]).sum()) / (1 + len(q)), companions=len(q), companion_median=q.median(), companion_q95=q.quantile(.95)))
    t = pd.DataFrame(t)
    h = t.test.str.startswith("H") & t.test.map(lambda x: gate.get(x, False))
    t["gate"] = t.test.map(gate)
    t.loc[h, "p_holm"] = multipletests(np.maximum(t[h].p, t[h].p_companion), method="holm")[1] if h.any() else []
    t["passed"] = t.p_holm < .05 if "p_holm" in t else False
    t.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
    print(t.round(4).to_string(index=False))
    print(pd.DataFrame(sub).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
