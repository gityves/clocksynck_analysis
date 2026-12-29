"""A633: which regulators and cues go with the clock inside single cell types? MARA on untimed atlases.

    S = Setup()                     atlases of A632 (every cell type, not only supporting ones), binding table, lists of cue targets
    a = S.slopes(...)               activity slopes, units x 2 x readings: the slopes of all genes of a cell type on the clock state of the donor's OTHER cell types, regressed
                                    on what binds their start sites (156 factors, ridge) and averaged over known targets of a cue (lists)
    E = Patterns(S)                 three patterns: everywhere (mean over organs), one cell type in all organs (against the other cell types of the same atlas),
                                    one organ in all its cell types (against the other organs)

Ridge of the genes: penalty by cross-validation over the donors' expression, so it does not see the clock. Genes: at least a quarter of their highest level in the atlas
(RNA that leaks between cells), clock genes and clock-like genes out, cue genes in.
Nulls. donors: states exchanged, one exchange per atlas. genes: slopes exchanged between genes of like level and breadth, the same exchange in all cell types: genes cycle for
reasons that binding does not hold and agree between organs in that too; a regulator must do better than chance on the same slopes.
"""
import sys
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A632_organ_or_cell/scripts")]
import cells632 as K  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync._core.controls import CLOCK_LIKE, GC_TARGETS, IMMEDIATE_EARLY  # noqa: E402
from clocksync.genes import CLOCK_GENES, canonical  # noqa: E402
from common import gene_link as L  # noqa: E402
from common import tf_activity as F  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output"
CORTISOL = set(GC_TARGETS) - {"BHLHE40", "NFIL3"}                                      # the two are the clock's own as well
CLOCK_OUT = (set(CLOCK_LIKE) | set(CLOCK_GENES)) - CORTISOL
CLOCK_F = ("ARNTL", "CLOCK", "NPAS2", "BHLHE40", "BHLHE41", "CRY1", "DBP", "HLF", "TEF", "NFIL3", "NR1D1", "RORA", "RORC")
CUE_F = ("NR3C1", "HSF1", "SRF", "CREB1", "JUN", "HIF1A", "RELA", "FOXO1", "SREBF1", "PPARA", "KLF4", "SMAD3", "YAP1")
HEAT = "HSPA1A HSPA1B HSPH1 DNAJB1 HSPA8 HSP90AA1 HSP90AB1 DNAJA1 HSPE1 HSPD1 BAG3 HSPB1 HSPA4 HSPA4L CHORDC1 AHSA1 STIP1 FKBP4 CACYBP".split()
HALL = dict(oxygen="HYPOXIA", inflammation="TNFA_SIGNALING_VIA_NFKB", cholesterol="CHOLESTEROL_HOMEOSTASIS", interferon="INTERFERON_ALPHA_RESPONSE", unfolded="UNFOLDED_PROTEIN_RESPONSE", tgfb="TGF_BETA_SIGNALING", mtor="MTORC1_SIGNALING")
MIN_UNIT, SUPPORT = 20, K.CELLS


def lists():
    h = {r[0]: r[2:] for r in (x.split("\t") for x in (DATA / "msigdb_hallmark/h.all.v2024.1.Hs.symbols.gmt").read_text().strip().split("\n"))}
    out = dict(cortisol=sorted(CORTISOL), activity=sorted(IMMEDIATE_EARLY), heat=HEAT) | {k: h["HALLMARK_" + v] for k, v in HALL.items()}
    return {k: sorted({canonical(g) for g in v} - CLOCK_OUT) for k, v in out.items()}


class Setup:
    def __init__(self, sets=0, only=None):
        B = F.binding("hg38")
        self.genes = pd.Index([g for g in B.index if g not in CLOCK_OUT])
        self.B, self.factors, self.lists = B.loc[self.genes].to_numpy(float), list(B.columns), lists()
        self.names = self.factors + ["list " + k for k in self.lists]
        still = [g for g in self.genes if g not in K.C.EXCLUDED and g not in set(pd.read_csv(K.I.MADE).gene)]
        self.atlases, self.u = [], []
        for k, n in enumerate(only or [*K.S.ATLASES, *K.MORE]):
            A = K.Atlas(n, SimpleNamespace(genes=self.genes), k, sets=sets, still=still)
            if not A.u:
                continue
            self.atlases.append(A)
            for i, u in enumerate(A.u):
                if len(u["donor"]) >= MIN_UNIT:
                    self.u.append(self.unit(A, i, u))
        self.atlas = np.array([x.atlas for x in self.u])
        self.organ = np.array([x.organ for x in self.u])
        self.family = np.array([x.family for x in self.u])
        self.strata = self.bins()

    def unit(self, A, i, u):
        J = np.flatnonzero(u["good"] & (u["v"] > 1e-8))
        w = 1 / np.maximum(u["v"][J], np.quantile(u["v"][J], .2))
        w = w / w.mean()
        X = self.B[J]
        X = (X - np.average(X, axis=0, weights=w)) / np.maximum(X.std(0), 1e-9)
        r = np.sqrt(w)
        U, d, Vt = np.linalg.svd(X * r[:, None], full_matrices=False)
        y = (u["Y"][:, J] - (u["Y"][:, J] @ w / w.sum())[:, None]) * r
        p2, tot, n = np.sum((y @ U) ** 2, 0), np.sum(y**2), y.size / len(y)
        grid = np.geomspace(d[-1] ** 2 + 1e-3, 100 * d[0] ** 2, 60)
        lam = grid[np.argmin([(tot - np.sum(p2 * (2 * s - s**2))) / (n - s.sum()) ** 2 for s in (d**2 / (d**2 + g) for g in grid)])]
        W = (U * (d / (d**2 + lam))) @ Vt * r[:, None]                                 # genes x factors
        W = W - np.outer(w / w.sum(), W.sum(0))
        G, cols = self.genes[J], []
        for g in self.lists.values():
            k = G.isin(g).astype(float)
            cols.append(k / max(k.sum(), 1) - w / w.sum() if k.sum() >= 5 else np.full(len(J), np.nan))
        W = np.c_[W, np.stack(cols, 1)]
        W = (W / np.sqrt(np.sum(W**2 / w[:, None], 0))).astype(np.float32)             # one unit: noise of the reading if genes were independent
        full = np.zeros((len(self.genes), W.shape[1]), np.float32)
        full[J] = W
        part = u["cell"].split("|")[-1] if "|" in u["cell"] else ""
        return SimpleNamespace(A=A, i=i, u=u, J=J, W=full, P=(u["VY"][:, J] @ W).astype(float), atlas=A.name, organ={"eye": "eye", "optic nerve": "optic nerve"}.get(A.name, A.organ or A.name.split()[0]), family=u["family"], part=part, donors=len(u["donor"]))

    def bins(self):
        """Genes of like level and breadth: the pools in which slopes are exchanged."""
        lev = np.stack([np.where(np.isin(np.arange(len(self.genes)), x.J), x.u["level"], np.nan) for x in self.u])
        self.n_units = np.isfinite(lev).sum(0)
        level = np.nanmean(np.where(np.isfinite(lev).any(0), lev, 0), 0)
        q = pd.qcut(pd.Series(level).rank(method="first"), 5, labels=False).to_numpy()
        return np.where(self.n_units == 0, -1, np.digitize(self.n_units, [1, 10, 30, 60, 90]) * 10 + q)

    # ---- slopes ---------------------------------------------------------------------------------------------------------------------------

    def ops(self, x, s, order=None):
        """(inverse of the state's sum of squares, state) of a unit's donors, see `cells632.Unit.T`."""
        h, every, noise = s
        u = x.u
        at = u["at"] if order is None else order[u["at"]]
        a, b, e = h[x.i, at], every[at], noise[at]
        ok = np.isfinite(a) & np.isfinite(b)
        a, b = (L.two(np.where(ok, v, 0)) for v in (a, b))
        q = u["Q"] if ok.all() else np.linalg.qr(np.c_[u["Q"], np.eye(len(ok))[:, ~ok]])[0]
        a, b = (v - q @ (q.T @ v) for v in (a, b))
        raw = b.T @ u["V"] @ b
        w, R = np.linalg.eigh(raw - np.eye(2) * u["tr"] * e[ok].mean())
        return (R / np.maximum(w, .05 * np.trace(raw))) @ R.T, a, q, ok

    def slopes(self, states, order=None, genes=False):
        """units x 2 x readings; genes: also the slopes of every gene, units x 2 x genes (0 where not read)."""
        out, G = [], []
        for x in self.u:
            o = None if order is None else order[x.atlas]
            inv, a, *_ = self.ops(x, states[x.atlas], o)
            out.append(inv @ (a.T @ x.P))
            if genes:
                g = np.zeros((2, len(self.genes)), np.float32)
                g[:, x.J] = inv @ (a.T @ x.u["VY"][:, x.J])
                G.append(g)
        return (np.stack(out), np.stack(G)) if genes else np.stack(out)

    def orders(self, rng):
        return {A.name: A.order(rng) for A in self.atlases}

    def states(self, w=None):
        """`w`: number of a set of genes read in place of the clock."""
        return {A.name: A.states() if w is None else A.states(A.sets[w]) for A in self.atlases}

    def exchange(self, rng):
        """One exchange of genes within pools: index array."""
        to = np.arange(len(self.genes))
        for v in np.unique(self.strata[self.strata >= 0]):
            j = np.flatnonzero(self.strata == v)
            to[j] = rng.permutation(j)
        return to

    def by_genes(self, G, rng, n):
        """Readings with the slopes of the genes exchanged: n x units x 2 x readings. A gene not read here takes no part; the size is put right."""
        out = np.empty((n, len(self.u), 2, len(self.names)), np.float32)
        for k in range(n):
            to = self.exchange(rng)
            for i, x in enumerate(self.u):
                g = G[i][:, to]
                share = np.mean(np.any(g[:, x.J] != 0, 0))
                out[k, i] = g[:, x.J] @ x.W[x.J] / np.sqrt(max(share, .2))
        return out


class Patterns:
    """Statistic of every pattern from activity slopes a (... x units x 2 x readings), and its value under turns of whole organs."""

    def __init__(self, S, sd):
        """sd: units x readings, noise of a slope (donors exchanged)."""
        self.S, u = S, S.u
        self.w = 1 / np.maximum(np.nanmean(sd**2, 1), 1e-12)                           # one weight per unit
        self.organs = sorted(set(S.organ))
        self.M = {"everywhere": self.stack([self.mean(S.organ == o) for o in self.organs])}
        self.where = {"everywhere": self.organs}
        for f in SUPPORT:
            rows, here = [], []
            for o in self.organs:
                a, b = (S.organ == o) & (S.family == f), (S.organ == o) & (S.family != f)
                if a.any() and b.any():
                    rows.append(self.mean(a) - self.mean(b))
                    here.append(o)
            self.M["cell type: " + f], self.where["cell type: " + f] = self.stack(rows), here
        for o in self.organs:                                                          # an organ against the mean of the others, families as rows: do its cell types agree?
            rows, here = [], []
            for f in sorted(set(S.family[S.organ == o])):
                a, b = (S.organ == o) & (S.family == f), (S.organ != o) & (S.family == f)
                if a.any() and b.any():
                    rows.append(self.mean(a) - self.mean(b))
                    here.append(f)
            if len(rows) >= 3:
                self.M["organ: " + o], self.where["organ: " + o] = self.stack(rows), here

    def mean(self, k):
        v = np.where(k, self.w, 0)
        return v / v.sum()

    @staticmethod
    def stack(rows):
        return np.stack(rows)

    def rows(self, a, p):
        """... x rows x readings, complex: one number per organ (or per cell type)."""
        z = a[..., 0, :] + 1j * a[..., 1, :]
        return np.einsum("ru,...uf->...rf", self.M[p], z)

    def stat(self, a, p):
        """Size of the mean over rows against the scatter of the rows (as Hotelling, one variance for both axes): ... x readings."""
        z = self.rows(a, p)
        n = z.shape[-2]
        m = z.mean(-2)
        v = (np.abs(z - m[..., None, :]) ** 2).sum(-2) / (n - 1)
        return n * np.abs(m) ** 2 / v
