"""A628: tissues of animals taken at recorded hours, in the form of `loud.Group`. The same hour is read in every tissue, so nothing here rests on how well the
body's clock is read from a donor's other organs.

    Timed("baboon")     Mure 2018: 12 animals, one every 2 h          Timed("mouse")     Deota 2023: 48 mice, two per 2 h, fed at will or at night only

    .strength(part)          (log amplitude of every tissue's own clock, its error): 24 h wave of its clock state; nan where no clock is read in all animals
    .squares(i, part, cell)  squared 24 h wave of every gene of tissue i and its error per axis; feeding arm and amount of that cell type taken out
    .halves(r)               two halves of the animals, each spread over the day
    .plant(...)              power: fitted waves taken out, hours exchanged between animals, a known programme added
"""
import sys
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A624_makers/scripts"), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[2] / "A580_outputs_calibration/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.special import digamma, polygamma  # noqa: E402

import contexts as X  # noqa: E402
import daily as D  # noqa: E402
import maps628 as MP  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import clock_outputs as C  # noqa: E402

F, V, G = "subcutaneous fat", "visceral fat", "small intestine"
SUPPORT = ("fibroblast", "endothelium", "smooth muscle", "macrophage")
TISSUES = {                                                                            # tissue -> (organ, map); fat of no stated place (WAT), glands without an atlas, eye, marrow, testis, brain left out
    "baboon": dict(AOR=("artery",) * 2, HEA=("heart",) * 2, LIV=("liver",) * 2, LUN=("lung",) * 2, MUA=("muscle",) * 2, MUG=("muscle",) * 2, SKI=("skin",) * 2, THR=("thyroid",) * 2, PRO=("prostate",) * 2, OMF=("fat", V), WAM=("fat", V),
                   WAR=("fat", V), WAP=("fat", V), WAS=("fat", F), OES=("gullet",) * 2, ANT=("stomach",) * 2, STF=("stomach",) * 2, DUO=(G, G), ILE=(G, G), CEC=("colon",) * 2, ASC=("colon",) * 2, DEC=("colon",) * 2, KIC=("kidney",) * 2,
                   KIM=("kidney",) * 2, PAN=("pancreas",) * 2, SPL=("spleen",) * 2, AXL=("lymph node",) * 2, MEL=("lymph node",) * 2, BLA=("bladder",) * 2),
    # BAT left out: the clock genes of its libraries peak half a day away from every other tissue (BMAL1 lowest at ZT 4 to 6), hours or labels are not those of the animals
    "mouse": {"Heart": ("heart",) * 2, "Liver": ("liver",) * 2, "Lung": ("lung",) * 2, "Muscle": ("muscle",) * 2, "eWAT": ("fat", V), "iWAT": ("fat", F), "Duodenum": (G, G), "Jejunum": (G, G), "Ileum": (G, G),
              "Kidney cortex": ("kidney",) * 2, "Kidney medulla": ("kidney",) * 2, "Stomach": ("stomach",) * 2, "Spleen": ("spleen",) * 2, "Pancreas": ("pancreas",) * 2}}


def tables(species):
    """{tissue: (Expression, hours, animals, arms)}."""
    if species == "mouse":
        import mouse as M
        out = {}
        for t in TISSUES[species]:
            E, d = M.load("deota", t)
            out[t] = E, d.zt.to_numpy(float), d.index.astype(str).to_numpy(), pd.factorize(d.arm)[0]
        return out
    import a407 as A
    pb, zt = A.A.table("baboon"), A.B.data.load("baboon")[1].zt.astype(float)
    zt.index = zt.index.astype(str)
    out = {}
    for t in TISSUES[species]:
        r = pb[pb.compartment == t]
        r = r.set_index(r.donor.astype(str))
        E = C.Expression.from_counts(r.drop(columns=[c for c in ("donor", "compartment", "depth", "stratum") if c in r]), r.depth.to_numpy(float), min_cpm=5)
        out[t] = E, zt.loc[r.index].to_numpy(), r.index.to_numpy(), np.zeros(len(r), int)
    return out


def moderated(v, d):
    """Residual variances shrunk to their common value (empirical Bayes, as limma): with few degrees of freedom single genes look quiet by chance."""
    z = np.log(np.maximum(v, 1e-12)) - digamma(d / 2) + np.log(d / 2)
    e = np.var(z, ddof=1) - polygamma(1, d / 2)
    if e <= 0:
        return np.full_like(v, np.exp(z.mean()))
    y = .5 + 1 / e                                                                     # inverse trigamma by Newton
    for _ in range(50):
        y += (t := polygamma(1, y)) * (1 - t / e) / polygamma(2, y)
    return (2 * y * np.exp(z.mean() + digamma(y) - np.log(y)) + d * v) / (2 * y + d)


class Timed:
    def __init__(self, species, least_cpm=5.0):
        self.species, T, self.report = species, tables(species), []
        self.names = list(T)
        self.organ = [TISSUES[species][t][0] for t in self.names]
        level, self.y, self.genes, self.hours, self.animal, self.arm, self.state, self.read = {}, [], [], [], [], [], [], []
        for t in self.names:
            E, h, who, arm = T[t]
            y = E.y.copy()
            y.columns = [canonical(c) for c in y.columns]
            y = y.loc[:, ~y.columns.duplicated()]
            level[t] = y.mean(0) + np.log(1e6)
            ok = (y.median(0) + np.log(1e6) >= np.log(least_cpm)) & ~y.columns.isin(C.EXCLUDED) & ~y.columns.str.match(D.K.SKIP)
            self.genes.append(y.columns[ok]), self.y.append(y.loc[:, ok].to_numpy(float)), self.hours.append(h), self.animal.append(who), self.arm.append(arm)
            self.state.append(C._set_terms(E, C.restrict(C.CLOCK, E.level.index), arm)[0])
            self.read.append(X.timed(t, E, h, who, t, species, labels=arm, fallback=0j).info["readable"])
        S, M = MP.shares(level, {t: TISSUES[species][t][1] for t in self.names}, dict(zip(self.names, self.organ)), report=self.report)
        self.atlas = SimpleNamespace(common={t: s.T.groupby(lambda c: D.ONE_NAME.get(c, c)).sum().T for t, s in S.items()}, own={})
        for t in self.names:                                                           # A624's rule for a cell type's own genes
            L = M[TISSUES[species][t][1]].level.reindex(S[t].index)
            v = np.sort(L.to_numpy(), 1)
            top = S[t].idxmax(1)
            self.atlas.own[t] = top.where((S[t].max(1) >= D.ONLY) & ((v[:, -1] + 1) / (v[:, -2] + 1) >= D.TIMES) & (top == L.idxmax(1)))
        self.amount = [{c: self._amount(i, c) for c in SUPPORT} for i in range(len(self.names))]
        a = pd.DataFrame(dict(animal=np.concatenate(self.animal), hour=np.concatenate(self.hours), arm=np.concatenate(self.arm))).drop_duplicates("animal")
        self.animals = a.sort_values(["arm", "hour", "animal"]).reset_index(drop=True)
        self.reset()

    def _amount(self, i, cell):
        """Mean of the cell type's own genes (z-scored within arm); of all genes it makes where fewer than 8 are its own; none below 8."""
        t, arm = self.names[i], self._arms(i)
        own = self.atlas.own[t].reindex(self.genes[i]).map(lambda k: D.ONE_NAME.get(k, k), na_action="ignore")
        j = (own == cell).to_numpy()
        if j.sum() < 8 and cell in self.atlas.common[t]:
            j = (self.atlas.common[t][cell].reindex(self.genes[i]) >= .6).to_numpy()
        if j.sum() < 8:
            return None
        z = self.y[i][:, j]
        z = z - arm @ np.linalg.lstsq(arm, z, rcond=None)[0]
        return (z / z.std(0)).mean(1)

    def _arms(self, i):
        return np.eye(self.arm[i].max() + 1)[self.arm[i]]

    # ---- what is read ----

    def reset(self):
        """As recorded."""
        self.h = [self._wave(h) for h in self.hours]
        self.work, self.x, self.now = self.y, self.state, self.animals

    @staticmethod
    def _wave(h):
        return np.c_[np.cos(h * C.W24), np.sin(h * C.W24)]

    def halves(self, r):
        """r-th split. Baboons: the 12 hours fall into four triangles (0, 8, 16 h and so on), two to each half, three ways. Mice: one of the two of every hour and arm."""
        a = self.now
        if self.species == "baboon":
            tri = (a.hour % 8 // 2).astype(int)
            first = [0, 1 + r % 3]
            return set(a.animal[tri.isin(first)]), set(a.animal[~tri.isin(first)])
        rng = np.random.default_rng([628, r])
        one = a.groupby(["arm", "hour"]).animal.transform(lambda s: rng.permutation(len(s))) == 0
        return set(a.animal[one]), set(a.animal[~one])

    def rows(self, i, part):
        return np.ones(len(self.animal[i]), bool) if part is None else np.isin(self.animal[i], list(part))

    def _fit(self, y, i, k, extra=None):
        """(wave 2 x genes, residual variance, degrees of freedom, trace of the inverse design) in rows k."""
        A = self._arms(i)[k]
        A = A[:, A.any(0)]
        Q = np.linalg.qr(A if extra is None else np.c_[A, extra[k]])[0]
        h, y = self.h[i][k], y[k]
        h, y = h - Q @ (Q.T @ h), y - Q @ (Q.T @ y)
        inv = np.linalg.inv(h.T @ h)
        b = inv @ (h.T @ y)
        d = k.sum() - Q.shape[1] - 2
        return b, ((y - h @ b) ** 2).sum(0) / d, d, np.trace(inv)

    def strength(self, part=None):
        """(log amplitude of every tissue's own clock, its error)."""
        out = []
        for i, x in enumerate(self.x):
            b, v, _, tr = self._fit(np.c_[x.real, x.imag], i, self.rows(i, part))
            a = ((b[0, 0] + 1j * b[0, 1]) - 1j * (b[1, 0] + 1j * b[1, 1])) / 2         # x = a e^(i hour)
            e = float(v.sum() * tr / 4)                                                # E |error of a|^2
            out.append((.5 * np.log(max(abs(a) ** 2 - e, .05 * abs(a) ** 2, 1e-6)), np.sqrt(e / 2) / abs(a)) if self.read[i] else (np.nan, np.nan))
        return tuple(np.array(out).T)

    def squares(self, i, part=None, cell=None):
        b, v, d, tr = self._fit(self.work[i], i, self.rows(i, part), self.amount[i].get(cell))
        return np.sum(b**2, 0), moderated(v, d) * tr / 2

    def rest(self, i, part=None, cell=None):
        """Per gene: variance between animals that is not the wave's."""
        _, v, d, _ = self._fit(self.work[i], i, self.rows(i, part), self.amount[i].get(cell))
        return moderated(v, d)

    # ---- power ----

    def still(self):
        """Expression and clock states without their 24 h wave (spread brought back to what the wave's two degrees of freedom took)."""
        self.reset()
        out = []
        for i in range(len(self.names)):
            k, A = self.rows(i, None), self._arms(i)
            H = np.c_[A, self.h[i]]
            grow = np.sqrt((len(k) - A.shape[1]) / (len(k) - H.shape[1]))
            y, x = self.y[i], np.c_[self.state[i].real, self.state[i].imag]
            m = A @ np.linalg.lstsq(A, y, rcond=None)[0]
            r = x - H @ np.linalg.lstsq(H, x, rcond=None)[0]
            out.append((m + grow * (y - H @ np.linalg.lstsq(H, y, rcond=None)[0]), grow * (r[:, 0] + 1j * r[:, 1])))
        return out

    def plant(self, still, slopes, log_strength, rng):
        """Hours exchanged between the animals of one arm, the same for all tissues; `slopes`: per tissue 2 x genes; clock states of that log strength."""
        a = self.animals
        to = dict(zip(a.animal, a.groupby("arm").hour.transform(lambda h: rng.permutation(h.to_numpy()))))
        self.now = a.assign(hour=a.animal.map(to))
        hours = [np.array([to[p] for p in who]) for who in self.animal]
        self.h = [self._wave(h) for h in hours]
        self.work = [y + h @ b for (y, _), h, b in zip(still, self.h, slopes)]
        self.x = [x + np.exp(s) * (h[:, 0] + 1j * h[:, 1]) for (_, x), h, s in zip(still, self.h, np.nan_to_num(log_strength, nan=-9))]
