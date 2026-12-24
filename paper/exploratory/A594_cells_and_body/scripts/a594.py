"""A594 (registered in paper/docs/registered_experiments.md): cells in a dish have their clock but no body. How much of the daily
swing of a tissue's outputs is left there, per unit of clock?

    clock left    a_x(dish) / a_x(living tissue)      a: daily amplitude of the clock state, outputs left likewise for the outputs
    kappa         outputs left / clock left           1: the outputs' whole swing comes with the clock; 0: none of it.
                                                      angle: hours the outputs leave their living place against the clock

Outputs are the genes that are daily in the living tissue, learned without the persons in which their living amplitude is measured
(cross-fit), and expressed in the dish; for the liver (18 mice, too few to learn from) the GTEx liver programme. Dish samples are
used from 12 h after synchronisation.

    python a594.py check     # living against living: four persons play the dish (kappa = 1 expected)
    python a594.py score     # ../output/{pairs,pooled,knockdown}.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER / "exploratory/A592_mouse_disease/scripts"), str(PAPER / "exploratory/A582_disease_outputs/scripts"), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import a592 as M  # noqa: E402
import timed as T  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS, Waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_BOOT, N_SETS = 594, 4000, 500
# tissue: living series (bundle, arm, folds, unit), cells (name, bundle, arm, first hour, unit), GTEx programme
PAIRS = {"muscle": (("muscle_gse108539", "hourly-feeding routine", 5, "person"),
                    [("myotubes, 7 donors", "myotube_t2d_gse182117", "NGT_CTL", 12, "person"), ("myotubes, 2 donors", "myotube_sync_gse109825", "siControl", 12, "sample")], "Muscle - Skeletal"),
         "skin": (("skin_dermis_gse205155", "dermis", 5, "person"), [("fibroblasts, 6 donors", "fibroblast_dex_gse263713", "Dexamethasone", 12, "person")], "Skin - Not Sun Exposed (Suprapubic)"),
         "liver": (("hcv_chimeric_liver_gse200811", "uninfected", 3, "sample"), [("hepatocytes, 1 donor", "hepatocyte_sync_gse218242", "WT synchronised", 24, "sample")], "Liver")}
KNOCKDOWN = [("CLOCK knock-down, myotubes", "myotube_sync_gse109825", "siControl", "siClock", 12, "muscle"), ("BMAL1 knock-down, hepatocytes", "hepatocyte_bmal_kd_gse218243", "NT control siRNA", "BMAL1 siRNA", 24, "liver")]


class Series:
    """One series: expression, hours, persons; genes centred within the person when a person gives several hours."""

    def __init__(self, bundle, arms, first=0, unit="person"):
        x, m, kind = M.expression("human", bundle)
        h = pd.to_numeric(m.hour, errors="coerce")
        k = (m.arm.isin([arms] if isinstance(arms, str) else arms) & (h >= first)).to_numpy()
        self.X, self.m, self.h = M.build(x[k], kind), m[k].reset_index(drop=True), h[k].to_numpy(float)
        self.person, self.unit = self.m.person.astype(str).to_numpy(), unit
        self.labels = np.array([f"{a}|{p}" for a, p in zip(self.m.arm, self.person)]) if self.m.person.nunique() < len(self.m) else self.m.arm.astype(str).to_numpy()

    def rows(self, k):
        s = object.__new__(Series)
        s.X, s.m, s.h, s.person, s.unit, s.labels = self.X.rows(k), self.m[k], self.h[k], self.person[k], self.unit, self.labels[k]
        return s

    def states(self, sets):
        return np.array([C._set_terms(self.X, w, self.labels)[0] for w in sets]).T

    def units(self, Z):
        """Daily amplitude: one estimate per person (rows), or the fit and its residual draws (`sample`)."""
        if self.unit == "person":
            ids = [p for p in pd.unique(self.person) if (self.person == p).sum() >= 4]
            return np.array([T._row(self.h[self.person == p])[0] @ Z[self.person == p] for p in ids])
        return None

    def amplitude(self, Z, n, rng):
        """(estimate, draws) per column of Z."""
        if self.unit == "person":
            A = self.units(Z)
            i = rng.integers(0, len(A), size=(n, len(A)))
            return A.mean(0), A[i].mean(1)
        h, F = T._row(self.h)
        r = Z - F @ Z
        i = rng.integers(0, len(h), size=(n, len(h)))
        return h @ Z, h @ Z + np.einsum("j,ijs->is", h, r[i]) * np.sqrt(len(h) / (len(h) - 3))

    def folds(self, k):
        """Persons in k folds; one sample per animal: one replicate per hour in each fold."""
        if self.unit == "person":
            ids = pd.unique(self.person)
            f = dict(zip(np.random.default_rng([SEED, 1]).permutation(ids), np.arange(len(ids)) % k))
            return np.array([f[p] for p in self.person])
        return self.m.groupby(self.h).cumcount().to_numpy() % k

    def centred(self):
        y = C._centre(self.X.y.to_numpy(float), self.labels)
        return C.Expression(pd.DataFrame(y, index=self.X.y.index, columns=self.X.y.columns), self.X.level, self.X.counts)


def learn(live, k, genes):
    """Daily genes of the living rows `k` that the dish expresses."""
    X = live.centred().rows(k)
    X = C.Expression(X.y.loc[:, X.y.columns.isin(genes)], X.level, X.counts)
    return C.rhythmic_programme(X, live.h[k], name="living")


def compare(live, dish, folds, fixed=None, seed=0):
    """kappa of one living series and one dish. `fixed`: a programme from another source instead of the cross-fit."""
    rng = np.random.default_rng([SEED, 2, seed])
    f = live.folds(folds)
    genes = set(dish.X.level.index) & set(live.X.level.index)
    clock = C.restrict(C.CLOCK, genes)
    W = [C.restrict(fixed, genes)] * folds if fixed is not None else [learn(live, f != j, genes) for j in range(folds)]
    if any(w is None or len(w.genes) < 20 for w in W):
        return dict(note="fewer than 20 daily genes", genes=min((len(w.genes) if w else 0) for w in W))
    # living: clock over everybody; outputs of fold j read with the programme learned without it
    Zl = np.zeros((len(live.h), 2), complex)
    Zl[:, 0] = live.states([clock])[:, 0]
    for j, w in enumerate(W):
        Zl[f == j, 1] = live.states([w])[f == j, 0]
    sets = [C.matched_programmes(C.Expression(dish.X.y.loc[:, dish.X.y.columns.isin(genes)], dish.X.level[dish.X.level.index.isin(genes)], None), w, N_SETS, [SEED, seed, j]) for j, w in enumerate(W)]
    Zd = np.c_[dish.states([clock]), np.mean([dish.states([w, *s]) for w, s in zip(W, sets)], 0)]
    Zm = np.c_[Zl[:, :1], np.zeros((len(live.h), N_SETS), complex)]
    al, bl = live.amplitude(Zl, N_BOOT, rng)
    ad, bd = dish.amplitude(Zd, N_BOOT, rng)
    kap, bk = (ad[1] / al[1]) / (ad[0] / al[0]), (bd[:, 1] / bl[:, 1]) / (bd[:, 0] / bl[:, 0])
    q = lambda v: tuple(np.quantile(np.abs(v), [.025, .975]))                         # noqa: E731
    d = np.angle(bk / kap)
    se = lambda b, a: float(np.sqrt(np.mean(np.abs(b - a) ** 2) / 2))                 # noqa: E731
    cl, ol = bd[:, 0] / bl[:, 0], bd[:, 1] / bl[:, 1]
    e = lambda s, w: gene_power(s, w)                                                 # noqa: E731
    rms = np.sqrt(max(np.mean([e(dish, w) for w in W]), 0) / np.mean([gene_power(live.rows(f == j) if live.unit == "person" else live, w) for j, w in enumerate(W)]))
    rms_clock = np.sqrt(max(e(dish, clock), 0) / gene_power(live, clock))
    return dict(genes=int(np.mean([len(w.genes) for w in W])), clock_snr_living=abs(al[0]) / se(bl[:, 0], al[0]), clock_snr_dish=abs(ad[0]) / se(bd[:, 0], ad[0]), outputs_snr_living=abs(al[1]) / se(bl[:, 1], al[1]),
                outputs_snr_dish=abs(ad[1]) / se(bd[:, 1], ad[1]), clock_left=abs(ad[0] / al[0]), clock_left_lo=q(cl)[0], clock_left_hi=q(cl)[1], outputs_left=abs(ad[1] / al[1]), outputs_left_lo=q(ol)[0],
                outputs_left_hi=q(ol)[1], kappa=abs(kap), kappa_lo=q(bk)[0], kappa_hi=q(bk)[1], se_log=float(np.std(np.log(np.abs(bk)))), leave_h=np.angle(kap) * HOURS,
                leave_lo=(np.angle(kap) + np.quantile(d, .025)) * HOURS, leave_hi=(np.angle(kap) + np.quantile(d, .975)) * HOURS, dish_companion_p=(1 + np.sum(np.abs(ad[2:]) >= abs(ad[1]))) / (1 + N_SETS),
                rms_left=rms, rms_left_clock=rms_clock)


def gene_power(s, w):
    """Mean over genes of the squared daily amplitude relative to the programme's, noise removed: rhythmic at any hour counts."""
    g = [x for x in w.genes if x in s.X.y.columns]
    c = C.cosinor(s.centred().y[g].to_numpy(float), s.h)
    a = np.asarray(C.restrict(w, set(g)).amp)
    return float(np.sum(c.amp**2 - 2 * c.se**2) / np.sum(a**2))


def programmes():
    own, shared = M.human_programmes()
    return own, shared


def check():
    rng = np.random.default_rng(SEED)
    rows = []
    own = programmes()[0]
    for tissue, (lv, _, gt) in PAIRS.items():
        live = Series(lv[0], lv[1], unit=lv[3])
        for r in range(20):
            if lv[3] == "person":
                ids = rng.permutation(pd.unique(live.person))
                k = np.isin(live.person, ids[:4])
            else:                                                                     # 3 animals per hour: two learn and one plays the dish
                k = live.m.assign(u=rng.random(len(live.m))).groupby(live.h).u.rank().to_numpy() == 1
            o = compare(live.rows(~k), live.rows(k), 5 if lv[3] == "person" else 2, None if lv[3] == "person" else own[gt], seed=r)
            rows.append(dict(tissue=tissue, split=r, **{q: o.get(q) for q in ("genes", "clock_left", "outputs_left", "kappa", "kappa_lo", "kappa_hi", "leave_h", "rms_left", "note")}))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "check.csv", index=False)
    g = R.dropna(subset=["kappa"]).groupby("tissue")
    print(g.agg(splits=("kappa", "size"), genes=("genes", "mean"), kappa=("kappa", "median"), kappa_min=("kappa", "min"), kappa_max=("kappa", "max"), leave=("leave_h", "median"), rms=("rms_left", "median")).round(2).to_string())
    print("interval holds 1:", ((R.kappa_lo <= 1) & (R.kappa_hi >= 1)).sum(), "of", R.kappa.notna().sum())


def score():
    own, shared = programmes()
    rows = []
    for i, (tissue, (lv, dishes, gt)) in enumerate(PAIRS.items()):
        live = Series(lv[0], lv[1], unit=lv[3])
        daily = learn(live, np.ones(len(live.h), bool), set(live.X.level.index))
        for j, (name, b, arm, first, unit) in enumerate(dishes):
            dish = Series(b, arm, first, unit)
            here = np.mean([g in dish.X.level.index for g in daily.genes]) if daily else np.nan
            for k, (prog, w) in enumerate((("living, cross-fit", None), ("GTEx, same tissue", own.get(gt)), ("shared", shared))):
                rows.append(dict(tissue=tissue, cells=name, programme=prog, daily_genes_expressed_in_dish=here, **compare(live, dish, lv[2], w, seed=100 * i + 10 * j + k)))
                print(tissue, name, prog, "done", flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "pairs.csv", index=False)
    R["primary"] = (R.programme == "living, cross-fit") | ((R.tissue == "liver") & (R.programme == "GTEx, same tissue"))
    R.to_csv(OUT / "pairs.csv", index=False)
    pooled = []
    for prog, g in [("primary", R[R.primary]), *R.groupby("programme")]:
        g = g[g.kappa.notna()]
        g = g.groupby("tissue").agg(y=("kappa", lambda v: np.log(v).mean()), se=("se_log", "mean"))                  # two sets of myotubes: one value
        m, s, tau, phet, _ = M.random_effects(g.y, g.se)
        pooled.append(dict(programme=prog, tissues=len(g), kappa=np.exp(m), lo=np.exp(m - 1.96 * s), hi=np.exp(m + 1.96 * s), p_below_half=stats.norm.cdf((m - np.log(.5)) / s), p_above_half=stats.norm.sf((m - np.log(.5)) / s), p_het=phet))
    pd.DataFrame(pooled).to_csv(OUT / "pooled.csv", index=False)
    kd = []
    for i, (name, b, ctrl, case, first, tissue) in enumerate(KNOCKDOWN):
        s = Series(b, [ctrl, case], first, "sample")
        lv, _, gt = PAIRS[tissue]
        live = Series(lv[0], lv[1], unit=lv[3])
        w = learn(live, np.ones(len(live.h), bool), set(s.X.level.index))
        for prog, v in (("living", w), ("GTEx, same tissue", own.get(gt)), ("shared", shared)):
            if v is not None:
                kd.append(dict(name=name, programme=prog, **T.compare(s.X, C.CLOCK, v, T.Animals(s.h, (s.m.arm == case).to_numpy()), s.labels, 200, 2000, 2000, seed=(SEED, 9, i))))
    pd.DataFrame(kd).to_csv(OUT / "knockdown.csv", index=False)


def show():
    pd.set_option("display.width", 260, "display.max_columns", 60)
    R = pd.read_csv(OUT / "pairs.csv")
    print(R.drop(columns=["se_log"]).round(2).T.to_string())
    print(pd.read_csv(OUT / "pooled.csv").round(3).to_string(index=False))
    K = pd.read_csv(OUT / "knockdown.csv")
    print(K[["name", "programme", "genes", "clock_snr_control", "clock_snr_case", "outputs_snr_control", "outputs_companion_p", "clock_kept", "clock_lo", "clock_hi", "clock_shift_h", "outputs_kept", "outputs_lo", "outputs_hi", "kappa", "kappa_lo",
             "kappa_hi", "leave_h", "p_change", "p_loss"]].round(2).T.to_string())


if __name__ == "__main__":
    limit_threads(8)
    warnings.filterwarnings("ignore")
    {"check": check, "score": lambda: (score(), show()), "show": show}[sys.argv[1]]()
