"""A617 (registered in paper/docs/registered_experiments.md): the skin's own daily programme in psoriasis plaques that clear and in plaques that stay
inflamed over the same weeks of a trial.

    python a617.py series                      # ../output/series.csv: biopsies and how far plaques clear by their own genes (blind to the clock)
    python power617.py                         # power first
    python a617.py companions [--jobs 6]       # ../output/companions.csv: the other programmes of A615 through the same reading
    python a617.py score                       # ../output/{tests,arms,ratios,per_series}.csv
Aggregates only."""
import argparse
import multiprocessing as mp
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A615_disease_programmes/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a615 as D  # noqa: E402
import atlas as T  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

sys.path.append(str(EXP / "A601_skin_treatment/scripts"))
import trials as R  # noqa: E402

A, K, ROOT = D.A, D.K, D.ROOT
OUT, SEED, N = HERE.parents[1] / "output", 617, 2000
PSORT = "c617_emtab14509"
VISIT = {"tx_skin_gse117468": "week 12", "tx_skin_gse201827": "week 12", "tx_skin_gse252029": "week 24", "tx_skin_gse268958": "week 12", "tx_skin_gse53552": "day 43", "tx_skin_gse85034": "week 16", PSORT: "week 12"}
READ = {"tx_skin_gse117468", "tx_skin_gse201827", "tx_skin_gse252029", "c601_gse171012", "c601_gse106992", "tx_skin_gse53552"}      # their biopsies before treatment were read in A615 (the last two as GSE30999 and GSE41662)
PLAQUE = ["S100A7", "S100A8", "S100A9", "S100A12", "DEFB4A", "KRT16", "PI3", "SERPINB4", "IL36G", "SPRR2A"]
CLEARED, LEAST, SMALLEST = .5, 5, 3                                                    # plaque left; pairs per contrast; patients per outcome in a trial
ARMS = ("cleared, after", "cleared, before", "still inflamed, after", "still inflamed, before")
PARTS = ("common", "own")
_Z = {}


# ---- the biopsies ------------------------------------------------------------------------------------------------------------------------------


def plaque_left(bundle, m):
    """Plaque left in a biopsy by ten plaque genes: 0 = median uninvolved (none: healthy) skin before treatment, 1 = median plaque before treatment."""
    import json
    x, kind = pd.read_parquet(ROOT / bundle / "expr.parquet"), json.loads((ROOT / bundle / "bundle.json").read_text())["kind"]
    x = x.loc[:, ~x.columns.duplicated()]
    x.index = x.index.astype(str)
    x = x.loc[m["sample"].astype(str)]
    g = [v for v in PLAQUE if v in x]
    y = x[g] if kind == "log2" else np.log2(1e6 * x[g].div(x.sum(axis=1), axis=0) + 1) if kind == "counts" else np.log2(x[g] + 1)
    s, first = y.mean(axis=1).to_numpy(), m.timepoint.isin(["baseline", "m0"]).to_numpy()
    zero = first & (m.tissue == "skin uninvolved").to_numpy()
    zero = zero if zero.any() else (m.tissue == "skin healthy").to_numpy()
    if not zero.any():
        return np.full(len(m), np.nan)
    a, b = np.median(s[zero]), np.median(s[first & (m.tissue == "skin lesional").to_numpy()])
    return (s - a) / (b - a)


@dataclass
class Series:
    """One trial (PSORT: its two sets apart), one row per patient: samples of plaque and uninvolved skin before and after, plaque left after."""
    name: str
    bundle: str
    week: str
    t: pd.DataFrame

    @property
    def new(self):
        return self.bundle not in READ

    def pairs(self, case, control, what, keep=None):
        """Two biopsies of one patient as a contrast of A615. case, control: columns of `t`."""
        t = self.t if keep is None else self.t[keep]
        t = t[[case, control]].dropna()
        a, b = set(t[case]), set(t[control])
        return dict(name=f"{self.name}: {what}", cls="psoriasis", bundle=self.bundle, tissue=None, strata=None, design="pairs", times=True, gtex=K.SKIN, organ="skin", pool=True, source="same",
                    case=lambda m: m["sample"].isin(a).to_numpy(), control=lambda m: m["sample"].isin(b).to_numpy()) if len(t) >= LEAST else None


def series():
    """Every psoriasis trial with plaques before and four weeks or more into treatment, and PSORT."""
    out = []
    bundles = list(VISIT) + sorted(f.parent.name for f in ROOT.glob("c601_*/bundle.json") if '"cls": "psoriasis"' in f.read_text())
    for b in bundles:
        m = R.meta(b)
        if b in VISIT:
            after, week = (m.timepoint == VISIT[b]).to_numpy(), VISIT[b]
        else:
            w, late = R.visit(m)
            if not late:
                continue
            after, week = np.isclose(pd.to_numeric(m.week, errors="coerce"), w), f"week {w:g}"
        for name, k in ((f"PSORT, {s}", (m.batch == s).to_numpy()) for s in ("discovery", "replication")) if b == PSORT else (("GSE" + b.split("gse")[1], np.ones(len(m), bool)),):
            v = m[k].assign(left=plaque_left(b, m[k]), when=np.where(m[k].timepoint.isin(["baseline", "m0"]), "before", np.where(after[k], "after", "other")))
            cols = {}
            for tissue, short in (("skin lesional", "plaque"), ("skin uninvolved", "uninvolved")):
                for when in ("before", "after"):
                    s = v[(v.tissue == tissue) & (v.when == when)].drop_duplicates("person").set_index("person")
                    cols[f"{short}_{when}"] = s["sample"]
                    if short == "plaque":
                        cols[f"left_{when}"] = s.left
            if b == PSORT:
                s = v[(v.tissue == "skin lesional") & (v.week == 1)].drop_duplicates("person").set_index("person")
                cols["plaque_week1"] = s["sample"]
            t = pd.DataFrame(cols)
            t["outcome"] = np.where(t.left_after.isna() | t.plaque_before.isna(), "", np.where(t.left_after < CLEARED, "cleared", "still inflamed"))
            t["uninvolved"] = t.uninvolved_after.where(t.uninvolved_after.notna(), t.uninvolved_before)      # of the same visit if there is one
            out.append(Series(name, b, week, t))
    return out


def table(S):
    rows = []
    for s in S:
        t, o = s.t, s.t.outcome
        rows.append(dict(series=s.name, visit=s.week, before_read_in_A615=not s.new, plaque_and_uninvolved_before=int(t[["plaque_before", "uninvolved_before"]].notna().all(axis=1).sum()), plaque_before_and_after=int(t[["plaque_before", "plaque_after"]].notna().all(axis=1).sum()),
                         cleared=int((o == "cleared").sum()), still_inflamed=int((o == "still inflamed").sum()), in_between=int(t.left_after[o != ""].between(.3, .7).sum()), uninvolved_after=int((t.uninvolved_after.notna() & (o != "")).sum())))
    return pd.DataFrame(rows)


# ---- readings ----------------------------------------------------------------------------------------------------------------------------------


def cohort(c, genes):
    """Contrast -> cohort of A615, cleaned; None: too few pairs or clock genes."""
    h = None if c is None else D.cohort(c)
    return None if h is None else h.clean(genes)


def by_outcome(s, genes):
    """Plaques after against before, both outcomes in one context: an intercept for every visit and outcome (the rest as in A615)."""
    n = s.t.outcome.value_counts()
    keep = s.t.outcome.isin([o for o in ("cleared", "still inflamed") if n.get(o, 0) >= SMALLEST])
    c = s.pairs("plaque_after", "plaque_before", "after / before", keep)
    h = None if c is None else D.cohort(c)
    if h is None:
        return None
    h.stratum = s.t.outcome.eq("still inflamed").reindex(h.tissue.person).to_numpy(int)
    h.tissue.design = np.c_[np.eye(4)[2 * h.stratum + h.case][:, 1:], h.tissue.design[:, 1:]]
    return h.clean(genes)


def masks(case, stratum):
    """Samples of the four arms, in the order of ARMS."""
    return np.stack([case & (stratum == 0), ~case & (stratum == 0), case & (stratum == 1), ~case & (stratum == 1)]).astype(float)


def draws(h, n, seed):
    """Weights and membership, 4 arms x draws x samples: as observed; n times patients resampled within outcome; n times visits exchanged within patients;
    n times outcomes exchanged between patients."""
    rng, u = np.random.default_rng([SEED, *seed]), h.unit
    k, group = u.max() + 1, np.array([h.stratum[h.unit == i][0] for i in range(h.unit.max() + 1)])
    W = np.zeros((n, k))
    for g in np.unique(group):
        i = np.flatnonzero(group == g)
        W[:, i] = rng.multinomial(len(i), np.ones(len(i)) / len(i), size=n)
    first = masks(h.case, h.stratum)[:, None]
    visits = masks(h.case ^ (rng.random((n, k)) < .5)[:, u], h.stratum)
    outcomes = masks(np.broadcast_to(h.case, (n, len(u))), rng.permuted(np.tile(group, (n, 1)), axis=1)[:, u])
    return np.concatenate([first, first * W[:, u], visits, outcomes], 1), np.concatenate([first, np.broadcast_to(first, (4, n, len(u))), visits, outcomes], 1)


def terms(h, c, Y, U, M):
    """Equations of every arm for (k_common, k_own) of all arms: `a615.arm_equations` for any number of arms, before the arms are weighted.
    arms x draws x 4 arms x 4 arms; arms x draws x 4 arms; what each arm tells: arms x draws."""
    r = L.Reading(c, Y, h.organ)
    ref, scale, H2 = r.reference()[0], r.scale[:2], (c.basis @ c.basis.T) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        mom = [tuple(np.nan_to_num(v) for v in r.moments(u)) for u in U]                          # an arm that a trial does not have: 0
    mean = [S / np.maximum(u @ c.q, 1e-9)[:, None, None] for (_, S, _), u in zip(mom, U)]                # covariance of the true state per sample
    from_ = [m @ H2 for m in M]
    N_, b, info = [], [], []
    for a, (P, S, size) in enumerate(mom):
        leak = [np.sum(U[a] * from_[o], 1)[:, None, None] * mean[o] for o in range(len(U))]           # state of the other arms, let in by the common design and axes
        S = S - sum(v for o, v in enumerate(leak) if o != a)
        X_ = np.concatenate([r.regressors(S if o == a else v, ref) for o, v in enumerate(leak)], 1)
        size = np.maximum(size, 1e-9)
        N_.append(np.einsum("diqx,djqx,q->dij", X_, X_, scale) / size[:, None, None])
        b.append(np.einsum("diqx,dqx,q->di", X_, P[:, :2].reshape(len(P), 2, 4), scale) / size[:, None])
        info.append(np.einsum("diqx,diqx,q->d", X_[:, 4 * a:4 * a + 4], X_[:, 4 * a:4 * a + 4], scale) / size)
    return np.stack(N_), np.stack(b), np.stack(info)


PAIRS, ALL = ((0, 1), (2, 3)), ((0, 1, 2, 3),)


def solve(E, sets):
    """Pooled k: draws x arms x (common, own), at the yardstick's hour. The arms of a set count the same within every trial (half the harmonic mean of
    what they tell, as in A615), so that a trial without one of them adds nothing to a comparison between them."""
    A_ = v = 0
    for N_, b, info in E:
        for s in sets:
            w = 1 / np.maximum(info[list(s)], 1e-12)
            for a, f in zip(s, w / w.sum(0)):
                A_, v = A_ + f[:, None, None] * N_[a], v + f[:, None] * b[a]
    A_ = A_ + 1e-9 * np.trace(A_, axis1=1, axis2=2)[:, None, None] * np.eye(A_.shape[1])
    x = np.linalg.solve(A_, v[..., None])[..., 0]
    return x.reshape(len(x), -1, 4)[..., [0, 2]]


def change(E):
    """draws x (common, own): after minus before in cleared plaques; the same minus that of plaques still inflamed."""
    p, q = solve(E, PAIRS), solve(E, ALL)
    return p[:, 0] - p[:, 1], q[:, 0] - q[:, 1] - q[:, 2] + q[:, 3], p


def split(v, n, null):
    """Row 0 with n resampled rows; the rows of a null (0: visits exchanged, 1: outcomes exchanged)."""
    return v[:n + 1], v[1 + n * (1 + null):1 + n * (2 + null)]


def rise(E, n):
    """Tests of H617.2 and H617.3 and what every arm keeps. Intervals: patients resampled; p: one-sided."""
    d2, d3, k = change(E)
    out = dict(series=len(E))
    for name, d, null in (("rise", d2, 0), ("rise_over_inflamed", d3, 1)):
        x, z = split(d, n, null)
        lo, hi = L.interval(x)
        for j, part in enumerate(PARTS):
            out |= {f"{part}_{name}": x[0, j], f"{part}_{name}_lo": lo[j], f"{part}_{name}_hi": hi[j], f"{part}_{name}_se": x[1:, j].std(), f"{part}_{name}_p": (1 + np.sum(z[:, j] >= x[0, j])) / (n + 1)}
    lo, hi = L.interval(k[:n + 1])
    for a, arm in enumerate(ARMS):
        for j, part in enumerate(PARTS):
            out |= {f"{arm}: {part}": k[0, a, j], f"{arm}: {part}_lo": lo[a, j], f"{arm}: {part}_hi": hi[a, j]}
    return out


def ratio(E, n):
    """Case / control of A615 (`result`) with what both arms keep and their intervals."""
    out = D.result(E, n)
    for arm, k in zip(("case", "control"), D.pooled(E)):
        lo, hi = L.interval(k[:n + 1])
        for j, part in enumerate(PARTS):
            out |= {f"{arm}_{part}_lo": lo[j], f"{arm}_{part}_hi": hi[j], f"{arm}_{part}_se": k[1:n + 1, j].std()}
    r = D.log_ratios(D.pooled(E))[1:n + 1]
    return out | {f"{p}_se": r[:, j].std() for j, p in enumerate(PARTS)}


def readable(c, h):
    return c.reliability >= D.MIN_REL and D.readable(c, h)


CONTRASTS = {                                                                          # case, control, patients, trials
    "plaque / uninvolved before treatment, new series": ("plaque_before", "uninvolved_before", None, lambda s: s.new),
    "plaque / uninvolved before treatment, all trials": ("plaque_before", "uninvolved_before", None, lambda s: True),
    "plaque / uninvolved before treatment, PSORT": ("plaque_before", "uninvolved_before", None, lambda s: s.bundle == PSORT),
    "cleared / uninvolved": ("plaque_after", "uninvolved", "cleared", lambda s: True),
    "still inflamed / uninvolved": ("plaque_after", "uninvolved", "still inflamed", lambda s: True),
    "uninvolved after / before": ("uninvolved_after", "uninvolved_before", None, lambda s: True),
    "plaque week 1 / before, PSORT": ("plaque_week1", "plaque_before", None, lambda s: s.bundle == PSORT),
}
FIRST = next(iter(CONTRASTS))


def prepare():
    """Healthy organs, genes (the plaque genes left out) and every cohort: the four arms per trial, the pairs of every contrast."""
    warnings.filterwarnings("ignore")
    Z = T.load(groups=(), elsewhere=False)
    genes, S = [g for g in Z["genes"] if g not in PLAQUE], series()
    four = [(s, by_outcome(s, genes)) for s in S if s.t.outcome.ne("").any()]
    two = {name: [(s, cohort(s.pairs(a, b, name, None if o is None else s.t.outcome == o), genes)) for s in S if where(s) and a in s.t] for name, (a, b, o, where) in CONTRASTS.items()}
    _Z.update(meta=Z["meta"], genes=genes, offset=Z["offset"]["skin"], organs=Z["organs"], sudden=[T.with_(t, states=t.states[:1]) for t in Z["sudden"]], four=[(s, h) for s, h in four if h is not None],
              two={k: [(s, h) for s, h in v if h is not None] for k, v in two.items()})
    D.log(len(S), "series;", sum(len(set(h.unit)) for _, h in _Z["four"]), "patients before and after")
    return _Z


def read(Y, wave, offset, n, seed, contrasts=tuple(CONTRASTS), dry=False):
    """Equations of all cohorts for the state of one gene set: (series, four arms), {contrast: (series, equations of A615)}. dry: states exchanged
    between the biopsies of an arm, to test the code without a real value."""
    enough = lambda h: len(C.restrict(wave, set(h.context.genes)).genes) >= D.MIN_CLOCK      # noqa: E731
    four, two = [], {}

    def exchanged(c, h):
        rng, arm, i = np.random.default_rng([SEED, 99]), 2 * h.stratum + h.case, np.arange(len(h.case))
        for a in np.unique(arm):
            i[arm == a] = rng.permutation(i[arm == a])
        c.h = [c.project(c.h[0][i])]
        return c
    for i, (s, h) in enumerate(_Z["four"]):
        if enough(h) and readable(c := D.read_clock(h, wave, offset), h):
            four.append((s, terms(h, exchanged(c, h) if dry else c, Y, *draws(h, n, [seed, 0, i]))))
    for j, name in enumerate(contrasts):
        two[name] = []
        for i, (s, h) in enumerate(_Z["two"][name]):
            if enough(h) and readable(c := D.read_clock(h, wave, offset), h):
                two[name].append((s, D.terms(h, exchanged(c, h) if dry else c, Y, *D.draws(h, n, [SEED, seed, 1 + j, i]))))
    return four, two


# ---- other programmes ----------------------------------------------------------------------------------------------------------------------------


def companion(i, n=200):
    """One programme of A615 read in the organ itself, as there: yardstick, trials, the three statistics."""
    limit_threads(2)
    warnings.filterwarnings("ignore")
    wave = _Z["waves"][i]
    Y = D.own_yardstick(_Z["healthy"], wave, _Z["genes"], i)
    row = dict(companion=i, name=wave.name, readable=False)
    if Y is None or "skin" not in Y.organs:
        return row
    four, two = read(Y, wave, 0.0, n, 1000 + i, (FIRST,))
    D.log("companion", i, wave.name, len(four), len(two[FIRST]), "series")
    if len(four) < 6 or len(two[FIRST]) < 4:
        return row
    a, b = ratio([e for _, e in two[FIRST]], n), rise([e for _, e in four], n)
    return row | dict(readable=True, series_first=len(two[FIRST]), series=len(four), **{k: a[k] for p in PARTS for k in (f"control_{p}", f"control_{p}_se")}, **{f"loss_{p}": np.log(a[p]) for p in PARTS}, **{f"loss_{p}_se": a[f"{p}_se"] for p in PARTS},
                      **{f"{p}_{k}": b[f"{p}_{k}"] for p in PARTS for k in ("rise", "rise_se", "rise_over_inflamed", "rise_over_inflamed_se")})


def companions(jobs):
    Z = prepare()
    Z["healthy"], Z["waves"], Q = D.healthy(Z["sudden"], Z["genes"]), D.companions(Z["sudden"], Z["genes"]), []
    with mp.get_context("fork").Pool(jobs, maxtasksperchild=6) as pool:
        for x in pool.imap_unordered(companion, range(len(Z["waves"]))):               # saved after every companion
            Q.append(x)
            pd.DataFrame(Q).to_csv(OUT / "companions.csv", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["series", "companions", "score"])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--dry", action="store_true", help="score: exchanged states, few draws, output/dry")
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    limit_threads(8)
    if a.stage == "series":
        t = table(series())
        t.to_csv(OUT / "series.csv", index=False)
        pd.set_option("display.width", 220)
        print(t.to_string(index=False), "\n", t.sum(numeric_only=True).to_string())
    elif a.stage == "companions":
        companions(a.jobs)
    else:
        import score617
        score617.score(200 if a.dry else N, a.dry)


if __name__ == "__main__":
    main()
