"""A595 (registered in paper/docs/registered_experiments.md): when the clock and the body's cues disagree, or the cues are gone, do the genes
that the clock binds stay with it?

Every daily gene has a score s of how far it stays with the local clock: +1 it goes where the clock goes, 0 it is lost or elsewhere, -1 it
goes with the other drive. Experiments: mice with inverted meals (A581: heart, kidney, lung), men after a 12 h shift of behaviour
(GSE106800, muscle), cells in a dish against living tissue (A594). For each transcription factor, s of the tenth of the genes with the
strongest binding at the start site (ChIP-Atlas, mouse, peaks within 1 kb) is compared with the other daily genes, at equal amplitude,
expression level and promoter occupancy (mean rank over all factors). The yardstick is every other factor.

    python a595.py score     # ../output/{factors,tests}.csv
"""
import gzip
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER / "exploratory/A594_cells_and_body/scripts"), str(PAPER / "exploratory/A257_nightshift_muscle/scripts"), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import a594 as D  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output"
TARGETS = DATA / "reference/chipatlas_targets/mm10"
CLOCK_TF = {"BMAL1, CLOCK": ("Arntl", "Clock"), "REV-ERB": ("Nr1d1", "Nr1d2")}
CLOCK_LIKE_TF = {"Arntl", "Clock", "Cry1", "Nr1d1", "Nr1d2", "Rora", "Rorc", "Dbp", "Nfil3", "Bhlhe40", "Bhlhe41"}
CUE_TF = ("Nr3c1", "Creb1", "Crtc2", "Srf", "Hsf1", "Foxo1", "Ppara", "Srebf1", "Atf4")
TOP, MIN_SET = 0.10, 20


def binding():
    """genes x factors: ChIP-Atlas average score (0: no peak)."""
    cols = {}
    for f in sorted(TARGETS.glob("*.tsv.gz")):
        with gzip.open(f, "rt") as h:
            t = pd.read_csv(h, sep="\t", header=0, names=["gene", "score"], usecols=[0, 1])
        t["score"] = pd.to_numeric(t.score, errors="coerce")
        cols[f.name.split(".")[0]] = t.dropna().assign(gene=t.gene.astype(str).str.upper()).groupby("gene").score.max()
    B = pd.DataFrame(cols).fillna(0.0)
    return B.loc[:, (B > 0).sum() >= 200]


# ---- scores per gene ----------------------------------------------------------------------------------------------------------------
def meals():
    t = pd.read_csv(PAPER / "exploratory/A580_outputs_calibration/output/conflict_genes.csv.gz")
    names = {("xin", "heart"): "inverted meals, heart", ("xin", "kidney"): "inverted meals, kidney", ("manella", "Lung"): "inverted meals, lung", ("xin", "liver"): "inverted meals, liver", ("xin", "VAT"): "inverted meals, visceral fat"}
    return {v: t[(t.source == k[0]) & (t.tissue == k[1])].set_index("gene")[["s", "amp", "level", "hour"]] for k, v in names.items()}


def nightshift():
    """Evening minus morning difference of each gene after the 12 h shift of behaviour, over the difference expected from its rhythm in
    other living men (GSE108539): +1 it kept its old hours, -1 it went with behaviour."""
    from compute_a257 import load
    smp, y = load()
    live = D.Series("muscle_gse108539", "hourly-feeding routine")
    c = C.cosinor(live.centred().y.to_numpy(float), live.h).assign(gene=live.X.y.columns, level=live.X.level.to_numpy()).set_index("gene")
    c = c[stats.false_discovery_control(c.p.to_numpy(), method="bh") <= .05]
    c = c[c.index.isin(y.columns)]
    diff = {}
    for (man, cond), g in smp.groupby(["subjectid", "cond"]):
        if set(g.pm) == {0, 1}:
            pm, am = (y.loc[g.gsm[g.pm == v].iloc[0], c.index] for v in (1, 0))
            diff[(man, cond)] = pm - am
    mean = lambda cond: pd.DataFrame({k[0]: v for k, v in diff.items() if k[1] == cond}).mean(axis=1)      # noqa: E731
    expected = c.amp * (np.cos((19 - c.hour) * C.W24) - np.cos((7 - c.hour) * C.W24))
    out = pd.DataFrame(dict(s=mean("mis") / expected, amp=expected.abs(), level=c.level, hour=c.hour, s_aligned=mean("ctl") / expected))
    return out[expected.abs() > 0.05]


def dish(tissue, i):
    """Rhythm left in the dish at the gene's living place against the clock, over its rhythm in the living tissue."""
    lv, dishes, _ = D.PAIRS[tissue]
    name, b, arm, first, unit = dishes[i]
    live, cells = D.Series(lv[0], lv[1], unit=lv[3]), D.Series(b, arm, first, unit)
    clock = C.restrict(C.CLOCK, set(live.X.level.index) & set(cells.X.level.index))
    rng = np.random.default_rng(0)
    phi = -np.angle(cells.amplitude(cells.states([clock]), 2, rng)[0][0] / live.amplitude(live.states([clock]), 2, rng)[0][0])     # a later clock turns the state by a negative angle, the peak of a gene by a positive one (corrected 2026-12-24)
    a = C.cosinor(live.centred().y.to_numpy(float), live.h).assign(gene=live.X.y.columns, level=live.X.level.to_numpy()).set_index("gene")
    a = a[stats.false_discovery_control(a.p.to_numpy(), method="bh") <= .05]
    d = C.cosinor(cells.centred().y.to_numpy(float), cells.h).assign(gene=cells.X.y.columns).set_index("gene")
    g = a.index.intersection(d.index)
    a, z = a.loc[g], (d.re + 1j * d.im).loc[g]
    return pd.DataFrame(dict(s=(z * np.conj(a.re + 1j * a.im) * np.exp(-1j * phi)).to_numpy().real / a.amp.to_numpy() ** 2, amp=a.amp, level=a.level, hour=a.hour))


# ---- one regression per factor --------------------------------------------------------------------------------------------------------
def factors(t, B, hour=False):
    """Difference of s between the tenth of the genes most bound by each factor and the other daily genes: weighted least squares
    (weights: amplitude squared, capped at its 90th percentile), robust standard errors."""
    t = t[~t.index.isin(C.EXCLUDED | set(CLOCK_GENES)) & ~t.index.duplicated()]
    t = t[t.index.isin(B.index) & np.isfinite(t.s)]
    b = B.loc[t.index]
    r = b.rank(pct=True)
    z = lambda v: ((v - v.mean()) / v.std()).to_numpy()                                # noqa: E731
    occ = z(r.drop(columns=[c for c in r if c in CLOCK_LIKE_TF]).mean(axis=1))
    X = [np.ones(len(t)), z(np.log(t.amp)), z(t.level), z(t.level) ** 2, occ, occ**2]
    if hour:
        X += [np.cos(t.hour * C.W24), np.sin(t.hour * C.W24)]
    w = np.minimum(t.amp**2, (t.amp**2).quantile(.9)).to_numpy()
    X, y = np.array(X).T, t.s.to_numpy(float)
    lim = np.quantile(np.abs(y), .99)
    y = np.clip(y, -lim, lim)
    score = {**{k: r[k].where(b[k] > 0, 0) for k in b}, **{k: r[[f for f in v if f in r]].mean(axis=1).where((b[[f for f in v if f in b]] > 0).any(axis=1), 0) for k, v in CLOCK_TF.items()}}
    rows = []
    for k, v in score.items():
        q = v.to_numpy()
        on = (q > 0) & (q >= np.sort(q)[-int(TOP * len(q))])
        if on.sum() < MIN_SET:
            continue
        M = np.c_[on.astype(float), X]
        A = np.linalg.inv((M * w[:, None]).T @ M)
        beta = A @ (M * w[:, None]).T @ y
        e = (y - M @ beta) * w
        V = A @ ((M * e[:, None] ** 2).T @ M) @ A
        rows.append(dict(factor=k, genes=int(on.sum()), beta=beta[0], se=np.sqrt(V[0, 0]), mean_bound=np.average(y[on], weights=w[on]), mean_other=np.average(y[~on], weights=w[~on])))
    return pd.DataFrame(rows).assign(daily_genes=len(t))


def combine(F, names):
    """Inverse-variance mean over experiments; empirical place among the factors that are not clock factors."""
    g = F[F.experiment.isin(names)].groupby("factor")
    R = g.apply(lambda d: pd.Series(dict(experiments=len(d), beta=np.sum(d.beta / d.se**2) / np.sum(1 / d.se**2), se=np.sum(1 / d.se**2) ** -.5)), include_groups=False)
    R = R[R.experiments == len(names)]
    bg = R[~R.index.isin(CLOCK_LIKE_TF | set(CLOCK_TF))].beta.to_numpy()
    R["z"] = R.beta / R.se
    R["place"] = [(bg < b).mean() for b in R.beta]
    R["p_among_factors"] = [(1 + (bg >= b).sum()) / (1 + len(bg)) for b in R.beta]
    return R.sort_values("z", ascending=False), len(bg)


GROUPS = {"mice, inverted meals (heart, kidney, lung)": ("inverted meals, heart", "inverted meals, kidney", "inverted meals, lung"),
          "people (night shift, cells in a dish)": ("night shift, muscle", "dish, myotubes (7)", "dish, myotubes (2)", "dish, fibroblasts")}


def score():
    warnings.filterwarnings("ignore")
    B = binding()
    print(B.shape[1], "factors,", len(B), "genes")
    T = {**meals(), "night shift, muscle": nightshift(), "dish, myotubes (7)": dish("muscle", 0), "dish, myotubes (2)": dish("muscle", 1), "dish, fibroblasts": dish("skin", 0)}
    F = pd.concat([factors(t, B, hour=h).assign(experiment=k, hour_adjusted=h) for k, t in T.items() for h in (False, True)])
    F.to_csv(OUT / "factors.csv", index=False)
    rows = []
    pd.set_option("display.width", 220, "display.max_rows", 200)
    for h in (False, True):
        for name, ex in GROUPS.items():
            R, n = combine(F[F.hour_adjusted == h], ex)
            R.assign(group=name, hour_adjusted=h).to_csv(OUT / f"combined_{'mice' if name.startswith('mice') else 'people'}{'_hour' if h else ''}.csv")
            for k in (*CLOCK_TF, *sorted(CLOCK_LIKE_TF), *CUE_TF):
                if k in R.index:
                    rows.append(dict(group=name, hour_adjusted=h, kind="clock" if k in CLOCK_LIKE_TF or k in CLOCK_TF else "cue", factor=k, background=n, **R.loc[k].to_dict()))
            if not h:
                print("\n", name, "| highest and lowest factors"); print(R.round(3).head(12).to_string()); print(R.round(3).tail(12).to_string())
    Q = pd.DataFrame(rows)
    Q.to_csv(OUT / "tests.csv", index=False)
    print(Q[["group", "hour_adjusted", "kind", "factor", "beta", "se", "z", "place", "p_among_factors"]].round(3).to_string(index=False))
    print(F[F.factor.isin(CLOCK_TF) & ~F.hour_adjusted].round(3).to_string(index=False))


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    score()
