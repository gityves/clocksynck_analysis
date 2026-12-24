"""A599 (registered in paper/docs/registered_experiments.md): do a tissue's own outputs lose their link to the clock in disease within
single cell types, where no change of cell mix can produce it?

Donor x cell type pseudobulks of single-cell collections (the tables of A479). In each cell type the clock state x and the output state y
are read from the same cells; genes are centred within study, assay and arm. Moments are summed over cell types and collections, each arm on
its own, with the donor as the unit (`ungated.py`, A582, does the same over bulk cohorts):

    gain(arm) = sum_ck w_ck E_arm[y x*] / sum_ck w_ck S_x,arm            c: collection, k: cell type

    python a599.py check               # controls only: are the outputs readable? ../output/check.csv
    python a599.py score [--jobs 6]    # cases against controls: ../output/{pooled,cell_types}.csv
"""
import argparse
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER / "exploratory/A582_disease_outputs/scripts"), str(PAPER / "exploratory/A479_disease_scan/scripts"), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a582 as A  # noqa: E402
import scan  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
# design of A479: (disease class, organ whose own programme is read)
DESIGNS = {"heart_dcm": ("dilated cardiomyopathy", "Heart - Left Ventricle"), "heart_myocarditis": ("myocarditis", "Heart - Left Ventricle"),
           "masld_d2": ("fatty liver", "Liver"), "lung_hlca_fibrotic": ("lung fibrosis", "Lung"), "lung_natri_ild": ("lung fibrosis", "Lung"),
           "taurus_groups": ("inflamed gut", "Colon - Transverse"), "crohn_inflamed": ("inflamed gut", None), "ckd_kpmp": ("kidney disease", None)}
MIN_CELLS, MIN_DEPTH, MIN_DONORS, MIN_GENES, MIN_CLOCK = 50, 2e5, 8, 20, 10
SEED, N_SETS, N = 599, 200, 1000
_P: dict = {}


def tables(name):
    """One table per cell type: counts, donor, arm, labels (stratum x arm)."""
    kw = scan.DESIGNS[name]()
    t, d = kw["data"], kw["donors"]
    g = d[kw["groups"]]
    person = d[kw["person"]].astype(str) if kw.get("person") else pd.Series(d.index.astype(str), index=d.index)
    genes = [c for c in t.columns if c not in ("donor", "compartment", "stratum", "n_cells", "depth") and pd.api.types.is_numeric_dtype(t[c])]
    t = t[(t.n_cells >= MIN_CELLS) & (t.depth >= MIN_DEPTH)]
    for k, q in t.groupby("compartment"):
        case = (q.donor.map(g) == kw["levels"][1]).to_numpy()
        st = q.stratum.astype(str).to_numpy() if "stratum" in q else np.full(len(q), "all")
        n = pd.crosstab(st, case).reindex(columns=[False, True], fill_value=0)
        ok = np.isin(st, n.index[n.min(axis=1) >= 3])                                 # strata with both arms
        q, case, st = q[ok], case[ok], st[ok]
        if min(case.sum(), (~case).sum()) >= MIN_DONORS:
            yield k, q[genes].astype(np.float32), q.depth.to_numpy(float), q.donor.astype(str).to_numpy(), q.donor.map(person).to_numpy(), case, st


def terms(task):
    """States of every cell type of one collection for one programme: clock x, its shared variance q, outputs y (programme, companions)."""
    name, prog, axes = task
    limit_threads(1)
    warnings.filterwarnings("ignore")
    cls, organ = DESIGNS[name]
    w0 = _P["shared"] if prog == "shared" else _P["tissue"].get(organ)
    out = []
    if w0 is None:
        return out
    for j, (k, x, depth, donor, person, case, st) in enumerate(tables(name)):
        X = C.Expression.from_counts(x, depth, min_cpm=5)
        clock, w = C.restrict(C.CLOCK, set(X.counts.index[X.counts >= 3])), C.restrict(w0, X.level.index)
        if len(w.genes) < MIN_GENES or len(clock.genes) < MIN_CLOCK:
            continue
        labels = np.array([f"{a}|{b}" for a, b in zip(case, st)])
        Y = X.without_axes(min(axes, len(case) // 8), exclude=w.genes, labels=labels)
        sets = [w, *C.matched_programmes(X, w, N_SETS, [SEED, sorted(DESIGNS).index(name), j])]
        z, q = C._set_terms(Y, clock, labels)
        y = np.array([C._set_terms(Y, v, labels)[0] for v in sets]).T
        out.append(dict(design=name, cls=cls, cell=k, programme=prog, axes=axes, genes=len(w.genes), clock_genes=len(clock.genes), donor=donor, person=person, case=case, stratum=st, x=z, q=q, y=y))
    return through_other_cells(out)


def through_other_cells(R):
    """For each cell type the clock state of the donor's other cell types (mean over those read, weights: shared clock variance over
    total): the instrument h. p = y h*, d = Re x h*: outputs per unit of the cell type's own clock, read without the cell type's own library."""
    if len(R) < 2:
        return []
    rel = [max(r["q"].mean() / np.mean(np.abs(r["x"]) ** 2), 0.0) for r in R]
    for i, r in enumerate(R):
        num, den = np.zeros(len(r["donor"]), complex), np.zeros(len(r["donor"]))
        for j, o in enumerate(R):
            if j != i:
                k = pd.Series(np.arange(len(o["donor"])), index=o["donor"]).reindex(r["donor"]).to_numpy()
                ok = np.isfinite(k)
                num[ok] += rel[j] * o["x"][k[ok].astype(int)]
                den[ok] += rel[j]
        h = np.where(den > 0, num / np.maximum(den, 1e-9), 0)
        r.update(p=r["y"] * np.conj(h)[:, None], d=(r["x"] * np.conj(h)).real, p_own=r["y"] * np.conj(r["x"])[:, None], d_own=r["q"])
    return R


def pooled(R, rng, own=False):
    """Pooled gain per arm (True: cases) of one collection: estimate (programme, companions), donors resampled, labels exchanged."""
    P, D = ("p_own", "d_own") if own else ("p", "d")
    who = pd.concat([pd.DataFrame(dict(donor=r["donor"], person=r["person"], case=r["case"], stratum=r["stratum"])) for r in R]).drop_duplicates("donor").reset_index(drop=True)
    at = pd.Series(np.arange(len(who)), index=who.donor)
    case, persons = who.case.to_numpy(), pd.factorize(who.person)[0]
    paired = who.groupby("person").case.nunique().max() == 2
    if paired:                                                                        # patients give biopsies to both arms: drawn whole, labels exchanged within
        W = rng.multinomial(persons.max() + 1, np.ones(persons.max() + 1) / (persons.max() + 1), size=N)[:, persons].astype(float)
        groups = [np.flatnonzero(persons == v) for v in np.unique(persons)]
    else:
        W = np.zeros((N, len(who)))
        for _, i in who.groupby(["case", "stratum"]).groups.items():
            W[:, i] = rng.multinomial(len(i), np.ones(len(i)) / len(i), size=N)
        groups = [np.asarray(i) for i in who.groupby("stratum").groups.values()]
    L = np.tile(case, (N, 1))
    for i in groups:
        L[:, i] = rng.permuted(L[:, i], axis=1)
    out = {k: {a: [0, 0] for a in (True, False)} for k in ("est", "boot", "null")}
    for r in R:
        i, k = at[r["donor"]].to_numpy(), 1 / (1 / r["case"].sum() + 1 / (~r["case"]).sum()) / max(r["d"].mean(), 1e-9)
        for a in (True, False):
            for name, V, cols in (("est", (r["case"] == a).astype(float)[None], slice(None)), ("boot", W[:, i] * (r["case"] == a), [0]), ("null", (L[:, i] == a).astype(float), [0])):
                V = V / np.maximum(V.sum(1, keepdims=True), 1e-9)
                out[name][a][0] = out[name][a][0] + k * (V @ r[P][:, cols].real)
                out[name][a][1] = out[name][a][1] + k * (V @ r[D])
    g = {k: {a: v[a][0] / v[a][1][:, None] for a in v} for k, v in out.items()}
    return dict(est={a: g["est"][a][0] for a in g["est"]}, boot={a: g["boot"][a][:, 0] for a in g["boot"]}, null={a: g["null"][a][:, 0] for a in g["null"]}, n_case=int(case.sum()), n_control=int((~case).sum()))


def load(axes, jobs):
    tasks = [(n, p, axes) for n in DESIGNS for p in ("shared", "tissue")]
    with Pool(jobs) as pl:
        return {t[:2]: r for t, r in zip(tasks, pl.map(terms, tasks, chunksize=1)) if r}


def check(jobs):
    """Before the comparison: gains of the controls and the precision of a difference (SD with exchanged labels). Nothing about the cases."""
    rows = []
    for axes in (0, 10):
        for (n, p), R in load(axes, jobs).items():
            for own in (False, True):
                g = pooled(R, np.random.default_rng([SEED, 1]), own)
                e, b, null = g["est"][False], g["boot"][False], g["null"][True] - g["null"][False]
                rows.append(dict(axes=axes, design=n, programme=p, through="own clock" if own else "other cells", cell_types=len(R), n_case=g["n_case"], n_control=g["n_control"], genes=int(np.median([r["genes"] for r in R])),
                                 gain_control=e[0], lo=np.quantile(b, .025), hi=np.quantile(b, .975), companion_q95=np.quantile(e[1:], .95), null_sd=np.subtract(*np.quantile(null, [.84, .16])) / 2))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "check.csv", index=False)
    pd.set_option("display.width", 220)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("check", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    _P.update(A.programmes())
    if a.stage == "check":
        check(a.jobs)
