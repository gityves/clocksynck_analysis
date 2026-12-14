"""A491 (registered in paper/docs/registered_experiments.md, "A491"): do the clock outputs of the cancer's healthy cell of
origin follow the cancer cells' own clock state?

1. Healthy programme per cell type (CELLxGENE Census atlas of A429 / A442, normal adult donors): host f from the
   organ's stromal-vascular anchors (A17 rule, `clocksync.Dataset.host`); per gene of the cell type's pseudobulk,
   least squares of the stratum-residualised log expression on (Re f, Im f); phases mapped to the clock-gene waveform
   frame by the clock genes' own fitted phases (sign and offset); programme = the 100 genes with the largest F,
   outside `CLOCK_LIKE`, the responsive and the clock genes.
2. Gate: 2-fold donor cross-validation (programme learned on one fold, its state read against f on the other),
   against 200 matched companions.
3. Cancer test on the A486 half-split cancer cells (A488 readouts and partials), 200 matched companions and 200
   phase-permuted programmes; beside it the programme without the A488 genes and the A488 programme itself.

    paper/common/run.sh paper/exploratory/A488_cancer_outputs/scripts/a491.py --stage healthy|score [--check] --jobs 6
"""
from __future__ import annotations

import argparse
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import f as fdist

import a488 as R
import a488_posthoc as E
import clocksync as cs
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES
from clocksync.config import limit_threads
from clocksync.genes import CLOCK_GENES
from clocksync.paired import projector, pseudo_waveforms
from clocksync.waveform import Waveform
from common import development as dev

SEED, N_PROG, N_SET, MIN_DONORS = 491, 100, 200, 10
BASE = R.BASE
OUT = R.OUT / "a491"
ATLAS = R.PAPER / "exploratory/celltype_organ_atlas/output"
DATA = __import__("pathlib").Path(__import__("os").environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "cells"
ORGANS = {
    "lung": ("a429", ["AT2"]),
    "breast": ("a442", ["luminal epithelial cell of mammary gland", "luminal hormone-sensing cell of mammary gland",
                        "luminal adaptive secretory precursor cell of mammary gland"]),
    "colon": ("a429", ["absorptive", "enterocyte", "colonocyte"]),
    "liver": ("a429", ["hepatocyte CL", "hepatocyte MZ", "hepatocyte PP"]),
    "kidney": ("a429", ["proximal tubule"]),
    "pancreas": ("a442", ["pancreatic ductal cell"]),
}
CANCER_ORGAN = {"LUAD": "lung", "lung_mixed": "lung", "BRCA": "breast", "COAD": "colon", "LIHC": "liver",
                "KIRC": "kidney", "PAAD": "pancreas"}
META = ["donor", "compartment", "stratum", "role", "depth", "n_cells"]
EXCL = set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES)


# ---- healthy programme ---------------------------------------------------------------------------------------------------

def organ_table(organ):
    batch, types = ORGANS[organ]
    pb = pd.read_parquet(DATA / f"{batch}_celltype_map/pseudobulk_{organ}.parquet")
    lab = pd.read_csv(ATLAS / ("a429_labels.csv" if batch == "a429" else "a442/a442_labels.csv"))
    lab = lab[lab.enters & (lab.organ == organ)].drop_duplicates("fine_type").set_index("fine_type").family
    n = pb.groupby("compartment").donor.nunique()
    pb = pb[pb.compartment.isin(n.index[n >= MIN_DONORS])]
    pb = pb[pb.groupby("donor").compartment.transform("size") >= 2].reset_index(drop=True)
    comps = sorted(pb.compartment.unique())
    sv = [c for c in comps if lab.get(c) == "stromal-vascular" and "lymphatic" not in c]
    anchors = sv if len(sv) >= 3 else comps
    ds = cs.Dataset(pb[["donor", "compartment", "stratum", "depth", *BASE.genes]], anchors=anchors, waveform=BASE,
                    min_donors=MIN_DONORS)
    fr = ds.host()
    f = pd.Series(fr.x.to_numpy() + 1j * fr.y.to_numpy(), index=fr.index)
    genes = [g for g in pb.columns if g not in META]
    T = pb[pb.compartment.isin(types)].groupby(["donor", "stratum"], as_index=False)[["depth", *genes]].sum()
    T = T[T.donor.isin(f.index)].reset_index(drop=True)
    return T, f.reindex(T.donor).to_numpy(), genes, dict(organ=organ, anchors=";".join(anchors), donors=len(T),
                                                         types=";".join(t for t in types if t in comps))


def resid_maker(strata):
    st = pd.Series(np.asarray(strata).astype(str))
    Z = pd.get_dummies(st, drop_first=True).to_numpy(float).reshape(len(st), -1)
    M = np.column_stack([np.ones(len(st)), Z])
    return np.eye(len(st)) - M @ np.linalg.pinv(M), M.shape[1]


def learn(T, f, genes, rows=None):
    """Programme (gene, amp, acro_h, F) learned on the rows given, and the clock-gene calibration (sign, R)."""
    T = T if rows is None else T.iloc[rows].reset_index(drop=True)
    f = f if rows is None else f[rows]
    Rm, k = resid_maker(T.stratum)
    c = T[genes].to_numpy(float)
    keep = c.mean(0) >= 2
    g = np.array(genes)[keep]
    y = Rm @ np.log((c[:, keep] + 0.5) / T.depth.to_numpy(float)[:, None])
    X = Rm @ np.column_stack([f.real, f.imag])
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    sse = ((y - X @ coef) ** 2).sum(0)
    ssm = ((X @ coef) ** 2).sum(0)
    dfe = len(T) - k - 2
    F = (ssm / 2) / (sse / dfe)
    phi = np.arctan2(coef[1], coef[0])
    amp = np.hypot(coef[0], coef[1])
    ck = [list(g).index(x) for x in BASE.genes if x in set(g)]
    psi = np.array([BASE.psi[list(BASE.genes).index(x)] for x in g[ck]])
    best = None
    for s in (1, -1):
        z = np.sum(amp[ck] * np.exp(1j * (psi - s * phi[ck])))
        Rcal = abs(z) / amp[ck].sum()
        if best is None or Rcal > best[2]:
            best = (s, np.angle(z), Rcal)
    s, delta, Rcal = best
    P = pd.DataFrame(dict(gene=g, amp=amp, acro_h=((s * phi + delta) * 12 / np.pi) % 24, F=F,
                          p=fdist.sf(F, 2, dfe)))
    P = P[~P.gene.isin(EXCL)].sort_values("F", ascending=False).head(N_PROG).reset_index(drop=True)
    return P, dict(sign=s, calib_R=Rcal, clock_genes=len(ck), dfe=dfe)


def state(T, wf):
    gl = list(wf.genes)
    c = T[gl].to_numpy(float)
    Rm, _ = resid_maker(T.stratum)
    L = projector(pd.DataFrame(c, columns=gl), wf, counts=True)
    b = (Rm @ np.log((c + 0.5) / T.depth.to_numpy(float)[:, None])) @ L.T
    return b[:, 0] + 1j * b[:, 1]


def gate_task(organ):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    T, f, genes, info = organ_table(organ)
    rng = np.random.default_rng([SEED, list(ORGANS).index(organ)])
    fold = rng.permutation(len(T)) % 2
    obs, comp, n = [], [], []
    for k in (0, 1):
        tr, te = np.where(fold != k)[0], np.where(fold == k)[0]
        P, _ = learn(T, f, genes, tr)
        wf = R.wf_of(P, P.gene)
        Te = T.iloc[te].reset_index(drop=True)
        Rm, _ = resid_maker(Te.stratum)
        fe = Rm @ f[te].real + 1j * (Rm @ f[te].imag)
        obs.append(R.ccorr(state(Te, wf), fe))
        lm = dev.log_mean(Te[[g for g in genes]], Te.depth.to_numpy(float))
        ws = pseudo_waveforms(lm.drop([g for g in lm.index if g in EXCL]), N_SET,
                              np.random.default_rng([SEED, 1, list(ORGANS).index(organ), k]), wf, "matched")
        comp.append([R.ccorr(state(Te, w), fe) for w in ws])
        n.append(len(te))
    w = np.array(n, float)
    o = abs((w * np.array(obs)).sum() / w.sum())
    cm = np.abs((w[:, None] * np.array(comp)).sum(0) / w.sum())
    P, cal = learn(T, f, genes)
    P.assign(organ=organ).to_csv(OUT / f"healthy/programme_{organ}.csv", index=False)
    return dict(**info, **cal, cv_rho=o, cv_arg_h=float(np.angle((w * np.array(obs)).sum()) * 12 / np.pi),
                cv_comp_q95=float(np.quantile(cm, 0.95)), cv_comp_pct=float(np.mean(cm < o)),
                gate=bool(o > np.quantile(cm, 0.95)), median_F=float(P.F.median()), min_F=float(P.F.min()))


def stage_healthy(args):
    (OUT / "healthy").mkdir(parents=True, exist_ok=True)
    with Pool(min(args.jobs, len(ORGANS))) as pool:
        rows = pool.map(gate_task, list(ORGANS), chunksize=1)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "healthy/gates.csv", index=False)
    A = set(R.programme().gene)
    ov = [dict(organ=o, overlap_A488=int(pd.read_csv(OUT / f"healthy/programme_{o}.csv").gene.isin(A).sum())) for o in ORGANS]
    pd.DataFrame(ov).to_csv(OUT / "healthy/overlap.csv", index=False)
    pd.set_option("display.width", 250)
    R.log("gates\n" + T.drop(columns=["anchors"]).round(3).to_string(index=False))
    R.log("overlap with A488 programme\n" + pd.DataFrame(ov).to_string(index=False))


# ---- cancer test ---------------------------------------------------------------------------------------------------------

_W: dict = {}


def readouts(h, wfO, f):
    r = E.partials(h, wfO, f)
    r["host"] = R.ccorr(R.zstate(h, wfO, "S"), f)
    return r


def score_task(t):
    c, prog = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    h, f = _W["halves"][c], _W["host"][c]
    P = _W["P"][(c, prog)]
    genes = [g for g in h.genes if g in h.log_mean.index]
    wfO = R.wf_of(P, genes)
    obs = readouts(h, wfO, f)
    k = _W["k"][c]
    comp = [readouts(h, w, f) for w in pseudo_waveforms(h.log_mean, _W["n"], np.random.default_rng([SEED, 2, k]), wfO, "matched")]
    perm = []
    for j in range(_W["n"]):
        Pj = P.assign(acro_h=P.acro_h.to_numpy()[np.random.default_rng([SEED, 5, j]).permutation(len(P))])
        perm.append(readouts(h, R.wf_of(Pj, genes), f))
    return c, prog, len(wfO.genes), obs, comp, perm


def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    gates = pd.read_csv(OUT / "healthy/gates.csv").set_index("organ")
    A488 = R.programme()
    A = pd.read_parquet(R.PAPER / "exploratory/A401_cancer_timekeeping/output/a441/cache/anchors.parquet")
    halves, host, Ps = {}, {}, {}
    for c, G in R.S.load("cancer").items():
        if c not in CANCER_ORGAN:
            continue
        hs = R.Q.host_states(A, c)
        if "full" not in hs:
            continue
        fr = hs["full"]
        fmap = dict(zip(fr.index, fr.x.to_numpy() + 1j * fr.y.to_numpy()))
        h = R.S.Halves(G)
        keep = [d for d in h.a.index if d in fmap]
        if len(keep) < R.S.MIN_PATIENTS:
            continue
        h = R.S.Halves(G[G.donor.isin(keep)])
        P = pd.read_csv(OUT / f"healthy/programme_{CANCER_ORGAN[c]}.csv")
        if args.check:
            g = [x for x in h.genes if x in set(BASE.genes) | set(P.gene) | set(A488.gene)]
            R.scramble(h, g, np.random.default_rng([SEED, 77, len(halves)]))
        fv = np.array([fmap[d] for d in h.a.index])
        halves[c], host[c] = h, h.R @ fv.real + 1j * (h.R @ fv.imag)
        Ps[(c, "healthy")] = P
        Ps[(c, "healthy_minus_A488")] = P[~P.gene.isin(set(A488.gene))]
        Ps[(c, "A488")] = A488
    allc = sorted(halves)
    _W.update(halves=halves, host=host, P=Ps, n=20 if args.check else N_SET, k={c: i for i, c in enumerate(allc)})
    with Pool(args.jobs) as pool:
        res = pool.map(score_task, list(Ps), chunksize=1)
    by = {(c, p): (o, cm, pm) for c, p, ng, o, cm, pm in res}
    per = [dict(cancer=c, organ=CANCER_ORGAN[c], programme=p, patients=halves[c].n, genes=ng,
                **{f"{k}_abs": abs(v) for k, v in o.items()}, **{f"{k}_arg_h": np.angle(v) * 12 / np.pi for k, v in o.items()})
           for c, p, ng, o, cm, pm in res]
    rows = []
    for prog in ("healthy", "healthy_minus_A488", "A488"):
        for scope in ("gated", "all"):
            cs_ = [c for c in allc if scope == "all" or bool(gates.loc[CANCER_ORGAN[c], "gate"])]
            if not cs_:
                continue
            w = np.array([halves[c].n for c in cs_], float)
            r = dict(programme=prog, scope=scope, cancers=";".join(cs_), patients=int(w.sum()))
            for k in ("own_given_host", "own", "host_given_own", "host"):
                agg = abs if k in ("host_given_own", "host") else (lambda v: v)
                pv = lambda vals: abs(sum(wi * agg(v[k]) for wi, v in zip(w, vals)) / w.sum())  # noqa: E731
                o = pv([by[(c, prog)][0] for c in cs_])
                cm = np.array([pv([by[(c, prog)][1][j] for c in cs_]) for j in range(_W["n"])])
                pm = np.array([pv([by[(c, prog)][2][j] for c in cs_]) for j in range(_W["n"])])
                z = sum(wi * by[(c, prog)][0][k] for wi, c in zip(w, cs_))
                r.update({k: o, f"{k}_arg_h": float(np.angle(z) * 12 / np.pi) if agg is not abs else np.nan,
                          f"{k}_comp_q95": float(np.quantile(cm, .95)), f"{k}_comp_pct": float(np.mean(cm < o)),
                          f"{k}_perm_q95": float(np.quantile(pm, .95)), f"{k}_perm_pct": float(np.mean(pm < o))})
            r["pass"] = bool(r["own_given_host"] > max(r["own_given_host_comp_q95"], r["own_given_host_perm_q95"]))
            rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 250)
    R.log("tests\n" + T.drop(columns=["cancers"]).round(3).T.to_string())
    R.log("per cancer\n" + pd.DataFrame(per)[["cancer", "programme", "patients", "genes", "own_given_host_abs",
                                                "own_given_host_arg_h", "own_abs", "host_abs"]].round(3).to_string(index=False))
    R.log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["healthy", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    (stage_healthy if args.stage == "healthy" else stage_score)(args)


if __name__ == "__main__":
    main()
