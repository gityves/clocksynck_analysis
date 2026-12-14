"""A496 (registered in paper/docs/registered_experiments.md, "A496"): in cancer cells, do clock-driven output genes follow
the cells' own clock and system-driven output genes the patient's time?  Classes from mouse liver genetics (Manella 2021
hepatocyte Bmal1 KO, `classes.py`), waveforms transferred to the human clock frame; A488 machinery (A486 half-split
cancer-cell pseudobulks, A441 host, partials of A488 E1).

Sets: CD = clock-driven genes amplitude-matched to the system-driven genes (for each SD gene, in decreasing amplitude, the
CD gene of nearest mouse amplitude, without replacement); SD = system-driven genes; both restricted to genes with a mean
in every cancer's halves.
Readouts (pooled over cancers as A488 E1: own|host complex with weights n, host|own magnitudes): per set, own|host and
host|own against 200 matched companion programmes (q95); D_own = own|host(CD) - own|host(SD) and D_host = host|own(SD) -
host|own(CD) against 1,000 permutations of the class labels within CD u SD (sizes kept).

  power  BLIND to every relation of CD / SD genes with a clock or host state: power from the A488 programme (seen):
         random subsets of its genes of the SD size (H496.1), and the A488 subset vs the same genes with permuted
         acrophases as the class pair (H496.2).                                   -> output/power/
  score  [--check]                                                                  -> output/score/ (check/)
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A488_cancer_outputs/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a488 as R  # noqa: E402
import a488_posthoc as PH  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402

S, BASE = R.S, R.BASE
OUT = HERE.parents[1] / "output"
SEED = 496
N_SET, N_PERM = 200, 1000
N_REP, N_SET_PW, N_PERM_PW = 100, 100, 200
log = R.log


def load_halves(check=False):
    """The A488 cancer-cell units (A486 halves with an A441 full host), rebuilt by the A488 rule."""
    A = pd.read_parquet(PAPER / "exploratory/A401_cancer_timekeeping/output/a441/cache/anchors.parquet")
    halves, host = {}, {}
    for c, G in S.load("cancer").items():
        hs = R.Q.host_states(A, c)
        if "full" not in hs:
            continue
        fr = hs["full"]
        fmap = dict(zip(fr.index, fr.x.to_numpy() + 1j * fr.y.to_numpy()))
        keep = [d for d in S.Halves(G).a.index if d in fmap]
        if len(keep) < S.MIN_PATIENTS:
            continue
        h = S.Halves(G[G.donor.isin(keep)])
        f = np.array([fmap[d] for d in h.a.index])
        halves[c], host[c] = h, h.R @ f.real + 1j * (h.R @ f.imag)
    return halves, host


def common_genes(halves) -> set:
    s = None
    for h in halves.values():
        g = set(h.log_mean.index)
        s = g if s is None else s & g
    return s


def sets(common: set) -> dict:
    C = pd.read_csv(OUT / "classes" / "classes.csv")
    C = C[C.gene.isin(common)]
    sd = C[C["class"] == "system_driven"]
    cd = C[C["class"] == "clock_driven"].set_index("gene").amp
    pick = []
    for a in sd.amp.sort_values(ascending=False):
        g = (cd.drop(pick) - a).abs().idxmin()
        pick.append(g)
    return {"CD": C[C.gene.isin(pick)][["gene", "amp", "acro_h"]], "SD": sd[["gene", "amp", "acro_h"]],
            "CD_all": C[C["class"] == "clock_driven"][["gene", "amp", "acro_h"]]}


def pool(vals, w, k):
    return PH.pool_val(vals, w, k)


_W: dict = {}


def task_score(t):
    c, = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    h, f, P = _W["halves"][c], _W["host"][c], _W["sets"]
    genes = [g for g in h.genes if g in h.log_mean.index]
    out = {}
    for i, (name, Pc) in enumerate(P.items()):
        wc = R.wf_of(Pc, genes)
        out[name] = PH.partials(h, wc, f)
        out[f"{name}_comp"] = [PH.partials(h, w, f) for w in pseudo_waveforms(
            h.log_mean, _W["n_set"], np.random.default_rng([SEED, 1, _W["k"][c], i]), wc, "matched")]
    U = pd.concat([P["CD"], P["SD"]], ignore_index=True)
    perms = []
    for j in range(_W["n_perm"]):
        p = np.random.default_rng([SEED, 2, j]).permutation(len(U))
        a, b = U.iloc[p[:len(P["CD"])]], U.iloc[p[len(P["CD"]):]]
        perms.append((PH.partials(h, R.wf_of(a, genes), f), PH.partials(h, R.wf_of(b, genes), f)))
    out["perm"] = perms
    return c, out


def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    halves, host = load_halves()
    P = sets(common_genes(halves))
    if args.check:
        g = list(set(BASE.genes) | set(pd.concat(P.values()).gene))
        for k, h in enumerate(halves.values()):
            R.scramble(h, [x for x in g if x in h.a.columns], np.random.default_rng([SEED, 77, k]))
    for k, v in P.items():
        v.to_csv(out / f"set_{k}.csv", index=False)
    log(f"sets: {', '.join(f'{k} {len(v)}' for k, v in P.items())}; {len(halves)} cancers, {sum(h.n for h in halves.values())} patients")
    cl = sorted(halves)
    _W.update(halves=halves, host=host, sets=P, k={c: i for i, c in enumerate(cl)}, n_set=20 if args.check else N_SET,
              n_perm=50 if args.check else N_PERM)
    with Pool(args.jobs) as pool_:
        res = dict(pool_.map(task_score, [(c,) for c in cl], chunksize=1))
    w = np.array([halves[c].n for c in cl], float)
    rows, per = [], []
    for name in P:
        for k in ("own_given_host", "host_given_own"):
            o = pool([res[c][name] for c in cl], w, k)
            cm = np.array([pool([res[c][f"{name}_comp"][j] for c in cl], w, k) for j in range(_W["n_set"])])
            zr = sum(wi * res[c][name][k] for wi, c in zip(w, cl)) / w.sum() if k == "own_given_host" else np.nan
            rows.append(dict(set=name, genes=len(P[name]), median_amp=float(P[name].amp.median()), readout=k, observed=o,
                             phase_h=float(np.angle(zr) * 12 / np.pi) if k == "own_given_host" else np.nan,
                             comp_median=float(np.median(cm)), comp_q95=float(np.quantile(cm, .95)),
                             comp_pct=float(np.mean(cm < o)), pass_=bool(o > np.quantile(cm, .95))))
        for c in cl:
            per.append(dict(set=name, cancer=c, patients=halves[c].n,
                            **{f"{k}_abs": abs(v) for k, v in res[c][name].items()},
                            **{f"{k}_arg_h": np.angle(v) * 12 / np.pi for k, v in res[c][name].items()}))
    for k, sign, lab in (("own_given_host", 1, "D_own = CD - SD"), ("host_given_own", -1, "D_host = SD - CD")):
        D = sign * (pool([res[c]["CD"] for c in cl], w, k) - pool([res[c]["SD"] for c in cl], w, k))
        Dp = np.array([sign * (pool([res[c]["perm"][j][0] for c in cl], w, k) - pool([res[c]["perm"][j][1] for c in cl], w, k))
                       for j in range(_W["n_perm"])])
        rows.append(dict(set=lab, readout=k, observed=D, comp_median=float(np.median(Dp)), comp_q95=float(np.quantile(Dp, .95)),
                         p=float((1 + np.sum(Dp >= D)) / (1 + len(Dp))), pass_=bool((1 + np.sum(Dp >= D)) / (1 + len(Dp)) < 0.05)))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 250)
    log("\n" + T.round(4).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


# ---- power (A488 programme, seen) -----------------------------------------------------------------------------------------

def task_power(t):
    c, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    h, f, P, n = _W["halves"][c], _W["host"][c], _W["A488"], _W["n_sd"]
    genes = [g for g in h.genes if g in h.log_mean.index]
    rng = np.random.default_rng([SEED, 4, rep])  # same subset in every cancer
    sub = P.iloc[rng.permutation(len(P))[:n]]
    ctl = sub.assign(acro_h=rng.permutation(sub.acro_h.to_numpy()))  # same genes, phases permuted: does not follow
    wsub = R.wf_of(sub, genes)
    o_sub, o_ctl = PH.partials(h, wsub, f), PH.partials(h, R.wf_of(ctl, genes), f)
    comp = [PH.partials(h, w, f) for w in pseudo_waveforms(h.log_mean, N_SET_PW, np.random.default_rng([SEED, 5, rep, _W["k"][c]]), wsub, "matched")]
    U = pd.concat([sub, ctl], ignore_index=True)
    perms = []
    for j in range(N_PERM_PW):
        p = np.random.default_rng([SEED, 6, rep, j]).permutation(len(U))
        perms.append((PH.partials(h, R.wf_of(U.iloc[p[:n]], genes), f), PH.partials(h, R.wf_of(U.iloc[p[n:]], genes), f)))
    return c, rep, o_sub, o_ctl, comp, perms


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    halves, host = load_halves()
    common = common_genes(halves)
    P = sets(common)
    A488 = R.programme()
    A488 = A488[A488.gene.isin(common)].reset_index(drop=True)
    n_sd = len(P["SD"])
    log(f"SD {n_sd} genes, CD {len(P['CD'])}, CD_all {len(P['CD_all'])}; A488 programme {len(A488)} genes in every cancer")
    cl = sorted(halves)
    _W.update(halves=halves, host=host, A488=A488, n_sd=min(n_sd, len(A488)), k={c: i for i, c in enumerate(cl)})
    w = np.array([halves[c].n for c in cl], float)
    with Pool(args.jobs) as pool_:
        res = pool_.map(task_power, [(c, r) for r in range(args.reps) for c in cl], chunksize=2)
    by = {}
    for c, rep, a, b, comp, perms in res:
        by.setdefault(rep, {})[c] = (a, b, comp, perms)
    rows = []
    for rep, d in by.items():
        o = pool([d[c][0] for c in cl], w, "own_given_host")
        cm = np.array([pool([d[c][2][j] for c in cl], w, "own_given_host") for j in range(N_SET_PW)])
        D = pool([d[c][0] for c in cl], w, "own_given_host") - pool([d[c][1] for c in cl], w, "own_given_host")
        Dp = np.array([pool([d[c][3][j][0] for c in cl], w, "own_given_host") - pool([d[c][3][j][1] for c in cl], w, "own_given_host")
                       for j in range(N_PERM_PW)])
        rows.append(dict(rep=rep, own_given_host=o, comp_q95=float(np.quantile(cm, .95)), pass_1=bool(o > np.quantile(cm, .95)),
                         D=D, p_D=float((1 + np.sum(Dp >= D)) / (1 + len(Dp))),
                         pass_2=bool((1 + np.sum(Dp >= D)) / (1 + len(Dp)) < 0.05)))
    T = pd.DataFrame(rows)
    T.to_csv(out / "replicates.csv", index=False)
    dec = dict(n_genes=_W["n_sd"], reps=len(T), power_H496_1=float(T.pass_1.mean()), power_H496_2=float(T.pass_2.mean()),
               median_own_given_host=float(T.own_given_host.median()), median_D=float(T.D.median()))
    dec["decidable_1"], dec["decidable_2"] = dec["power_H496_1"] >= 0.7, dec["power_H496_2"] >= 0.7
    pd.DataFrame([dec]).to_csv(out / "decision.csv", index=False)
    log(f"decision {dec}; power done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=N_REP)
    args = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    stage_power(args) if args.stage == "power" else stage_score(args)


if __name__ == "__main__":
    main()
