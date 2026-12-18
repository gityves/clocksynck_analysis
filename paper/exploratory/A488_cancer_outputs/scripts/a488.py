"""A488 (registered in paper/docs/registered_experiments.md, "A488"): do cancer cells' clock-output genes follow the cancer
cells' own clock state or the patient's time (tumour-stroma host)?

Units: the A486 half-split pseudobulks (cancer cells; tumour fibroblasts as the positive control). Programme Op: genes
rhythmic in >= 3 of the 12 GTEx tissues of the A100 table (fast deaths; aggregate acrophases), concordant in phase
(resultant >= 0.8), outside `CLOCK_LIKE`, the responsive genes and the clock genes; waveform = median amplitude and
circular-mean acrophase. Host: A441 posterior means f (`a441.host_states`, full host for cancer cells, leave-fibroblasts-
out host for fibroblasts).

Per cancer (states centred within stratum by the A486 residual maker):
  own   = complex correlation of the programme state of one half with the clock state of the other half (mean of both
          directions): cell sampling and counting noise are independent between halves.
  host  = complex correlation of the programme state (both halves summed) with f.
  clock = complex correlation of the clock state (summed) with f (reference; A440: near 0 for cancer cells).
Pooled: |sum_c n_c rho_c| / sum_c n_c for own and within (common GTEx frame: a common phase is required to add up);
sum_c n_c |rho_c| / sum_c n_c for host and clock (the host is in each cancer's own anchor frame).
Companions: 200 matched pseudo-programmes (Op's amplitudes and phases on expression-matched genes; seed [488, unit]).

  score [--check]   (check: clock and programme genes permuted across patients within stratum; no real value)

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A488_cancer_outputs/scripts/a488.py --stage score --jobs 6
"""
from __future__ import annotations

import argparse
import os
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A486_cell_synchrony/scripts"))
sys.path.insert(0, str(PAPER / "exploratory/A401_cancer_timekeeping/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a486 as S  # noqa: E402
import a441 as Q  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from clocksync.paired import projector, pseudo_waveforms  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402

OUT = HERE.parents[1] / "output"
# A523 Part B: `A486_CACHE=<dir>` reads that half-split cache (a486.load) and its anchors.parquet, and writes beside it (<dir>/../score)
ANCHORS = PAPER / "exploratory/A401_cancer_timekeeping/output/a441/cache/anchors.parquet"
if "A486_CACHE" in os.environ:
    OUT, ANCHORS = Path(os.environ["A486_CACHE"]).parent, Path(os.environ["A486_CACHE"]) / "anchors.parquet"
A100 = PAPER / "results/figure_3/output/gtex_cues/a100_rhythmic_pairs.csv.gz"
SEED = 488
N_SET = 200
MIN_TISSUES, MIN_R = 3, 0.8
BASE = S.BASE


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def programme() -> pd.DataFrame:
    t = pd.read_csv(A100)
    t = t[~t.gene.isin(set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES))]
    e = np.exp(1j * t.acro_h.to_numpy() * np.pi / 12)
    t = t.assign(e=e)
    g = t.groupby("gene").agg(tissues=("tissue", "nunique"), amp=("amp_fast", "median"),
                              z=("e", lambda x: np.mean(x)))
    g["R"], g["acro_h"] = np.abs(g.z), (np.angle(g.z) * 12 / np.pi) % 24
    return g[(g.tissues >= MIN_TISSUES) & (g.R >= MIN_R)].drop(columns="z").reset_index()


def wf_of(P: pd.DataFrame, genes) -> Waveform:
    p = P.set_index("gene").loc[[g for g in P.gene if g in set(genes)]]
    return Waveform(tuple(p.index), p.amp.to_numpy(float), p.acro_h.to_numpy(float) * np.pi / 12, name="Op")


def zstate(h: S.Halves, wf: Waveform, half: str, Z=None):
    """Residualised complex clock-plane state of one half ('A', 'B') or of the sum ('S'), one projector per unit. Z
    (patients x K, orthonormal): components projected out of the residualised log expression first (A523 `--pcs`)."""
    g = list(wf.genes)
    cA, cB = h.counts(g)
    if half == "S":
        c, d = cA + cB, h.dA + h.dB
    else:
        c, d = (cA, h.dA) if half == "A" else (cB, h.dB)
    L = projector(pd.DataFrame(cA + cB, columns=g), wf, counts=True)
    y = h.R @ np.log((c + 0.5) / d[:, None])
    if Z is not None:
        y = y - Z @ (Z.T @ y)
    b = y @ L.T
    return b[:, 0] + 1j * b[:, 1]


def ccorr(a, b):
    a, b = a - a.mean(), b - b.mean()
    return np.sum(a * np.conj(b)) / np.sqrt(np.sum(abs(a) ** 2) * np.sum(abs(b) ** 2))


def readouts(h: S.Halves, wfO: Waveform, f: np.ndarray, Z=None) -> dict:
    kA, kB = zstate(h, BASE, "A", Z), zstate(h, BASE, "B", Z)
    oA, oB = zstate(h, wfO, "A", Z), zstate(h, wfO, "B", Z)
    own = (ccorr(oB, kA) + ccorr(oA, kB)) / 2
    oS, kS = zstate(h, wfO, "S", Z), zstate(h, BASE, "S", Z)
    return dict(own=own, host=ccorr(oS, f), clock=ccorr(kS, f), within=ccorr(oS, kS))


_W: dict = {}


def task(t):
    unit, c = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    h, f, P = _W["halves"][unit][c], _W["host"][unit][c], _W["P"]
    wfO = wf_of(P, [g for g in h.genes if g in h.log_mean.index])  # genes with a mean (companion matching)
    Z = pcs_of(h, _W["pcs"]) if _W.get("pcs") else None
    obs = readouts(h, wfO, f, Z)
    ws = pseudo_waveforms(h.log_mean, _W["n_set"], np.random.default_rng([SEED, S.UNITS.index(unit), _W["k"][c]]), wfO, "matched")
    comp = [readouts(h, w, f, Z) for w in ws]
    return unit, c, len(wfO.genes), obs, comp


def pcs_of(h: S.Halves, k: int) -> np.ndarray:
    """A523 Part A (A498 E form): top k principal components of patient-level non-clock expression (halves summed, log,
    residualised within stratum by h.R, genes standardised); orthonormal patients x k."""
    genes = [g for g in h.genes if g not in set(BASE.genes)]
    cA, cB = h.counts(genes)
    y = h.R @ np.log((cA + cB + 0.5) / (h.dA + h.dB)[:, None])
    y = (y - y.mean(0)) / (y.std(0) + 1e-9)
    return np.linalg.svd(y, full_matrices=False)[0][:, :k]


def scramble(h: S.Halves, genes, rng):
    idx = h.perm_index(len(genes), rng)
    cols = np.arange(len(genes))
    for t in (h.a, h.b):
        v = t[genes].to_numpy(float) / t.depth.to_numpy(float)[:, None]
        t[genes] = np.round(v[idx, cols] * t.depth.to_numpy(float)[:, None])


def stage_score(args):
    out = OUT / (("check" if args.check else "score") + (f"_pc{args.pcs}" if args.pcs else ""))
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    P = programme()
    P.to_csv(out / "programme.csv", index=False)
    log(f"programme Op: {len(P)} genes")
    A = pd.read_parquet(ANCHORS)
    halves, host = {}, {}
    for unit, key in (("cancer", "full"), ("fibroblast", "loo")):
        halves[unit], host[unit] = {}, {}
        for c, G in S.load(unit).items():
            hs = Q.host_states(A, c)
            if key not in hs:
                continue
            fr = hs[key]
            h = S.Halves(G)
            fmap = dict(zip(fr.index, fr.x.to_numpy() + 1j * fr.y.to_numpy()))
            keep = [d for d in h.a.index if d in fmap]
            if len(keep) < S.MIN_PATIENTS:
                continue
            G2 = G[G.donor.isin(keep)]
            h = S.Halves(G2)
            if args.check:
                g = [x for x in h.genes if x in set(BASE.genes) | set(P.gene)]
                scramble(h, g, np.random.default_rng([SEED, 77, S.UNITS.index(unit), len(halves[unit])]))
            f = np.array([fmap[d] for d in h.a.index])
            f = h.R @ f.real + 1j * (h.R @ f.imag)
            halves[unit][c], host[unit][c] = h, f
        log(f"{unit}: {len(halves[unit])} cancers with a host, {sum(h.n for h in halves[unit].values())} patients")
    allc = sorted({c for u in halves.values() for c in u})
    _W.update(halves=halves, host=host, P=P, n_set=20 if args.check else N_SET, k={c: i for i, c in enumerate(allc)},
              pcs=args.pcs)
    tasks = [(u, c) for u in halves for c in halves[u]]
    with Pool(args.jobs) as pool:
        res = pool.map(task, tasks, chunksize=1)
    per, comps = [], {}
    for unit, c, ng, obs, comp in res:
        per.append(dict(unit=unit, cancer=c, patients=halves[unit][c].n, genes=ng,
                        **{f"{k}_abs": abs(v) for k, v in obs.items()}, **{f"{k}_arg_h": np.angle(v) * 12 / np.pi for k, v in obs.items()}))
        comps[(unit, c)] = (obs, comp)
    per = pd.DataFrame(per)
    per.to_csv(out / "per_cancer.csv", index=False)
    rows = []
    for unit in halves:
        cs_ = list(halves[unit])
        w = np.array([halves[unit][c].n for c in cs_], float)
        r = dict(unit=unit, cancers=len(cs_), patients=int(w.sum()))
        for k in ("own", "host", "clock", "within"):
            # the host is in each cancer's own anchor frame: its correlations are pooled as magnitudes
            agg = (lambda v: v) if k in ("own", "within") else abs
            z = sum(wi * agg(comps[(unit, c)][0][k]) for wi, c in zip(w, cs_)) / w.sum()
            zc = np.array([sum(wi * agg(comps[(unit, c)][1][j][k]) for wi, c in zip(w, cs_)) / w.sum() for j in range(_W["n_set"])])
            r[f"{k}_abs"], r[f"{k}_arg_h"] = abs(z), np.angle(z) * 12 / np.pi
            r[f"{k}_comp_median"], r[f"{k}_comp_q95"] = float(np.median(abs(zc))), float(np.quantile(abs(zc), 0.95))
            r[f"{k}_pct"] = float(np.mean(abs(zc) < abs(z)))
            r[f"{k}_pass"] = bool(abs(z) > np.quantile(abs(zc), 0.95))
        rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 50)
    log("tests\n" + T.round(3).T.to_string())
    log("per cancer\n" + per.round(3).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["score"], default="score")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--pcs", type=int, default=0, help="A523 Part A: project out this many non-clock expression PCs")
    args = ap.parse_args()
    limit_threads(1)
    stage_score(args)


if __name__ == "__main__":
    main()
