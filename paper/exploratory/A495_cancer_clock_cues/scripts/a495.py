"""A495 (registered in paper/docs/registered_experiments.md, "A495"): which candidate synchronising cue or perturbation
goes with how strongly cancer cells carry their own clock state?

Units: the A441 cancer-cell pseudobulks (`A401_cancer_timekeeping/output/a441/cache`, the cancers entering A441). Per cue a
per-patient score from non-clock genes; within each cancer the patients are split at the cue's median (high / low).
Readout: Delta C = C(high) - C(low), the A441 signed coherence of the cancer cells' clock genes in each group (states
residualised on the A441 strata with every patient of the cancer, then split), pooled over cancers with patient weights.
Null: cue labels permuted within cancer x stratum (two-sided p); companions: the same Delta C on 200 matched and 200
responsive pseudo waveforms with the observed split (specificity).
Cues (gene sets from MSigDB 2024.1; clock, clock-like and responsive genes removed):
  hypoxia (BUFFA_HYPOXIA_METAGENE), mtorc1 (HALLMARK_MTORC1_SIGNALING), myc (HALLMARK_MYC_TARGETS_V1),
  wnt (HALLMARK_WNT_BETA_CATENIN_SIGNALING), chr8q (expression copy-gain proxy: mean residual of 8q genes minus all
  autosomal genes), tgfb_stroma (TGFB1 + TGFB2 + TGFB3 in the same patient's tumour fibroblasts).

  power  BLIND to every clock-gene statistic of the real cancer cells: cue scores, splits and companions (non-clock genes);
         simulation on real data whose clock genes are permuted within stratum plus a clock whose amplitude differs between
         the groups.                                                              -> output/power/
  score  [--check]  H495.1-6.  NOT TO BE RUN before the power note.               -> output/score/ (output/check/)

    RUN_CAP_GB=30 RUN_LOG_NAME=a495_power paper/common/run.sh paper/exploratory/A495_cancer_clock_cues/scripts/a495.py \
        --stage power --jobs 4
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
sys.path.insert(0, str(PAPER / "exploratory/A401_cancer_timekeeping/scripts"))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a441 as Q  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402

REF = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference")
OUT = HERE.parents[1] / "output"
BASE = Q.BASE
SEED = 495
MIN_GROUP = 5
SETS = {"hypoxia": ("c2.cgp", "BUFFA_HYPOXIA_METAGENE"), "mtorc1": ("h.all", "HALLMARK_MTORC1_SIGNALING"),
        "myc": ("h.all", "HALLMARK_MYC_TARGETS_V1"), "wnt": ("h.all", "HALLMARK_WNT_BETA_CATENIN_SIGNALING")}
CUES = ["hypoxia", "mtorc1", "myc", "wnt", "chr8q", "tgfb_stroma"]
TGFB = ["TGFB1", "TGFB2", "TGFB3"]
EXCLUDE = set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES)
SCEN = [("null", 1.0, 1.0), ("ratio0.5", 1.2, 0.6), ("ratio0.75", 1.1, 0.825)]  # (name, r_high, r_low)
N_SET, N_PERM, N_PERM_SIM = 200, 5_000, 300
log = Q.log


# ---- data and cues --------------------------------------------------------------------------------------------------------

def gmt(kind: str, name: str) -> list[str]:
    for line in open(REF / f"{kind}.v2024.1.Hs.symbols.gmt"):
        f = line.rstrip("\n").split("\t")
        if f[0] == name:
            return [g for g in f[2:] if g not in EXCLUDE]
    raise KeyError(name)


def chr8q_genes() -> tuple[set, set]:
    t = pd.read_csv(REF / "gene_positions_gencode46.tsv", sep="\t", header=None,
                    names=["id", "gene", "chrom", "start", "end", "type"])
    t = t[t.type == "protein_coding"]
    auto = t[t.chrom.isin([f"chr{i}" for i in range(1, 23)])]
    q8 = auto[(auto.chrom == "chr8") & (auto.start > 47_000_000)]
    return set(q8.gene) - EXCLUDE, set(auto.gene) - EXCLUDE


def entered_cancers() -> list[str]:
    P = pd.read_csv(Q.OUT / "power" / "patients.csv")
    return sorted(P[P.enters_cancer_cells].cancer)


def cue_scores(units: dict, cancers: list[str]) -> pd.DataFrame:
    """Per patient (donor) and cancer: the six cue scores (non-clock genes only; NaN where not measurable)."""
    sets = {k: gmt(*v) for k, v in SETS.items()}
    q8, auto = chr8q_genes()
    rows = []
    for c in cancers:
        u = Q.Unit(units[c]["mal"])
        lm = u.log_mean()
        expressed = set(lm.index[lm > lm.quantile(0.25)])
        sc = pd.DataFrame({"donor": u.G.donor, "cancer": c})
        for k, genes in sets.items():
            g = [x for x in genes if x in expressed]
            y = u.adjusted(u.counts(g))
            sc[k] = (y / y.std(0, ddof=1)).mean(1) if len(g) >= 5 else np.nan
            sc[f"n_{k}"] = len(g)
        g8, ga = [x for x in q8 if x in expressed], [x for x in auto if x in expressed]
        sc["chr8q"] = u.adjusted(u.counts(g8)).mean(1) - u.adjusted(u.counts(ga)).mean(1)
        sc["n_chr8q"] = len(g8)
        sc["tgfb_stroma"] = np.nan
        if "fib" in units[c]:
            fu = Q.Unit(units[c]["fib"])
            v = fu.adjusted(np.column_stack([fu.counts([g for g in TGFB if g in fu.G]).sum(1)]))[:, 0]
            sc = sc.merge(pd.DataFrame({"donor": fu.G.donor, "_t": v}), on="donor", how="left")
            sc["tgfb_stroma"] = sc.pop("_t")
        rows.append(sc)
    return pd.concat(rows, ignore_index=True)


def splits(scores: pd.DataFrame, units: dict, cancers: list[str]) -> dict:
    """{cue: {cancer: boolean 'high' array aligned to the unit's patients, NaN-scored patients False/excluded mask}}."""
    out = {}
    for cue in CUES:
        per = {}
        for c in cancers:
            G = units[c]["mal"]
            s = scores[scores.cancer == c].set_index("donor")[cue].reindex(G.donor).to_numpy(float)
            ok = np.isfinite(s)
            if ok.sum() < 10:
                continue
            hi = np.zeros(len(s), bool)
            hi[ok] = s[ok] > np.median(s[ok])
            if hi.sum() < MIN_GROUP or (ok & ~hi).sum() < MIN_GROUP:
                continue
            per[c] = (ok, hi)
        out[cue] = per
    return out


# ---- statistics ----------------------------------------------------------------------------------------------------------

def delta_c(y: np.ndarray, ok: np.ndarray, hi: np.ndarray, wf) -> float:
    return signed_coherence(y[ok & hi], wf) - signed_coherence(y[ok & ~hi], wf)


def perm_labels(u: Q.Unit, ok, hi, rng):
    """High labels permuted among the scored patients within stratum."""
    h = hi.copy()
    for g in u.groups:
        i = g[ok[g]]
        h[i] = hi[i][rng.permutation(len(i))]
    return h


def pooled_delta(ys, splits_c, units_c, wf_of, cancers, w):
    return float(sum(wi * delta_c(ys[c], *splits_c[c], wf_of(c)) for wi, c in zip(w, cancers)) / w.sum())


def null_and_obs(us, ys, spl, cancers, n_perm, rng, wf=BASE):
    w = np.array([spl[c][0].sum() for c in cancers], float)
    obs = float(sum(wi * delta_c(ys[c], *spl[c], wf) for wi, c in zip(w, cancers)) / w.sum())
    nul = np.empty(n_perm)
    for i in range(n_perm):
        nul[i] = sum(wi * delta_c(ys[c], spl[c][0], perm_labels(us[c], *spl[c], rng), wf)
                     for wi, c in zip(w, cancers)) / w.sum()
    p = float((1 + np.sum(np.abs(nul) >= abs(obs))) / (1 + n_perm))
    return obs, nul, p, w


def companions(us, spl, cancers, w, kind, seed):
    """Pooled Delta C of N_SET pseudo waveforms per family on the observed split (one set index across cancers)."""
    per = []
    for k, c in enumerate(cancers):
        u = us[c]
        ws = pseudo_waveforms(u.log_mean(), N_SET, np.random.default_rng([SEED, seed, k]), BASE, kind)
        per.append(np.array([delta_c(u.adjusted(u.counts(x.genes)), *spl[c], x) for x in ws]))
    return sum(wi * v for wi, v in zip(w, per)) / w.sum()


# ---- power ---------------------------------------------------------------------------------------------------------------

_S: dict = {}


def sim_counts(u: Q.Unit, hi, r_hi, r_lo, rng):
    frac = u.counts(BASE.genes) / u.depth[:, None]
    G = frac.shape[1]
    pos = np.argsort(u.codes[:, None] + rng.random((u.n, G)), axis=0)
    idx = np.empty_like(pos)
    idx[u.base] = pos
    perm = np.round(frac[idx, np.arange(G)] * u.depth[:, None])
    r = np.where(hi, r_hi, r_lo)
    phi = rng.uniform(0, 2 * np.pi, u.n)
    return thin_clock(perm, BASE.X, (r * np.column_stack([np.cos(phi), np.sin(phi)]).T).T, rng)


def sim_task(t):
    cue, si, rep = t
    name, rh, rl = SCEN[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    spl, cancers, us = _S["splits"][cue], _S["cl"][cue], _S["units"]
    rng = np.random.default_rng([SEED, 5, CUES.index(cue), si, rep])
    ys = {c: us[c].adjusted(sim_counts(us[c], spl[c][1], rh, rl, rng)) for c in cancers}
    obs, _nul, p, _w = null_and_obs(us, ys, spl, cancers, N_PERM_SIM, np.random.default_rng([SEED, 6, CUES.index(cue), si, rep]))
    q = _S["q95"][cue]
    return dict(cue=cue, scenario=name, rep=rep, dC=obs, p=p, pass_=bool(p < 0.05 and abs(obs) > q))


def load(args):
    units, _ = Q.load_units(argparse.Namespace(smoke=False))
    cancers = [c for c in entered_cancers() if c in units and "mal" in units[c]]
    return units, cancers


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    units, cancers = load(args)
    scores = cue_scores(units, cancers)
    scores.to_csv(out / "cue_scores.csv", index=False)
    spl = splits(scores, units, cancers)
    us = {c: Q.Unit(units[c]["mal"]) for c in cancers}
    design, q95, comps = [], {}, []
    cl = {}
    for cue in CUES:
        cl[cue] = sorted(spl[cue])
        w = np.array([spl[cue][c][0].sum() for c in cl[cue]], float)
        design.append(dict(cue=cue, cancers=len(cl[cue]), patients=int(w.sum()),
                           high=int(sum(spl[cue][c][1].sum() for c in cl[cue]))))
        qs = []
        for f, kind in enumerate(("matched", "responsive")):
            v = companions(us, spl[cue], cl[cue], w, kind, 10 * (CUES.index(cue) + 1) + f)
            comps.append(pd.DataFrame(dict(cue=cue, family=kind, set=np.arange(len(v)), dC=v)))
            qs.append(float(np.quantile(np.abs(v), 0.95)))
        q95[cue] = max(qs)
        log(f"{cue}: {design[-1]}, companion |dC| q95 {q95[cue]:.3f} ({(time.time() - t0) / 60:.1f} min)")
    pd.DataFrame(design).to_csv(out / "design.csv", index=False)
    pd.concat(comps).to_csv(out / "companions.csv", index=False)
    _S.update(splits=spl, cl=cl, units=us, q95=q95)
    tasks = [(cue, si, rep) for cue in CUES for si in range(len(SCEN)) for rep in range(args.reps)]
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(sim_task, tasks, chunksize=2)):
            res.append(r)
            if (i + 1) % 100 == 0:
                log(f"{i + 1} / {len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    Sm = pd.DataFrame(res)
    Sm.to_csv(out / "simulations.csv", index=False)
    summ = Sm.groupby(["cue", "scenario"]).agg(pass_rate=("pass_", "mean"), dC=("dC", "median"),
                                               reps=("rep", "size")).reset_index()
    summ.to_csv(out / "power.csv", index=False)
    pv = summ.pivot(index="cue", columns="scenario", values="pass_rate")
    dec = pd.DataFrame({"power_ratio0.5": pv["ratio0.5"], "type1": pv["null"], "power_ratio0.75": pv["ratio0.75"]})
    dec["decidable"] = (dec["power_ratio0.5"] >= 0.7) & (dec["type1"] <= 0.1)
    dec.reset_index().to_csv(out / "decision.csv", index=False)
    log("power\n" + summ.round(3).to_string(index=False))
    log("decision\n" + dec.round(3).to_string())
    log(f"power done {(time.time() - t0) / 60:.1f} min")


# ---- score ---------------------------------------------------------------------------------------------------------------

def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    units, cancers = load(args)
    if args.check:
        units = {c: {k: (Q.scramble(g, i) if k == "mal" else g) for k, g in f.items()} for i, (c, f) in enumerate(units.items())}
    dec = pd.read_csv(OUT / "power" / "decision.csv").set_index("cue")
    scores = pd.read_csv(OUT / "power" / "cue_scores.csv")
    spl = splits(scores, units, cancers)
    us = {c: Q.Unit(units[c]["mal"]) for c in cancers}
    rows, per = [], []
    n_perm = 200 if args.check else N_PERM
    for k, cue in enumerate(CUES):
        cl = sorted(spl[cue])
        ys = {c: us[c].adjusted(us[c].counts(BASE.genes)) for c in cl}
        obs, nul, p, w = null_and_obs(us, ys, spl[cue], cl, n_perm, np.random.default_rng([SEED, 7, k]))
        row = dict(cue=cue, cancers=len(cl), patients=int(w.sum()), dC=obs, p=p,
                   C_high=float(sum(wi * signed_coherence(ys[c][spl[cue][c][0] & spl[cue][c][1]], BASE) for wi, c in zip(w, cl)) / w.sum()),
                   C_low=float(sum(wi * signed_coherence(ys[c][spl[cue][c][0] & ~spl[cue][c][1]], BASE) for wi, c in zip(w, cl)) / w.sum()),
                   decidable=bool(dec.loc[cue, "decidable"]))
        for f, kind in enumerate(("matched", "responsive")):
            v = companions(us, spl[cue], cl, w, kind, 100 + 10 * k + f)
            row[f"{kind}_absq95"] = float(np.quantile(np.abs(v), 0.95))
            row[f"{kind}_pct"] = float(100 * np.mean(np.abs(v) < abs(obs)))
        rows.append(row)
        for c in cl:
            ok, hi = spl[cue][c]
            per.append(dict(cue=cue, cancer=c, n_high=int((ok & hi).sum()), n_low=int((ok & ~hi).sum()),
                            C_high=signed_coherence(ys[c][ok & hi], BASE), C_low=signed_coherence(ys[c][ok & ~hi], BASE)))
        log(f"{cue} done ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(rows)
    R = R.sort_values("p").reset_index(drop=True)
    m = len(R)
    R["p_holm"] = np.minimum(1, np.maximum.accumulate([(m - i) * p for i, p in enumerate(R.p)]))
    R["specific"] = (R.dC.abs() > R.matched_absq95) & (R.dC.abs() > R.responsive_absq95)
    R["role"] = R.cue.map({"hypoxia": "H495.1 primary", "mtorc1": "H495.2 secondary", "wnt": "H495.3 secondary"}).fillna("descriptive")
    R["pass"] = (R.p < 0.05) & R.specific & R.decidable  # registered: alpha 0.05 per test (p_holm descriptive)
    R.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 250)
    log("\n" + R.round(4).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=100)
    args = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    stage_power(args) if args.stage == "power" else stage_score(args)


if __name__ == "__main__":
    main()
