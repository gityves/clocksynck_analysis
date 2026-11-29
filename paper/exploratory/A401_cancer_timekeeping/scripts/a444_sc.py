"""A444 Part B (registered in paper/docs/registered_experiments.md, "A444"): is the clock of the cancer cells less organised where
cells have evolved more (B1) or cycle more (B2)?  Single-compartment signed coherence C (`common.development`, `clocksync.decompose`)
across the patients of one cancer, Delta = C(LOW) - C(HIGH), pooled patient-weighted over cancers.

  B1  the A423 within-patient halves (`tumour:epi_low`, `tumour:epi_high`; split patients of `output/a423/power/patients.csv`, genome-wide
      pseudobulks of `output/a423/cache/split_*.parquet`); cancers with >= 10 split patients; adjustment: cohort x chemistry stratum
      dummies (`stratum` of the pseudobulk rows); null: the two halves of a patient swapped (each patient with probability 1/2, 1,000, the
      same index in every cancer); companions: 200 matched + 200 responsive pseudo-clock sets per cancer (seed [444, cancer index, 1 / 2],
      drawn on the cancer's pooled halves), Delta of each set, pooled q95.
  B2  patients split within cancer at the median share of cycling cancer cells (S or G2M score > 0, Tirosh genes, clock genes excluded);
      REQUIRES a per-patient table `output/a444/cache/cycling_fraction.csv` (donor, cancer, cycling_fraction) that does not exist: the
      per-cell scores are not cached anywhere (the A423 split cache and the A441 units are pseudobulks) and computing them means re-reading
      the raw cell matrices of every source.  The power and score code of B2 is therefore NOT RUN here (`decision.csv`: H444.3 not scored).

  power  BLIND to the clock genes of real halves: counts, companion (non-clock) Delta on the real split, simulations whose clock genes are
         first permuted per gene within stratum (independently in each half; + uniform-phase clock, GTEx adult amplitudes x 0.75 c_LOW /
         x 0.375 c_HIGH, binomial thinning).                                  -> output/a444/power/
           counts.csv  companions.csv  replicates.csv  power.csv  decision.csv
  score  H444.2 (B1) and, where the cycling table exists, H444.3 (B2); Holm over the scored hypotheses; core loop and per-half C with a
         within-stratum permutation null beside.  NOT TO BE RUN before the power note is written.      -> output/a444/score/

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a444_sc.py --stage power --jobs 6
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
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a401 as U  # noqa: E402
import a423 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from common import development as dev  # noqa: E402

OUT = U.OUT / "a444"
BASE, CORE, META = U.BASE, U.CORE, U.META
GENES = list(BASE.genes)
SEED = 444
MIN_SPLIT = 10
N_SET, N_REP, N_SHUF = 200, 200, 1000
KINDS = ("matched", "responsive")
SCENARIOS = [("registered", 0.75, 0.375), ("equal", 0.75, 0.75)]   # (name, c_LOW amplitude, c_HIGH amplitude) x adult waveform
log = W.log


# ---- data ---------------------------------------------------------------------------------------------------------------------

class Cancer:
    """Both halves of the split patients of one cancer: genome-wide counts of c_HIGH and c_LOW in the same patient order, strata, the
    residual maker of the stratum dummies and the pseudo-clock sets of the cancer."""

    def __init__(self, c, k, G: pd.DataFrame, make_sets=True):
        self.c, self.k = c, k
        h = G[G.compartment == W.HIGH].set_index("donor")
        l = G[G.compartment == W.LOW].set_index("donor")
        donors = sorted(set(h.index) & set(l.index))
        h, l = h.loc[donors], l.loc[donors]
        assert (h.stratum == l.stratum).all()
        self.donors, self.n = donors, len(donors)
        self.genes = pd.Index([g for g in h.columns if g not in META])
        self.cnt = {"HIGH": h[self.genes].to_numpy(np.float32), "LOW": l[self.genes].to_numpy(np.float32)}
        self.depth = {"HIGH": h.depth.to_numpy(float), "LOW": l.depth.to_numpy(float)}
        self.median_umi = {"HIGH": float(h.median_umi.median()), "LOW": float(l.median_umi.median())}
        self.stratum = h.stratum.astype(str).to_numpy()
        self.codes = pd.factorize(self.stratum)[0]
        self.base = np.argsort(self.codes, kind="stable")
        D = pd.get_dummies(pd.Series(self.stratum), drop_first=True).to_numpy(float).reshape(self.n, -1)
        D = D[:, np.ptp(D, 0) > 0] if D.size else D
        M = np.column_stack([np.ones(self.n), D])
        self.k_cov = M.shape[1]
        self.R = np.eye(self.n) - M @ np.linalg.pinv(M)
        self.groups = [np.flatnonzero(self.codes == j) for j in range(self.codes.max() + 1)]
        self.sets = {}
        if make_sets:
            both = pd.DataFrame(np.vstack([self.cnt["HIGH"], self.cnt["LOW"]]), columns=self.genes)
            lm = dev.log_mean(both, np.concatenate([self.depth["HIGH"], self.depth["LOW"]]))
            self.sets = {kind: pseudo_waveforms(lm, N_SET, np.random.default_rng([SEED, k, j]), BASE, kind) for j, kind in enumerate(KINDS, 1)}

    def counts(self, half, genes):
        return self.cnt[half][:, self.genes.get_indexer(list(genes))].astype(float)

    def ylog(self, half, genes):
        return np.log((self.counts(half, genes) + 0.5) / self.depth[half][:, None])

    def delta(self, yl, yh, w, flip=None) -> float:
        """C(LOW) - C(HIGH) of the adjusted log fractions; `flip`: patients whose two halves are swapped."""
        if flip is not None:
            yl, yh = np.where(flip[:, None], yh, yl), np.where(flip[:, None], yl, yh)
        cl, ch = (signed_coherence(self.R @ y, w) for y in (yl, yh))
        return float(cl - ch)


def load_cancers(args) -> list[Cancer]:
    P = pd.read_csv(W.OUT / "power" / "patients.csv", dtype={"patient": str})
    P["split"] = P.n_high.fillna(0).ge(W.MIN_HALF) & P.n_low.fillna(0).ge(W.MIN_HALF)
    per = P[P.split & P.cancer.notna()].groupby("cancer").donor.nunique()
    names = sorted(c for c in per.index if per[c] >= MIN_SPLIT)
    if args.only:
        names = [c for c in names if c in args.only]
    out = []
    for k, c in enumerate(sorted(c for c in per.index if per[c] >= MIN_SPLIT)):
        if c not in names:
            continue
        ok = set(P[P.split & (P.cancer == c)].donor)
        parts = []
        for src in sorted(set(P[P.split & (P.cancer == c)].source)):        # one source at a time, rows filtered on read
            s_ = W.load_split_rows(W.OUT / "cache", [src]).get(src)
            if s_ is not None:
                s_ = s_[s_.donor.isin(ok) & s_.compartment.isin([W.HIGH, W.LOW])]
                if len(s_):
                    parts.append(s_)
        genes = None
        for p in parts:
            g = {x for x in p.columns if x not in META}
            genes = g if genes is None else genes & g
        if not set(CORE.genes) | set(GENES) <= genes:
            log(f"{c}: clock genes missing in a source, skipped")
            continue
        G = pd.concat([p[META + sorted(genes)] for p in parts], ignore_index=True)
        out.append(Cancer(c, k, G))
        log(f"loaded {c}: {out[-1].n} split patients, {len(parts)} sources")
    return out


def pooled(vals, w):
    return sum(wi * v for wi, v in zip(w, vals)) / np.sum(w)


def pval(obs, null):
    return float((1 + np.sum(np.asarray(null) >= obs)) / (1 + len(null)))


def counts_table(cans) -> pd.DataFrame:
    return pd.DataFrame([dict(cancer=c.c, split_patients=c.n, strata=int(c.codes.max() + 1), median_depth_high=float(np.median(c.depth["HIGH"])),
                              median_depth_low=float(np.median(c.depth["LOW"])), median_umi_high=c.median_umi["HIGH"],
                              median_umi_low=c.median_umi["LOW"], genes=len(c.genes)) for c in cans])


# ---- companions on the real split (non-clock genes) ---------------------------------------------------------------------------

def companion_deltas(c: Cancer, n_set: int) -> dict:
    return {kind: np.array([c.delta(c.ylog("LOW", w.genes), c.ylog("HIGH", w.genes), w) for w in c.sets[kind][:n_set]]) for kind in KINDS}


# ---- simulation -----------------------------------------------------------------------------------------------------------------

_S = {}


def simulate_half(c: Cancer, half: str, scale: float, rng) -> np.ndarray:
    """Clock-gene log fractions of one half: counts permuted per gene across patients within stratum, uniform-phase clock at the
    waveform's amplitudes x `scale`, binomial thinning."""
    cnt = c.counts(half, GENES)
    frac = cnt / c.depth[half][:, None]
    G = frac.shape[1]
    pos = np.argsort(c.codes[:, None] + rng.random((c.n, G)), axis=0)
    idx = np.empty_like(pos)
    idx[c.base] = pos
    perm = np.round(frac[idx, np.arange(G)] * c.depth[half][:, None])
    if scale > 0:
        phi = rng.uniform(0, 2 * np.pi, c.n)
        perm = thin_clock(perm, BASE.X, scale * np.column_stack([np.cos(phi), np.sin(phi)]), rng)
    return np.log((perm + 0.5) / c.depth[half][:, None])


def sim_task(t):
    si, rep = t
    name, lo, hi = SCENARIOS[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _S
    cans = S["cancers"]
    ys, obs = [], []
    for c in cans:
        rng = np.random.default_rng([SEED, 5, si, rep, c.k])
        yl, yh = simulate_half(c, "LOW", lo, rng), simulate_half(c, "HIGH", hi, rng)
        ys.append((yl, yh))
        obs.append(c.delta(yl, yh, BASE))
    w = np.array([c.n for c in cans], float)
    D = float(pooled(obs, w))
    null = np.empty(S["n_shuf"])
    for b in range(S["n_shuf"]):
        null[b] = pooled([c.delta(yl, yh, BASE, np.random.default_rng([SEED, 6, si, rep, b, c.k]).random(c.n) < 0.5)
                          for c, (yl, yh) in zip(cans, ys)], w)
    q = S["pq95"]
    return dict(scenario=name, rep=rep, Delta=D, p=pval(D, null), null_mean=float(null.mean()), null_q95=float(np.quantile(null, .95)),
                above_matched=bool(D > q["matched"]), above_responsive=bool(D > q["responsive"]),
                per_cancer=";".join(f"{c.c}:{o:.4f}" for c, o in zip(cans, obs)))


# ---- power --------------------------------------------------------------------------------------------------------------------

def stage_power(args):
    out = OUT / ("power_smoke" if args.smoke else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cans = load_cancers(args)
    C = counts_table(cans)
    C["enters_b1"] = C.split_patients >= MIN_SPLIT
    C.to_csv(out / "counts.csv", index=False)
    log("counts\n" + C.to_string(index=False))
    n_set = 20 if args.smoke else N_SET
    w = np.array([c.n for c in cans], float)
    rows, sets = [], {kind: [] for kind in KINDS}
    for c in cans:
        d = companion_deltas(c, n_set)
        for kind in KINDS:
            v = d[kind]
            sets[kind].append(v)
            rows.append(dict(cancer=c.c, family=kind, n=c.n, n_sets=len(v), median=np.median(v), q05=np.quantile(v, .05), q95=np.quantile(v, .95), max=v.max()))
        log(f"companions {c.c} ({(time.time() - t0) / 60:.1f} min)")
    pq = {}
    for kind in KINDS:
        pv = pooled(sets[kind], w)
        rows.append(dict(cancer="pooled", family=kind, n=int(w.sum()), n_sets=len(pv), median=np.median(pv), q05=np.quantile(pv, .05),
                         q95=np.quantile(pv, .95), max=pv.max()))
        pq[kind] = float(np.quantile(pv, .95))
        pd.DataFrame(dict(set=range(len(pv)), delta=pv)).to_csv(out / f"companion_sets_{kind}.csv", index=False)
    Cm = pd.DataFrame(rows)
    Cm.to_csv(out / "companions.csv", index=False)
    log("companions\n" + Cm[Cm.cancer == "pooled"].round(4).to_string(index=False))
    n_rep = 4 if args.smoke else N_REP
    _S.update(cancers=cans, pq95=pq, n_shuf=100 if args.smoke else N_SHUF)
    tasks = [(si, r) for r in range(n_rep) for si in range(len(SCENARIOS))]
    res = []
    with Pool(args.jobs) as pool:
        for i, r in enumerate(pool.imap_unordered(sim_task, tasks, chunksize=1)):
            res.append(r)
            if (i + 1) % 10 == 0 or i + 1 == len(tasks):
                log(f"simulations {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(res).sort_values(["scenario", "rep"])
    R["pass"] = (R.p < 0.05) & R.above_matched & R.above_responsive
    R.to_csv(out / "replicates.csv", index=False)
    Pw = R.groupby("scenario").agg(n_rep=("rep", "size"), mean_Delta=("Delta", "mean"), sd_Delta=("Delta", "std"), p_lt_05=("p", lambda x: (x < .05).mean()),
                                   above_matched=("above_matched", "mean"), above_responsive=("above_responsive", "mean"), pass_rate=("pass", "mean")).reset_index()
    Pw["n_cancers"], Pw["n_patients"], Pw["n_shuffles"] = len(cans), int(w.sum()), _S["n_shuf"]
    Pw["amplitude_low"] = Pw.scenario.map({s[0]: s[1] for s in SCENARIOS})
    Pw["amplitude_high"] = Pw.scenario.map({s[0]: s[2] for s in SCENARIOS})
    Pw["companion_q95_matched"], Pw["companion_q95_responsive"] = pq["matched"], pq["responsive"]
    Pw.to_csv(out / "power.csv", index=False)
    pr = Pw.set_index("scenario")
    D = pd.DataFrame([
        dict(hypothesis="H444.2", part="B1", pass_rate_registered=pr.loc["registered", "pass_rate"], scored=bool(pr.loc["registered", "pass_rate"] >= 0.8),
             type1_pass_equal=pr.loc["equal", "pass_rate"], type1_p_lt_05_equal=pr.loc["equal", "p_lt_05"], n_cancers=len(cans), n_patients=int(w.sum()),
             n_rep=n_rep, n_shuffles=_S["n_shuf"], n_sets=n_set, note=""),
        dict(hypothesis="H444.3", part="B2", pass_rate_registered=np.nan, scored=False, n_cancers=0, n_patients=0,
             note="not assessable: per-cell S / G2M scores are not cached (A423 split cache and A441 units are pseudobulks); reported descriptively")])
    D.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("power\n" + Pw.round(3).to_string(index=False) + "\ndecision\n" + D.T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


# ---- score (written, NOT run) -----------------------------------------------------------------------------------------------

def half_rows(c: Cancer, wf, half, n_perm, rng) -> dict:
    """C of one half (stratum-adjusted) and its per-gene within-stratum permutation null."""
    y = c.R @ c.ylog(half, wf.genes)
    obs = float(signed_coherence(y, wf))
    null = np.empty(n_perm)
    G = y.shape[1]
    for i in range(n_perm):
        pos = np.argsort(c.codes[:, None] + rng.random((c.n, G)), axis=0)
        idx = np.empty_like(pos)
        idx[c.base] = pos
        null[i] = signed_coherence(y[idx, np.arange(G)], wf)
    return dict(C=obs, p=pval(obs, null), null_q95=float(np.quantile(null, .95)))


def scramble(c: Cancer, rng):
    """Code check: every clock gene of each half permuted across patients within stratum."""
    for half in ("HIGH", "LOW"):
        for g in set(GENES) | set(CORE.genes):
            j = c.genes.get_loc(g)
            for ix in c.groups:
                c.cnt[half][ix, j] = c.cnt[half][rng.permutation(ix), j]


def b2_units(args):
    """B2 groups: patients of each cancer (A441 cancer-cell pseudobulks) split at the median cycling fraction; needs the cycling table."""
    f = OUT / "cache" / "cycling_fraction.csv"
    if not f.exists():
        return None
    import a441 as V
    units, _ = V.load_units(args)
    cf = pd.read_csv(f)
    return units, cf, V


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    dec = pd.read_csv(OUT / "power" / "decision.csv").set_index("hypothesis")
    cans = load_cancers(args)
    n_shuf, n_set, n_perm = (50, 10, 100) if args.check else (N_SHUF, N_SET, 1000)
    if args.check:
        for c in cans:
            scramble(c, np.random.default_rng([SEED, 8, c.k]))
    w = np.array([c.n for c in cans], float)
    per, obs, nulls = [], {}, {}
    for rd, wf in (("14", BASE), ("core", CORE)):
        ds = []
        for c in cans:
            yl, yh = c.ylog("LOW", wf.genes), c.ylog("HIGH", wf.genes)
            ds.append(c.delta(yl, yh, wf))
            rl, rh = half_rows(c, wf, "LOW", n_perm, np.random.default_rng([SEED, 1, c.k])), half_rows(c, wf, "HIGH", n_perm, np.random.default_rng([SEED, 2, c.k]))
            per.append(dict(cancer=c.c, readout=rd, n=c.n, C_LOW=rl["C"], p_LOW=rl["p"], C_HIGH=rh["C"], p_HIGH=rh["p"], Delta=ds[-1]))
        obs[rd] = float(pooled(ds, w))
        nulls[rd] = np.array([pooled([c.delta(c.ylog("LOW", wf.genes), c.ylog("HIGH", wf.genes), wf,
                                              np.random.default_rng([SEED, 9, b, c.k]).random(c.n) < 0.5) for c in cans], w) for b in range(n_shuf)])
        log(f"{rd} done ({(time.time() - t0) / 60:.1f} min)")
    comp = {kind: pooled([companion_deltas(c, n_set)[kind] for c in cans], w) for kind in KINDS}
    scored = bool(dec.loc["H444.2", "scored"])
    row = dict(hypothesis="H444.2" if scored else "descriptive (power)", status="scored" if scored else "descriptive", part="B1", n_cancers=len(cans), n_patients=int(w.sum()), Delta=obs["14"],
               p=pval(obs["14"], nulls["14"]), Delta_core=obs["core"], p_core=pval(obs["core"], nulls["core"]))
    for kind in KINDS:
        row[f"{kind}_q95"], row[f"{kind}_pct"] = float(np.quantile(comp[kind], .95)), float(100 * np.mean(comp[kind] < obs["14"]))
    row["clock_specific"] = bool(obs["14"] > row["matched_q95"] and obs["14"] > row["responsive_q95"])
    row["pass"] = bool(row["p"] < 0.05 and row["clock_specific"] and obs["14"] > 0)
    rows = [row]
    b2 = b2_units(args) if bool(dec.loc["H444.3", "scored"]) else None
    if bool(dec.loc["H444.3", "scored"]) and b2 is None:
        raise SystemExit("H444.3 is scored in decision.csv but output/a444/cache/cycling_fraction.csv is missing")
    if b2 is not None:   # B2: Delta = C(low cycling) - C(high cycling) over cancers with >= 10 patients, labels shuffled within cancer
        units, cf, V = b2
        r2 = score_b2(units, cf, V, n_shuf, n_set)
        rows.append(r2)
    T = pd.DataFrame(rows)
    sc = T[T.hypothesis.str.startswith("H444")]
    if len(sc):
        T.loc[sc.index, "p_holm"] = dev.holm(sc.p.to_numpy())
        T.loc[sc.index, "holds"] = [bool(r.p_holm < 0.05 and r.clock_specific and r.Delta > 0) for r in sc.itertuples()]
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("tests\n" + T.round(4).T.to_string() + "\nper cancer\n" + pd.DataFrame(per).round(3).to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


def score_b2(units, cf, V, n_shuf, n_set) -> dict:
    """B2 (written, not run): per cancer with >= 10 patients having a cycling fraction, patients split at the median; C of each group
    on the A441 Unit machinery (stratum adjustment), pooled Delta with the labels shuffled within cancer (same index across cancers),
    companions as in A441 (sets drawn on the cancer's whole unit, set j shared across cancers)."""
    cancers, parts = [], []
    for c, f in sorted(units.items()):
        m = f.get("mal")
        d = cf[cf.cancer == c].set_index("donor").cycling_fraction
        if m is None or m.donor.isin(d.index).sum() < 10:
            continue
        m = m[m.donor.isin(d.index)].reset_index(drop=True)
        x = d.loc[m.donor].to_numpy()
        hi = x > np.median(x)
        cancers.append(c)
        parts.append((V.Unit(m), hi))
    w = np.array([u.n for u, _ in parts], float)

    def dl(u, hi, wf, y_all=None):
        y = u.adjusted(u.counts(wf.genes))
        return float(signed_coherence(y[~hi] - y[~hi].mean(0), wf) - signed_coherence(y[hi] - y[hi].mean(0), wf))
    # note: groups are adjusted jointly (stratum dummies of the whole cancer) then split; the registered design adjusts per group
    obs = float(pooled([dl(u, hi, BASE) for u, hi in parts], w))
    null = np.array([pooled([dl(u, np.random.default_rng([SEED, 11, b, i]).permutation(hi), BASE) for i, (u, hi) in enumerate(parts)], w) for b in range(n_shuf)])
    comp = {}
    for j, kind in enumerate(KINDS, 1):
        per = []
        for i, (u, hi) in enumerate(parts):
            ws = pseudo_waveforms(u.log_mean(), n_set, np.random.default_rng([SEED, 20 + i, j]), BASE, kind)
            per.append(np.array([dl(u, hi, wset) for wset in ws]))
        comp[kind] = pooled(per, w)
    row = dict(hypothesis="H444.3", part="B2", n_cancers=len(parts), n_patients=int(w.sum()), Delta=obs, p=pval(obs, null))
    for kind in KINDS:
        row[f"{kind}_q95"], row[f"{kind}_pct"] = float(np.quantile(comp[kind], .95)), float(100 * np.mean(comp[kind] < obs))
    row["clock_specific"] = bool(obs > row["matched_q95"] and obs > row["responsive_q95"])
    row["pass"] = bool(row["p"] < 0.05 and row["clock_specific"] and obs > 0)
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--smoke", action="store_true", help="4 replicates, 100 shuffles, 20 sets per family")
    ap.add_argument("--check", action="store_true", help="score code check: clock genes permuted, few permutations")
    ap.add_argument("--only", nargs="*", default=None, help="restrict to these cancers (smoke test)")
    ap.add_argument("--genome-jobs", type=int, default=2)
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
