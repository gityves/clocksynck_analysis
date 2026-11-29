"""A444 Part A (registered in paper/docs/registered_experiments.md, "A444"): is the tumour clock less organised in TCGA
tumours whose cells have divided more (epiTOC2)?  Coherence C (`common.development`) of the 14 clock genes in the HIGH and
LOW epiTOC2 halves of each project, Delta = C_LOW - C_HIGH, tumour-weighted over projects with >= 40 tumours per group.

Units: primary tumours (one per patient, lowest barcode) with RNA-seq (recount3, `tcga_paired` builder) and HumanMethylation450
(A434 download); epiTOC2 and LUMP purity as A435 (same CpGs, formula and 20 % missing rule); within project epiTOC2 is
residualised on LUMP and split at the median.  Adjustment per group: stratum dummies (sequencing plate, collapsed to the tissue
source site and then to one pool where a plate / site has < 20 tumours in the project) and LUMP purity.

  prep   caches (every project): epiTOC2, LUMP, 14 clock-gene counts, the 200 matched + 200 responsive pseudo-clock sets of the
         project (seed [444, project index, 1 / 2]) and their genes' counts.  No clock statistic.  $SCCC_DATA/tcga_methylation/cache_a444
  power  BLIND to the clock genes of real tumours: group sizes, companion (non-clock) Delta on the real split, and simulations whose
         clock genes are first permuted per gene within stratum (+ uniform-phase clock, GTEx adult amplitudes x 0.75 LOW / x 0.375
         HIGH, binomial thinning).  Real clock-gene C is never computed.      -> output/a444/power/
           counts.csv  companions.csv  companion_sets.csv  replicates.csv  power.csv  decision.csv
  score  H444.1: Delta (14 genes; core loop beside), shuffle null of the epiTOC2 labels within project (1,000, same index in every
         project), companion Delta of both families, per-group C with its within-stratum permutation null.   NOT TO BE RUN before
         the power note is written.                                                     -> output/a444/score/

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A428_clock_levels_stress_cn/scripts/a444.py --stage power --jobs 6
"""
from __future__ import annotations

import argparse
import pickle
import sys
import time
import warnings
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from common import data as cdata  # noqa: E402
from common import development as dev  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output" / "a444"
A434 = HERE.parents[1] / "output" / "a434" / "power"
METH = DATA / "tcga_methylation"
RAW = METH / "raw"
CACHE = METH / "cache_a444"
PROJECTS = ["BRCA", "COAD", "ESCA", "KICH", "KIRC", "KIRP", "LIHC", "LUAD", "LUSC", "PRAD", "STAD", "THCA", "UCEC"]
BASE = cs.gtex()
GENES = list(BASE.genes)
SEED = 444
N_SET = 200
N_REP = 200
N_SHUF = 1000
MIN_GROUP = 40
MIN_STRATUM = 20
MAX_MISSING = 0.20
DTYPE = defaultdict(lambda: np.float32, {"sample": str})
SCENARIOS = [("registered", 0.75, 0.375), ("equal", 0.75, 0.75)]   # (name, LOW amplitude, HIGH amplitude), x adult waveform
KINDS = ("matched", "responsive")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def core_wf():
    """Core loop (A336 `core`): the waveform without the trio (the A401 `CORE`)."""
    sys.path.insert(0, str(HERE.parents[2] / "A336_two_readouts" / "scripts"))
    import a336_common as C  # noqa: E402
    return C.core(BASE)


# ---- prep: cache of every project --------------------------------------------------------------------------------------------

def meth_samples(p):
    import gzip
    with gzip.open(RAW / f"TCGA-{p}.HumanMethylation450.gz", "rt") as h:
        ids = np.array(h.readline().rstrip("\n").split("\t")[1:])
    return ids, ids[np.array([s[13:15] for s in ids]) == "01"]


def epi_lump(p):
    """epiTOC2 (A435: 2 * mean of (beta - beta0) / (delta (1 - beta0)) over kept CpGs) and LUMP (mean beta of kept CpGs / 0.85,
    clipped) of every sample of the project's matrix; probes with > 20 % missing are dropped."""
    epi = pd.read_csv(A434 / "probes_epiTOC2.csv")
    lump = pd.read_csv(A434 / "probes_LUMP.csv")
    probes = set(epi.probe) | set(lump.probe)
    parts = []
    for ch in pd.read_csv(RAW / f"TCGA-{p}.HumanMethylation450.gz", sep="\t", index_col=0, chunksize=30000, dtype=DTYPE):
        parts.append(ch[ch.index.isin(probes)])
    B = pd.concat(parts)
    ok = B.index[B.isna().mean(axis=1) <= MAX_MISSING]
    e = epi[epi.probe.isin(ok) & epi.kept]
    be = B.loc[e.probe.to_numpy()].to_numpy(np.float64)
    b0, dl = e.beta0.to_numpy()[:, None], e.delta.to_numpy()[:, None]
    tnsc = 2 * np.nanmean((be - b0) / (dl * (1 - b0)), axis=0)
    l = lump[lump.probe.isin(ok) & lump.kept]
    lp = np.nanmean(B.loc[l.probe.to_numpy()].to_numpy(np.float64), axis=0) / 0.85
    return pd.DataFrame(dict(epi=tnsc, lump=np.clip(lp, 0, 1)), index=B.columns), len(e), len(l)


def strata_of(barcodes) -> np.ndarray:
    """Plate of the sample (barcode field 6); a plate with < MIN_STRATUM tumours of the project is replaced by its tissue source
    site (field 2), a site with < MIN_STRATUM by one pool ("other")."""
    f = pd.Series(barcodes).str.split("-")
    plate, tss = f.str[5].to_numpy(), f.str[1].to_numpy()
    vp, vt = pd.Series(plate).value_counts(), pd.Series(tss).value_counts()
    out = np.where(pd.Series(plate).map(vp).to_numpy() >= MIN_STRATUM, plate,
                   np.where(pd.Series(tss).map(vt).to_numpy() >= MIN_STRATUM, tss, "other"))
    return out.astype(str)


def prep_project(k_p):
    k, p = k_p
    f = CACHE / f"{p}.pkl"
    if f.exists():
        return p, "cached"
    limit_threads(1)
    t0 = time.time()
    el, n_e, n_l = epi_lump(p)
    _, mt = meth_samples(p)
    b = cdata._builder("tcga_paired")
    s = b.samples_of(p)
    t = s[s.sample_type == "Primary Tumor"].sort_values("barcode").drop_duplicates("patient")
    t = t[t.barcode.str[:15].isin(set(mt))].reset_index(drop=True)
    ct = b.counts_of(p, t)
    depth = ct.sum(axis=1)
    clock = b.T.clock_columns(ct.columns)
    assert list(b.T.GENES) == GENES
    ct = ct.rename(columns=dict(zip(clock, GENES)))            # CIART carries its recount3 alias until here
    lm = dev.log_mean(ct, depth)
    sets = {kind: pseudo_waveforms(lm, N_SET, np.random.default_rng([SEED, k, j]), BASE, kind) for j, kind in enumerate(KINDS, 1)}
    used = sorted({g for v in sets.values() for w in v for g in w.genes})
    cnt = pd.concat([pd.DataFrame(ct[GENES].to_numpy(float), columns=GENES), ct[[g for g in used if g not in GENES]].reset_index(drop=True).astype(np.float32)], axis=1)
    obs = pd.DataFrame(dict(barcode=t.barcode.to_numpy(), depth=depth.to_numpy(float)))
    obs["id15"] = obs.barcode.str[:15]
    obs["epi"], obs["lump"] = el.loc[obs.id15, "epi"].to_numpy(), el.loc[obs.id15, "lump"].to_numpy()
    obs["stratum"] = strata_of(obs.barcode)
    with open(f, "wb") as h:
        pickle.dump(dict(obs=obs, counts=cnt, sets=sets, n_epi_cpg=n_e, n_lump_cpg=n_l), h)
    return p, f"{len(obs)} tumours, {time.time() - t0:.0f}s"


def stage_prep(args):
    CACHE.mkdir(exist_ok=True)
    todo = [(k, p) for k, p in enumerate(PROJECTS) if args.only is None or p in args.only]
    with Pool(min(args.jobs, 4)) as pool:   # genome-wide count matrices: at most 4 at a time
        for p, msg in pool.imap_unordered(prep_project, todo):
            log("prep", p, msg)


# ---- design -------------------------------------------------------------------------------------------------------------------

class Project:
    """One project: counts of the clock genes and of the pseudo sets' genes, strata, purity and the epiTOC2 split."""

    def __init__(self, p, k):
        z = pickle.load(open(CACHE / f"{p}.pkl", "rb"))
        o = z["obs"]
        ok = np.isfinite(o.epi.to_numpy()) & np.isfinite(o.lump.to_numpy())
        self.p, self.k = p, k
        self.obs = o[ok].reset_index(drop=True)
        self.cnt = z["counts"][ok].reset_index(drop=True)
        self.sets = z["sets"]
        self.n = len(self.obs)
        self.depth = self.obs.depth.to_numpy(float)
        self.lump = self.obs.lump.to_numpy(float)
        self.codes = pd.factorize(self.obs.stratum)[0]
        A = np.column_stack([np.ones(self.n), self.lump])
        r = self.obs.epi.to_numpy() - A @ np.linalg.lstsq(A, self.obs.epi.to_numpy(), rcond=None)[0]
        order = np.argsort(r, kind="stable")
        self.high = np.zeros(self.n, bool)
        self.high[order[self.n // 2:]] = True           # HIGH = upper half of the LUMP-residualised epiTOC2
        self.base = np.argsort(self.codes, kind="stable")
        self.groups = [np.flatnonzero(self.codes == c) for c in range(self.codes.max() + 1)]

    @property
    def n_high(self):
        return int(self.high.sum())

    @property
    def n_low(self):
        return self.n - self.n_high

    def enters(self):
        return min(self.n_high, self.n_low) >= MIN_GROUP

    def counts(self, genes):
        return self.cnt[list(genes)].to_numpy(float)

    def ylog(self, counts):
        return np.log((counts + 0.5) / self.depth[:, None])


def resid(y, codes, lump):
    """y (n x G) minus its regression on [1, LUMP, stratum dummies] (rows = one group); column means are zero afterwards."""
    present = np.unique(codes)
    cols = [np.ones(len(y)), lump - lump.mean()] + [(codes == c).astype(float) for c in present[1:]]
    M = np.column_stack(cols)
    Q, R = np.linalg.qr(M)
    d = np.abs(np.diag(R))
    if d.min() < 1e-9 * d.max():                          # rank-deficient group (e.g. LUMP constant): rank-safe route
        return y - M @ np.linalg.lstsq(M, y, rcond=None)[0]
    return y - Q @ (Q.T @ y)


def group_C(P: Project, ylog, rows, wf) -> float:
    return float(signed_coherence(resid(ylog[rows], P.codes[rows], P.lump[rows]), wf))


def delta_project(P: Project, ylog, high, wf) -> float:
    """C_LOW - C_HIGH of the log fractions `ylog` (n x G, columns in the waveform's order) for the group indicator `high`."""
    return group_C(P, ylog, np.flatnonzero(~high), wf) - group_C(P, ylog, np.flatnonzero(high), wf)


def pooled(vals, w):
    return sum(wi * v for wi, v in zip(w, vals)) / np.sum(w)


def pval(obs, null):
    return float((1 + np.sum(np.asarray(null) >= obs)) / (1 + len(null)))


def shuffled_high(P: Project, rng) -> np.ndarray:
    h = np.zeros(P.n, bool)
    h[rng.permutation(P.n)[:P.n_high]] = True
    return h


# ---- companions on the real split (non-clock genes) --------------------------------------------------------------------------

def companion_deltas(P: Project, n_set: int) -> dict:
    """{kind: Delta of each pseudo set} on the real split (the sets' genes are never clock genes)."""
    out = {}
    for kind in KINDS:
        v = []
        for w in P.sets[kind][:n_set]:
            y = P.ylog(P.counts(w.genes))
            v.append(delta_project(P, y, P.high, w))
        out[kind] = np.array(v)
    return out


# ---- simulation ---------------------------------------------------------------------------------------------------------------

_S = {}


def simulate(P: Project, scale_low: float, scale_high: float, rng) -> np.ndarray:
    """Clock-gene counts: log fraction of each gene permuted across tumours within stratum, then a clock of uniform random phase
    per tumour at the waveform's amplitudes x scale (LOW and HIGH group scales), binomial thinning."""
    frac = P.counts(GENES) / P.depth[:, None]
    G = frac.shape[1]
    pos = np.argsort(P.codes[:, None] + rng.random((P.n, G)), axis=0)
    idx = np.empty_like(pos)
    idx[P.base] = pos
    perm = np.round(frac[idx, np.arange(G)] * P.depth[:, None])
    out = np.empty_like(perm)
    for rows, r in ((np.flatnonzero(~P.high), scale_low), (np.flatnonzero(P.high), scale_high)):
        phi = rng.uniform(0, 2 * np.pi, len(rows))
        out[rows] = thin_clock(perm[rows], BASE.X, r * np.column_stack([np.cos(phi), np.sin(phi)]), rng) if r > 0 else perm[rows]
    return out


def sim_task(t):
    si, rep = t
    name, lo, hi = SCENARIOS[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    S = _S
    projs = S["projects"]
    ys, obs = [], []
    for P in projs:
        rng = np.random.default_rng([SEED, 5, si, rep, P.k])
        y = P.ylog(simulate(P, lo, hi, rng))
        ys.append(y)
        obs.append(delta_project(P, y, P.high, BASE))
    w = np.array([P.n for P in projs], float)
    D = float(pooled(obs, w))
    null = np.empty(S["n_shuf"])
    for b in range(S["n_shuf"]):
        d = [delta_project(P, y, shuffled_high(P, np.random.default_rng([SEED, 6, si, rep, b, P.k])), BASE) for P, y in zip(projs, ys)]
        null[b] = pooled(d, w)
    q = S["pq95"]
    return dict(scenario=name, rep=rep, Delta=D, p=pval(D, null), null_mean=float(null.mean()), null_q95=float(np.quantile(null, .95)),
                above_matched=bool(D > q["matched"]), above_responsive=bool(D > q["responsive"]),
                per_project=";".join(f"{P.p}:{o:.4f}" for P, o in zip(projs, obs)))


# ---- power --------------------------------------------------------------------------------------------------------------------

def load_projects(args):
    only = args.only or PROJECTS
    return [Project(p, k) for k, p in enumerate(PROJECTS) if p in only and (CACHE / f"{p}.pkl").exists()]


def counts_table(projs) -> pd.DataFrame:
    rows = []
    for P in projs:
        rows.append(dict(project=P.p, tumours_rna_and_methylation=P.n, n_high=P.n_high, n_low=P.n_low, strata=int(P.codes.max() + 1),
                         min_stratum_size=int(np.bincount(P.codes).min()), median_depth=float(np.median(P.depth)),
                         epitoc2_lump_cpgs=None, enters=P.enters()))
    return pd.DataFrame(rows)


def stage_power(args):
    out = OUT / ("power_smoke" if args.smoke else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    stage_prep(args)
    projs = load_projects(args)
    C = counts_table(projs)
    for i, P in enumerate(projs):
        z = pickle.load(open(CACHE / f"{P.p}.pkl", "rb"))
        C.loc[i, "epitoc2_lump_cpgs"] = f"{z['n_epi_cpg']}/{z['n_lump_cpg']}"
    C.to_csv(out / "counts.csv", index=False)
    log("counts\n" + C.to_string(index=False))
    projs = [P for P in projs if P.enters()]
    n_set = 20 if args.smoke else N_SET
    w = np.array([P.n for P in projs], float)
    # companion Delta on the real split (non-clock genes)
    rows, sets = [], {kind: [] for kind in KINDS}
    for P in projs:
        d = companion_deltas(P, n_set)
        for kind in KINDS:
            v = d[kind]
            sets[kind].append(v)
            rows.append(dict(project=P.p, family=kind, n=P.n, n_sets=len(v), median=np.median(v), q05=np.quantile(v, .05), q95=np.quantile(v, .95), max=v.max()))
        log(f"companions {P.p} ({(time.time() - t0) / 60:.1f} min)")
    pq = {}
    for kind in KINDS:
        pv = pooled(sets[kind], w)
        rows.append(dict(project="pooled", family=kind, n=int(w.sum()), n_sets=len(pv), median=np.median(pv), q05=np.quantile(pv, .05),
                         q95=np.quantile(pv, .95), max=pv.max()))
        pq[kind] = float(np.quantile(pv, .95))
        pd.DataFrame(dict(set=range(len(pv)), delta=pv)).assign(family=kind).to_csv(out / f"companion_sets_{kind}.csv", index=False)
    Cm = pd.DataFrame(rows)
    Cm.to_csv(out / "companions.csv", index=False)
    log("companions\n" + Cm[Cm.project == "pooled"].round(4).to_string(index=False))
    # simulations
    n_rep = 4 if args.smoke else N_REP
    _S.update(projects=projs, pq95=pq, n_shuf=100 if args.smoke else N_SHUF)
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
    Pw["n_projects"] = len(projs)
    Pw["n_tumours"] = int(w.sum())
    Pw["amplitude_low"] = Pw.scenario.map({s[0]: s[1] for s in SCENARIOS})
    Pw["amplitude_high"] = Pw.scenario.map({s[0]: s[2] for s in SCENARIOS})
    Pw["n_shuffles"] = _S["n_shuf"]
    Pw["companion_q95_matched"], Pw["companion_q95_responsive"] = pq["matched"], pq["responsive"]
    Pw.to_csv(out / "power.csv", index=False)
    pr = Pw.set_index("scenario")
    D = pd.DataFrame([dict(hypothesis="H444.1", pass_rate_registered=pr.loc["registered", "pass_rate"], scored=bool(pr.loc["registered", "pass_rate"] >= 0.8),
                           type1_pass_equal=pr.loc["equal", "pass_rate"], type1_p_lt_05_equal=pr.loc["equal", "p_lt_05"],
                           n_projects=len(projs), n_tumours=int(w.sum()), n_rep=n_rep, n_shuffles=_S["n_shuf"], n_sets=n_set)])
    D.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("power\n" + Pw.round(3).to_string(index=False) + "\ndecision\n" + D.T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


# ---- score (written, NOT run) -----------------------------------------------------------------------------------------------

def group_row(P: Project, wf, rows, n_perm, rng) -> dict:
    """Registered per-group L1 of the real clock genes: C of the group (stratum + LUMP adjusted) and its per-gene permutation null
    within stratum (the `development.coherence` null; the null draws are returned for pooling over projects)."""
    y = resid(P.ylog(P.counts(wf.genes))[rows], P.codes[rows], P.lump[rows])
    c = float(signed_coherence(y, wf))
    codes = P.codes[rows]
    base = np.argsort(codes, kind="stable")
    G = y.shape[1]
    null = np.empty(n_perm)
    for i in range(n_perm):
        pos = np.argsort(codes[:, None] + rng.random((len(y), G)), axis=0)
        idx = np.empty_like(pos)
        idx[base] = pos
        null[i] = signed_coherence(y[idx, np.arange(G)], wf)
    return dict(n=len(rows), C=c, p=pval(c, null), null_q95=float(np.quantile(null, .95)), _null=null)


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    dec = pd.read_csv(OUT / "power" / "decision.csv")
    scored = bool(dec.scored.iloc[0])
    projs = [P for P in load_projects(args) if P.enters()]
    w = np.array([P.n for P in projs], float)
    n_shuf = 50 if args.check else N_SHUF
    n_set = 10 if args.check else N_SET
    if args.check:   # code check: clock genes permuted within stratum, nothing real read
        for P in projs:
            rng = np.random.default_rng([SEED, 8, P.k])
            c = np.array(P.counts(GENES))
            for j in range(len(GENES)):
                for ix in P.groups:
                    c[ix, j] = c[rng.permutation(ix), j]
            P.cnt[GENES] = c
    core = core_wf()
    pc, rows = [], []
    nulls, obs = {}, {}
    for rd, wf in (("14", BASE), ("core", core)):
        ds = []
        for P in projs:
            y = P.ylog(P.counts(wf.genes))
            ds.append(delta_project(P, y, P.high, wf))
            for gname, r in (("LOW", np.flatnonzero(~P.high)), ("HIGH", np.flatnonzero(P.high))):
                pc.append(dict(project=P.p, readout=rd, group=gname, **group_row(P, wf, r, 100 if args.check else 1000, np.random.default_rng([SEED, 1, P.k]))))
                log(f"group {P.p} {rd} {gname} ({(time.time() - t0) / 60:.1f} min)")
        obs[rd] = float(pooled(ds, w))
        nulls[rd] = np.array([pooled([delta_project(P, P.ylog(P.counts(wf.genes)), shuffled_high(P, np.random.default_rng([SEED, 9, b, P.k])), wf)
                                      for P in projs], w) for b in range(n_shuf)])
        pp = pd.DataFrame(dict(project=[P.p for P in projs], readout=rd, delta=ds, n=w))
        pp["C_LOW"] = [x["C"] for x in pc if x["readout"] == rd and x["group"] == "LOW"]
        pp["C_HIGH"] = [x["C"] for x in pc if x["readout"] == rd and x["group"] == "HIGH"]
        pp.to_csv(out / f"per_project_delta_{rd}.csv", index=False)
        log(f"{rd} done ({(time.time() - t0) / 60:.1f} min)")
    comp = {kind: pooled([companion_deltas(P, n_set)[kind] for P in projs], w) for kind in KINDS}
    row = dict(hypothesis="H444.1" if scored else "descriptive (power)", n_projects=len(projs), n_tumours=int(w.sum()), Delta=obs["14"],
               p=pval(obs["14"], nulls["14"]), Delta_core=obs["core"], p_core=pval(obs["core"], nulls["core"]))
    for kind in KINDS:
        row[f"{kind}_q95"], row[f"{kind}_pct"] = float(np.quantile(comp[kind], .95)), float(100 * np.mean(comp[kind] < obs["14"]))
    row["clock_specific"] = bool(obs["14"] > row["matched_q95"] and obs["14"] > row["responsive_q95"])
    row["pass"] = bool(row["p"] < 0.05 and row["clock_specific"] and obs["14"] > 0)
    pd.DataFrame([row]).to_csv(out / "tests.csv", index=False)
    pg, pooled_rows = pd.DataFrame(pc), []
    for rd in ("14", "core"):
        for gname in ("LOW", "HIGH"):
            sub = pg[(pg.readout == rd) & (pg.group == gname)]
            ww = sub.n.to_numpy(float)
            Cp = float(pooled(sub.C.to_numpy(), ww))
            nl = pooled(list(sub._null), ww)
            pooled_rows.append(dict(readout=rd, group=gname, n_tumours=int(ww.sum()), C_pooled=Cp, p_perm=pval(Cp, nl), null_q95=float(np.quantile(nl, .95))))
    pd.DataFrame(pooled_rows).to_csv(out / "pooled_group.csv", index=False)
    pg.drop(columns="_null").to_csv(out / "per_group.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("tests\n" + pd.DataFrame([row]).round(4).T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("prep", "power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--smoke", action="store_true", help="4 replicates, 100 shuffles, 20 sets per family")
    ap.add_argument("--check", action="store_true", help="score code check: clock genes permuted, few permutations")
    ap.add_argument("--only", nargs="*", default=None, help="restrict to these projects (smoke test)")
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    {"prep": stage_prep, "power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
