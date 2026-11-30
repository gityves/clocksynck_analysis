"""A454 (registered in `paper/docs/registered_experiments.md`): is the lung's large own clock term an agonal (ventilation)
artefact, and does it move with a local signalling programme?

GTEx periphery (A104 / A294b pipeline: every tissue an anchor, leave-one-out host, 14 genes). Two arms of donors matched
1:1 on exact age, ischaemic time and donor-median RIN, exact on sex: fast deaths (Hardy 1-2) and ventilator cases (Hardy 0).
Per arm and tissue lr = log(2 psi_clock / median over 100 matched pseudo-clock sets of 2 psi); lung excess
E = lr_lung - median over tissues of lr.

  power  matching, balance, counts; companion fits of both arms; fast-arm clock fit and 200 bootstraps (the fast arm is a
         matched subset of A294's donors, not blind); lung companion residual-score correlations (non-clock).
         No ventilator-arm clock value and no clock residual-score relation.     -> output/a454/power/
  score  H454.1 (Delta_E = E_vent - E_fast, 90 % bootstrap interval), H454.2 (rho of the residual clock-state size with the
         glucocorticoid and immediate-early scores, lung against its companions and the other tissues), sensitivities
         (ventilation duration halves, lung macrophage score halves).  `--check` scrambles the clock genes (within tissue,
         per gene, across donors) and runs the path at reduced sizes; `--go` is the one registered run.
                                                                                 -> output/a454/score[_check]/
Controlled access (GTEx phenotypes, time of death): aggregates only; no donor identifier or per-donor row is written.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/lung_local_input/scripts/a454.py --stage power --jobs 6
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
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "results" / "figure_2" / "scripts" / "backbone"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

import clocksync as cs  # noqa: E402
import compute_oscillator_gtex as A104  # noqa: E402
from clocksync._core.controls import IMMEDIATE_EARLY  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.deviation import states  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from common import gtex  # noqa: E402
from common.paths import GTEX_PHENOTYPES  # noqa: E402

OUT = HERE.parents[1] / "output" / "a454"
SEED = 454
META = ["donor", "compartment", "depth"]
LUNG = "Lung"
ARMS = {"fast": (1, 2), "vent": (0,)}
MIN_DONORS, N_SETS, N_BOOT, N_HALVES = 40, 100, 200, 20
GR = ["FKBP5", "TSC22D3", "ZBTB16", "KLF15", "DDIT4"]  # A136
IEG = [g for g in IMMEDIATE_EARLY if g not in ("CYR61",)]  # CCN1 is the current symbol of CYR61
MACRO = ["MARCO", "MSR1", "FABP4", "C1QA", "C1QB", "MRC1"]
ATTRIBUTES = GTEX_PHENOTYPES / "phs000424.v8.pht002743.v8.p2.c1.GTEx_Sample_Attributes.GRU.txt"
COVS = ["age", "ischaemic_h", "rin"]
DELTA_DETECT, DELTA_MAX = 0.57, 0.30
S = {}


def log(msg):
    print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}", flush=True)


# ---- data and matching ---------------------------------------------------------------------------------------------------------

def load():
    """Periphery pseudobulk of Hardy 0-2 donors, all genes, and the donor covariate table (in memory only)."""
    import anndata as ad
    a = ad.read_h5ad(gtex.LABELLED, backed="r")
    genes = list(a.var_names)
    samp = pd.DataFrame({"donor": a.obs.subject.astype(str).to_numpy(), "compartment": a.obs.tissue.astype(str).to_numpy(),
                         "SAMPID": a.obs_names.astype(str)}).drop_duplicates(["donor", "compartment"])
    a.file.close()
    pb, donors = gtex.load(hardy=(0, 1, 2), genes=genes)
    keep = ~pb.compartment.str.startswith("Brain")
    pb = pb[keep].reset_index(drop=True)
    att = pd.read_csv(ATTRIBUTES, sep="\t", comment="#", low_memory=False, usecols=["SAMPID", "SMRIN"])
    rin = samp.merge(att, on="SAMPID", how="left").set_index(["donor", "compartment"]).SMRIN.astype(float)
    rin = rin.reindex(pd.MultiIndex.from_frame(pb[["donor", "compartment"]])).groupby(level=0).median()
    ph = gtex.phenotypes(["AGE", "DTHVNTD"])
    donors = donors.join(ph.rename(columns={"AGE": "age_exact", "DTHVNTD": "vent_h"}))
    donors["age"] = donors.age_exact.astype(float)
    donors["rin"] = rin.reindex(donors.index)
    n_t = pb.groupby("donor").compartment.nunique()
    donors = donors[donors.index.isin(n_t.index[n_t >= 2])]
    return pb, donors


def match(a: pd.DataFrame, b: pd.DataFrame, caliper: float) -> list[tuple[str, str]]:
    """1:1 pairs (a donor, b donor) without replacement: exact on sex, each covariate within `caliper` pooled SDs, globally
    nearest Mahalanobis pairs first (deterministic)."""
    x = pd.concat([a, b])[COVS].astype(float)
    sd = x.std().to_numpy()
    Vi = np.linalg.pinv(np.cov(x.to_numpy().T))
    pairs = []
    for sex in (0.0, 1.0):
        A_, B_ = a[a.male == sex].dropna(subset=COVS), b[b.male == sex].dropna(subset=COVS)
        if A_.empty or B_.empty:
            continue
        XA, XB = A_[COVS].to_numpy(float), B_[COVS].to_numpy(float)
        D = XA[:, None, :] - XB[None, :, :]
        d2 = np.einsum("ijk,kl,ijl->ij", D, Vi, D)
        d2[(np.abs(D) > caliper * sd).any(2)] = np.inf
        order = np.dstack(np.unravel_index(np.argsort(d2, axis=None), d2.shape))[0]
        ua, ub = set(), set()
        for i, j in order:
            if not np.isfinite(d2[i, j]):
                break
            if i in ua or j in ub:
                continue
            ua.add(i), ub.add(j)
            pairs.append((A_.index[i], B_.index[j]))
    return pairs


def smd(x, y):
    return float((np.mean(x) - np.mean(y)) / np.sqrt((np.var(x, ddof=1) + np.var(y, ddof=1)) / 2))


def balance(donors, pairs) -> pd.DataFrame:
    a, b = [p[0] for p in pairs], [p[1] for p in pairs]
    return pd.DataFrame([dict(variable=v, smd=smd(donors.loc[a, v].astype(float), donors.loc[b, v].astype(float))) for v in COVS + ["male"]])


def arms(pb, donors):
    """Matched arms (first caliper passing the balance gate) -> ({arm: donor list}, balance table, caliper)."""
    F = donors[donors.hardy.isin(ARMS["fast"])]
    V = donors[donors.hardy.isin(ARMS["vent"])]
    for cal in (0.5, 0.25):
        pairs = match(F, V, cal)
        bal = balance(donors, pairs).assign(caliper=cal, n_pairs=len(pairs))
        if (bal.smd.abs() <= 0.1).all():
            return {"fast": [p[0] for p in pairs], "vent": [p[1] for p in pairs]}, bal, cal
    return {"fast": [p[0] for p in pairs], "vent": [p[1] for p in pairs]}, bal, None


def arm_table(pb, members, tissues):
    t = pb[pb.donor.isin(members) & pb.compartment.isin(tissues)]
    n = t.groupby("donor").compartment.transform("size")
    return t[n >= 2].reset_index(drop=True)


def common_tissues(pb, A):
    n = {k: pb[pb.donor.isin(v)].groupby("compartment").donor.nunique() for k, v in A.items()}
    return sorted(set(n["fast"].index[n["fast"] >= MIN_DONORS]) & set(n["vent"].index[n["vent"] >= MIN_DONORS]))


def log_mean(t):
    genes = [c for c in t.columns if c not in META]
    x = t[genes].to_numpy(np.float32)
    lm = pd.Series(np.log((x / t.depth.to_numpy(float)[:, None]).mean(0) + 1e-12), index=genes)
    return lm[x.mean(0) >= 1]


def scramble(t, genes, seed):
    """Code check: each clock gene permuted across donors within tissue."""
    t = t.copy()
    rng = np.random.default_rng([SEED, 8, seed])
    for _, ix in t.groupby("compartment").indices.items():
        for g in genes:
            t.iloc[ix, t.columns.get_loc(g)] = t[g].to_numpy()[rng.permutation(ix)]
    return t


# ---- fits ----------------------------------------------------------------------------------------------------------------------

def per_tissue(t, w, rng=None):
    ds = cs.Dataset(t[META + list(w.genes)], anchors=sorted(t.compartment.unique()), waveform=w)
    if rng is not None:
        ds = ds.resample(rng)
    return A104.per_tissue(ds).psi * 2


def own_task(args):
    """(arm, label, own Series) for one fit: the clock or a set, optionally a bootstrap replicate or a lung-row subset."""
    arm, label, w, boot, lung_keep = args
    limit_threads(1)
    warnings.filterwarnings("ignore")
    t = S["tab"][arm]
    if lung_keep is not None:
        t = t[(t.compartment != LUNG) | t.donor.isin(lung_keep)]
    try:
        return arm, label, per_tissue(t, w, np.random.default_rng([SEED, 3, {"fast": 0, "vent": 1}[arm], boot]) if boot is not None else None)
    except Exception as e:  # noqa: BLE001
        return arm, label, f"{type(e).__name__}: {e}"[:200]


def excess(own: pd.Series, floor: pd.Series) -> tuple[float, pd.Series]:
    lr = np.log(own / floor.reindex(own.index)).dropna()
    return float(lr[LUNG] - lr.median()), lr


# ---- residual clock state vs local scores (H454.2) ---------------------------------------------------------------------------------

def scores(t):
    """Per (donor, tissue) GR, immediate-early and macrophage scores: mean of within-tissue z-scored log CPM."""
    out = {}
    for name, genes in (("GR", GR), ("IEG", IEG), ("macro", MACRO)):
        g = [x for x in genes if x in t.columns]
        y = np.log((t[g].to_numpy(float) + 0.5) / t.depth.to_numpy(float)[:, None] * 1e6)
        y = pd.DataFrame(y, columns=g).groupby(t.compartment.to_numpy()).transform(lambda c: (c - c.mean()) / c.std(ddof=1))
        out[name] = y.mean(1).to_numpy()
    return pd.DataFrame(out, index=pd.MultiIndex.from_frame(t[["donor", "compartment"]]))


def residual_size(t, w, tissue) -> pd.Series:
    """|beta - z f|^2 per donor of `tissue`: its clock-plane state minus the complex regression on the leave-one-out host."""
    others = sorted(set(t.compartment) - {tissue})
    ds = cs.Dataset(t[META + list(w.genes)], anchors=others, waveform=w)
    h = ds.host()
    f = pd.Series(h.x.to_numpy() + 1j * h.y.to_numpy(), index=h.index.astype(str))
    b = states(t[t.compartment == tissue][META + list(w.genes)], w).xs(tissue, level="compartment")
    d = b.index.intersection(f.index)
    b, f = b[d].to_numpy(), f[d].to_numpy()
    z = np.sum(b * np.conj(f)) / np.sum(np.abs(f) ** 2)
    return pd.Series(np.abs(b - z * f) ** 2, index=d)


def rho_task(args):
    arm, label, w, tissue = args
    limit_threads(1)
    warnings.filterwarnings("ignore")
    t, sc = S["tab"][arm], S["scores"][arm]
    try:
        r = residual_size(t, w, tissue)
        s = sc.xs(tissue, level="compartment").reindex(r.index)
        return [dict(arm=arm, label=label, tissue=tissue, score=k, n=int(s[k].notna().sum()),
                     rho=float(spearmanr(r, s[k], nan_policy="omit").statistic)) for k in ("GR", "IEG")]
    except Exception as e:  # noqa: BLE001
        return [dict(arm=arm, label=label, tissue=tissue, error=f"{type(e).__name__}: {e}"[:200])]


# ---- stages --------------------------------------------------------------------------------------------------------------------

def setup(check=False):
    t0 = time.time()
    pb, donors = load()
    A, bal, cal = arms(pb, donors)
    tissues = common_tissues(pb, A)
    tab = {k: arm_table(pb, v, tissues) for k, v in A.items()}
    wf = cs.gtex()
    sets = {}
    for i, k in enumerate(ARMS):
        sets[k] = pseudo_waveforms(log_mean(tab[k]), 10 if check else N_SETS, np.random.default_rng([SEED, i, 1]), wf, kind="matched")
    keep = sorted(set(wf.genes) | {g for v in sets.values() for w in v for g in w.genes}
                  | {g for g in GR + IEG + MACRO if g in pb.columns})
    tab = {k: v[META + keep].copy() for k, v in tab.items()}
    if check:
        tab = {k: scramble(v, list(wf.genes), i) for i, (k, v) in enumerate(tab.items())}
    log(f"setup: {len(tissues)} tissues, pairs {len(A['fast'])}, caliper {cal}, {time.time() - t0:.0f} s")
    return pb, donors, A, bal, cal, tissues, tab, wf, sets


def run(pool, fn, tasks):
    return list(pool.imap_unordered(fn, tasks))


def floors(res, arm):
    own = pd.DataFrame({lab: o for a, lab, o in res if a == arm and isinstance(o, pd.Series) and lab.startswith("set")})
    return own.median(1), own.shape[1]


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    pb, donors, A, bal, cal, tissues, tab, wf, sets = setup()
    n = pd.DataFrame({k: tab[k].groupby("compartment").donor.nunique() for k in ARMS})
    n.index.name = "tissue"
    n.to_csv(out / "counts.csv")
    bal.to_csv(out / "balance.csv", index=False)
    S.update(tab=tab, scores={k: scores(v) for k, v in tab.items()})
    tasks = [(k, f"set{j}", w, None, None) for k in ARMS for j, w in enumerate(sets[k])]
    tasks += [("fast", "clock", wf, None, None)] + [("fast", f"boot{b}", wf, b, None) for b in range(N_BOOT)]
    t0 = time.time()
    with Pool(args.jobs) as pool:
        res = run(pool, own_task, tasks)
        log(f"own fits {len(res)} ({(time.time() - t0) / 60:.1f} min)")
        rho = [r for rr in run(pool, rho_task, [(k, f"set{j}", w, LUNG) for k in ARMS for j, w in enumerate(sets[k])]) for r in rr]
    log(f"companion residual rho ({(time.time() - t0) / 60:.1f} min)")
    fl = {}
    for k in ARMS:
        fl[k], m = floors(res, k)
        fl[k].rename("own_matched_median").to_frame().assign(n_sets=m).to_csv(out / f"floor_{k}.csv")
    own = {lab: o for a, lab, o in res if a == "fast" and isinstance(o, pd.Series) and not lab.startswith("set")}
    E_fast = excess(own["clock"], fl["fast"])[0]
    Eb = np.array([excess(o, fl["fast"])[0] for lab, o in own.items() if lab.startswith("boot")])
    np.save(out / "E_fast_boot.npy", Eb)
    se_f = float(np.std(Eb, ddof=1))
    se_v = se_f * np.sqrt(n.loc[LUNG, "fast"] / n.loc[LUNG, "vent"])
    se_d = float(np.hypot(se_f, se_v))
    from scipy.stats import norm
    power = float(norm.cdf(DELTA_DETECT / se_d - 1.645))
    delta = float(np.ceil(2.93 * se_d * 100) / 100)
    R = pd.DataFrame(rho)
    R.to_csv(out / "companion_rho_lung.csv", index=False)
    band = R.dropna(subset=["rho"]).groupby(["arm", "score"]).rho.describe(percentiles=[.05, .5, .95])
    band.to_csv(out / "companion_rho_band.csv")
    dec = pd.DataFrame([dict(caliper=cal, balanced=cal is not None, n_pairs=len(A["fast"]), n_tissues=len(tissues),
                             lung_fast=int(n.loc[LUNG, "fast"]), lung_vent=int(n.loc[LUNG, "vent"]), E_fast=E_fast,
                             se_E_fast=se_f, se_E_vent=se_v, se_Delta_E=se_d, power_H1=power, delta=delta,
                             H1_scored=bool(power >= 0.8 and cal is not None), equivalence_read=bool(delta <= DELTA_MAX),
                             H2_scored=bool(n.loc[LUNG, "fast"] >= 60))])
    dec.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 220)
    log("balance\n" + bal.round(3).to_string(index=False) + "\ncounts\n" + n.to_string() + "\ndecision\n" + dec.round(4).T.to_string()
        + "\nlung companion rho\n" + band.round(3).to_string())


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    pw = OUT / "power"
    dec = pd.read_csv(pw / "decision.csv").iloc[0]
    pb, donors, A, bal, cal, tissues, tab, wf, sets = setup(check=args.check)
    nb = 5 if args.check else N_BOOT
    S.update(tab=tab, scores={k: scores(v) for k, v in tab.items()})
    fl = {k: pd.read_csv(pw / f"floor_{k}.csv", index_col=0).own_matched_median for k in ARMS}
    # sensitivity subsets (aggregates only): lung donors by macrophage score; ventilator cases by ventilation duration
    sc_l = {k: S["scores"][k].xs(LUNG, level="compartment").macro for k in ARMS}
    low = {k: list(s.index[s <= s.median()]) for k, s in sc_l.items()}
    rng = np.random.default_rng([SEED, 7])
    halves = {k: [list(rng.choice(s.index, len(low[k]), replace=False)) for _ in range(3 if args.check else N_HALVES)] for k, s in sc_l.items()}
    V = donors.loc[[d for d in A["vent"] if d in donors.index]]
    V = V[V.vent_h.notna()]
    short, long_ = V[V.vent_h <= V.vent_h.median()], V[V.vent_h > V.vent_h.median()]
    vp = match(short, long_, 0.5)
    tasks = [(k, "clock", wf, None, None) for k in ARMS] + [(k, f"boot{b}", wf, b, None) for k in ARMS for b in range(nb)]
    tasks += [(k, "macro_low", wf, None, low[k]) for k in ARMS] + [(k, f"half{j}", wf, None, h) for k in ARMS for j, h in enumerate(halves[k])]
    S["tab"] = {"short": tab["vent"][tab["vent"].donor.isin([p[0] for p in vp])],
                "long": tab["vent"][tab["vent"].donor.isin([p[1] for p in vp])], **tab}
    t0 = time.time()
    with Pool(args.jobs) as pool:
        res = run(pool, own_task, tasks)
        log(f"own fits {len(res)} ({(time.time() - t0) / 60:.1f} min)")
        dur = run(pool, own_task, [("short", "clock", wf, None, None), ("long", "clock", wf, None, None)])
        log(f"duration fits ({(time.time() - t0) / 60:.1f} min)")
        rtasks = [(k, "clock", wf, t) for k in ARMS for t in tissues] + [(k, "clock_noPER12", wf.drop(["PER1", "PER2"]), LUNG) for k in ARMS]
        rho = [r for rr in run(pool, rho_task, rtasks) for r in rr]
    log(f"residual rho ({(time.time() - t0) / 60:.1f} min)")
    own = {(a, lab): o for a, lab, o in res if isinstance(o, pd.Series)}
    errs = [(a, lab, o) for a, lab, o in res if not isinstance(o, pd.Series)]
    # H454.1
    E, LR = {}, {}
    for k in ARMS:
        E[k], LR[k] = excess(own[(k, "clock")], fl[k])
    Eb = {k: np.array([excess(own[(k, f"boot{b}")], fl[k])[0] if (k, f"boot{b}") in own else np.nan for b in range(nb)]) for k in ARMS}
    dEb = Eb["vent"] - Eb["fast"]
    dE = E["vent"] - E["fast"]
    lo, hi = np.nanquantile(dEb, [.05, .95])
    rank = {k: int(LR[k].rank(ascending=False)[LUNG]) for k in ARMS}
    h1 = dict(hypothesis="H454.1", scored=bool(dec.H1_scored), E_fast=E["fast"], E_vent=E["vent"], Delta_E=dE, lo90=lo, hi90=hi,
              delta=float(dec.delta), equivalence_read=bool(dec.equivalence_read), n_boot=int(np.isfinite(dEb).sum()),
              lung_lr_fast=float(LR["fast"][LUNG]), lung_lr_vent=float(LR["vent"][LUNG]), lung_rank_fast=rank["fast"],
              lung_rank_vent=rank["vent"], n_tissues=len(LR["fast"]), PASS_agonal=bool(lo > 0),
              equivalent=bool(dec.equivalence_read and -dec.delta < lo and hi < dec.delta))
    tis = pd.DataFrame({f"lr_{k}": LR[k] for k in ARMS}).rename_axis("tissue")
    tis.to_csv(out / "tissues.csv")
    # sensitivities
    sens = []
    for k in ARMS:
        el = excess(own[(k, "macro_low")], fl[k])[0]
        eh = np.array([excess(own[(k, f"half{j}")], fl[k])[0] for j in range(len(halves[k])) if (k, f"half{j}") in own])
        sens.append(dict(sensitivity="lung low-macrophage half", arm=k, n_lung=len(low[k]), E=el, random_halves_median=float(np.median(eh)),
                         random_halves_q05=float(np.quantile(eh, .05)), random_halves_q95=float(np.quantile(eh, .95))))
    for lab, (a, _, o) in zip(("short", "long"), dur):
        if isinstance(o, pd.Series):
            sens.append(dict(sensitivity="ventilation duration half", arm=lab, n_pairs=len(vp), E=excess(o, fl["vent"])[0]))
    pd.DataFrame(sens).to_csv(out / "sensitivity.csv", index=False)
    # H454.2
    R = pd.DataFrame(rho)
    R.to_csv(out / "rho_tissues.csv", index=False)
    C = pd.read_csv(pw / "companion_rho_lung.csv").dropna(subset=["rho"])
    rows = []
    for k in ARMS:
        for s in ("GR", "IEG"):
            r = R[(R.arm == k) & (R.score == s) & (R.label == "clock")]
            lung = float(r[r.tissue == LUNG].rho.iloc[0])
            c = C[(C.arm == k) & (C.score == s)].rho.to_numpy()
            rows.append(dict(arm=k, score=s, lung_rho=lung, n_lung=int(r[r.tissue == LUNG].n.iloc[0]),
                             tissue_median_rho=float(r.rho.median()), lung_rank=int(r.rho.rank(ascending=False)[r.tissue == LUNG].iloc[0]),
                             n_tissues=len(r), companion_q95=float(np.quantile(c, .95)), p_companion=float((1 + np.sum(c >= lung)) / (1 + len(c))),
                             lung_rho_noPER12=float(R[(R.arm == k) & (R.score == s) & (R.label == "clock_noPER12")].rho.iloc[0])))
    H2 = pd.DataFrame(rows)
    f = H2[H2.arm == "fast"].copy()
    m = len(f)
    order = np.argsort(f.p_companion.to_numpy())
    holm = np.empty(m)
    holm[order] = np.maximum.accumulate(np.minimum(1, f.p_companion.to_numpy()[order] * (m - np.arange(m))))
    H2.loc[f.index, "p_holm"] = holm
    H2["PASS"] = (H2.arm == "fast") & (H2.lung_rho > H2.companion_q95) & (H2.lung_rho > H2.tissue_median_rho) & (H2.p_holm < 0.05)
    H2["scored"] = bool(dec.H2_scored)
    H2.to_csv(out / "h2.csv", index=False)
    pd.DataFrame([h1]).to_csv(out / "h1.csv", index=False)
    if errs:
        pd.DataFrame(errs, columns=["arm", "label", "error"]).to_csv(out / "errors.csv", index=False)
    pd.set_option("display.width", 220)
    log("h1\n" + pd.DataFrame([h1]).round(4).T.to_string() + "\nh2\n" + H2.round(4).to_string(index=False)
        + "\nsensitivity\n" + pd.DataFrame(sens).round(4).to_string(index=False) + f"\nerrors {len(errs)}")


# ---- pre-score amendment: H454.2 within death type, unmatched donors -----------------------------------------------------------

def setup_l2(check=False):
    """Per arm: all its donors with >= 2 periphery tissues, its own tissues with >= MIN_DONORS donors, matched sets."""
    pb, donors = load()
    wf = cs.gtex()
    tab, sets = {}, {}
    for i, (k, h) in enumerate(ARMS.items()):
        members = list(donors.index[donors.hardy.isin(h)])
        n = pb[pb.donor.isin(members)].groupby("compartment").donor.nunique()
        tab[k] = arm_table(pb, members, sorted(n.index[n >= MIN_DONORS]))
        sets[k] = pseudo_waveforms(log_mean(tab[k]), 10 if check else N_SETS, np.random.default_rng([SEED, i, 1]), wf, kind="matched")
    keep = sorted(set(wf.genes) | {g for v in sets.values() for w in v for g in w.genes} | {g for g in GR + IEG + MACRO if g in pb.columns})
    tab = {k: v[META + keep].copy() for k, v in tab.items()}
    if check:
        tab = {k: scramble(v, list(wf.genes), i) for i, (k, v) in enumerate(tab.items())}
    return tab, wf, sets


def stage_l2(args, score: bool):
    out = OUT / (("l2_score_check" if args.check else "l2_score") if score else "l2_power")
    out.mkdir(parents=True, exist_ok=True)
    tab, wf, sets = setup_l2(check=args.check)
    S.update(tab=tab, scores={k: scores(v) for k, v in tab.items()})
    n = pd.DataFrame({k: tab[k].groupby("compartment").donor.nunique() for k in ARMS})
    t0 = time.time()
    if not score:
        n.rename_axis("tissue").to_csv(out / "counts.csv")
        with Pool(args.jobs) as pool:
            rho = [r for rr in run(pool, rho_task, [(k, f"set{j}", w, LUNG) for k in ARMS for j, w in enumerate(sets[k])]) for r in rr]
        R = pd.DataFrame(rho)
        R.to_csv(out / "companion_rho_lung.csv", index=False)
        band = R.dropna(subset=["rho"]).groupby(["arm", "score"]).rho.describe(percentiles=[.05, .5, .95])
        band.to_csv(out / "companion_rho_band.csv")
        dec = pd.DataFrame([dict(lung_fast=int(n.loc[LUNG, "fast"]), lung_vent=int(n.loc[LUNG, "vent"]),
                                 tissues_fast=int(n.fast.notna().sum()), tissues_vent=int(n.vent.notna().sum()),
                                 H2_scored=bool(n.loc[LUNG, "fast"] >= 60), errors=int(R.get("error", pd.Series(dtype=str)).notna().sum()))])
        dec.to_csv(out / "decision.csv", index=False)
        log("counts\n" + n.to_string() + "\ndecision\n" + dec.T.to_string() + "\nlung companion rho\n" + band.round(3).to_string()
            + f"\n({(time.time() - t0) / 60:.1f} min)")
        return
    pw = OUT / "l2_power"
    dec = pd.read_csv(pw / "decision.csv").iloc[0]
    if not args.check and not bool(dec.H2_scored):
        sys.exit("fewer than 60 fast-arm lung donors: not scored (registered)")
    if args.check:
        with Pool(args.jobs) as pool:
            C = pd.DataFrame([r for rr in run(pool, rho_task, [(k, f"set{j}", w, LUNG) for k in ARMS for j, w in enumerate(sets[k])]) for r in rr])
    else:
        C = pd.read_csv(pw / "companion_rho_lung.csv")
    C = C.dropna(subset=["rho"])
    tasks = [(k, "clock", wf, t) for k in ARMS for t in sorted(tab[k].compartment.unique())]
    tasks += [(k, "clock_noPER12", wf.drop(["PER1", "PER2"]), LUNG) for k in ARMS]
    with Pool(args.jobs) as pool:
        R = pd.DataFrame([r for rr in run(pool, rho_task, tasks) for r in rr])
    R.to_csv(out / "rho_tissues.csv", index=False)
    rows = []
    for k in ARMS:
        for s_ in ("GR", "IEG"):
            r = R[(R.arm == k) & (R.score == s_) & (R.label == "clock")].dropna(subset=["rho"])
            lung = float(r[r.tissue == LUNG].rho.iloc[0])
            c = C[(C.arm == k) & (C.score == s_)].rho.to_numpy()
            rows.append(dict(arm=k, score=s_, lung_rho=lung, n_lung=int(r[r.tissue == LUNG].n.iloc[0]),
                             tissue_median_rho=float(r.rho.median()), lung_rank=int(r.rho.rank(ascending=False)[r.tissue == LUNG].iloc[0]),
                             n_tissues=len(r), companion_median=float(np.median(c)), companion_q95=float(np.quantile(c, .95)),
                             n_sets=len(c), p_companion=float((1 + np.sum(c >= lung)) / (1 + len(c))),
                             lung_rho_noPER12=float(R[(R.arm == k) & (R.score == s_) & (R.label == "clock_noPER12")].rho.iloc[0])))
    H2 = pd.DataFrame(rows)
    f = H2.index[H2.arm == "fast"]
    p = H2.loc[f, "p_companion"].to_numpy()
    o = np.argsort(p)
    holm = np.empty(len(p))
    holm[o] = np.maximum.accumulate(np.minimum(1, p[o] * (len(p) - np.arange(len(p)))))
    H2.loc[f, "p_holm"] = holm
    H2["PASS"] = (H2.arm == "fast") & (H2.lung_rho > H2.companion_q95) & (H2.lung_rho > H2.tissue_median_rho) & (H2.p_holm < 0.05)
    H2.to_csv(out / "h2.csv", index=False)
    pd.set_option("display.width", 220)
    log("h2\n" + H2.round(4).to_string(index=False) + f"\nerrors {int(R.get('error', pd.Series(dtype=str)).notna().sum())} ({(time.time() - t0) / 60:.1f} min)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score", "l2power", "l2score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    if a.stage in ("score", "l2score") and not (a.check or a.go):
        sys.exit("score needs --check or --go")
    limit_threads(1)
    if a.stage.startswith("l2"):
        stage_l2(a, score=a.stage == "l2score")
    else:
        {"power": stage_power, "score": stage_score}[a.stage](a)


if __name__ == "__main__":
    main()
