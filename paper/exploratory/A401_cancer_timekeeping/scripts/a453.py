"""A453 (registered in paper/docs/registered_experiments.md, "A453"): at a common host spread, does only the parenchyma lose
timekeeping from healthy organ to tumour? Healthy fits (CELLxGENE Census cell types, A429 / A442 design) and tumour fits
(A447 coupling table, one dataset per target on the tumour-stroma host) are each put on one odds scale by fixing the
stromal-vascular family at c0 = 0.65: c*_k = expit(logit c0 + logit c_k - L_SV), L_SV = mean logit c over the fit's
stromal-vascular members (c clipped to [0.001, 0.999]); family value = mean c* over members present. Delta_k = tumour minus
healthy family value (cancers within an organ averaged first, then organs, equal weights); M = Delta_par - (Delta_mye +
Delta_lym) / 3 (Delta_SV is 0 by construction). Pairs: COAD-colon, LUAD / LUSC / lung_mixed-lung, BRCA-breast, KIRC-kidney,
LIHC-liver, PAAD-pancreas.

  power  BLIND to every real clock-gene coupling, z2, psi and S: `clocksync.simulate.like(dataset, target, loading=1)` at the
         real design of every compartment of every paired fit (hosts fitted, the target never estimated), null scenario (every
         family at its seen coupling in both fits) and alternative (tumour parenchyma at 0.16), 200 replicates each; SE of M,
         Delta_mye, Delta_lym = SD over the null replicates; power of H453.1; delta_k; plus the matched companion fits (100
         pseudo-waveform sets per organ / cancer, index-paired; non-clock genes)             -> output/a453/power/
           power.csv decision.csv companions.csv companions_fits.csv
  score  the registered clock-gene scoring run: point fits, 200 patient / donor bootstraps per fit (hosts refitted), 90 %
         intervals, H453.1 / H453.2, per-pair table, descriptive z2 / psi, core loop beside.   -> output/a453/score[_check]/
           tests.csv families.csv pairs.csv descriptive.csv
         `--check` scrambles the clock genes of every pseudobulk (permuted within stratum across rows, per gene, as
         `a441.scramble`) before anything is fitted, with 5 bootstraps: a code check, no real value. `--go` is the one
         registered run (refused if H453.1 was not scored in the power stage).

Deviations from a literal reading are listed in `NOTES` below and in the report of the run.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a453.py --stage power --jobs 6
    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a453.py --stage score --check --jobs 6
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import sys
import time
import warnings
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.special import expit, logit  # noqa: E402

import a401 as U  # noqa: E402
import a441 as P  # noqa: E402
import a447 as Q  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync._core import host as A  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import like  # noqa: E402

NOTES = """
1. Healthy modules (a429.py / a429_common.py read A429_BATCH at import): their few functions (table, anchors_of, labels,
   make_dataset) are re-stated here with both batches' paths, not imported. Healthy point fits `fit(n_boot=0, gate=False)`:
   every organ passed its gate in A429 / A442 (stored flags), so the table is never withheld.
2b. `--check` scrambles the healthy pseudobulks in rate space within stratum x compartment (see `h_scramble`), the tumour frames as `a441.scramble`.
2. Seeds: power draws use [453, 1, scenario, rep, fit, compartment] (the registered [453, 1, scenario, rep] extended so that the
   compartments of one replicate do not share one noise stream); bootstraps [453, fit, b] (healthy: Dataset.data.resample, hosts
   refitted with BOOT_MAX_ITER; tumour: ONE patient draw per cancer and replicate shared by its per-target datasets, duplicates
   relabelled `<id>#<j>`); tumour companion sets [453, 50, index of the cancer in sorted(units)].
3. SE of M, Delta_mye, Delta_lym is the SD over the NULL-scenario replicates (also used for the power of H453.1, 'power'); the
   SD over the alternative replicates is reported beside ('power_altSE').
4. Tumour companions: the anchors of a companion fit are the fibroblast / endothelial / mural rows of the A447 unit frames (the
   clock fits read the A441 anchors cache, which holds the 14 clock genes only); log level = the cancer's pooled rows over the
   genes common to all its unit frames (mean count >= 1, or a clock gene), as a440_sc.
5. A replicate or set in which a whole fit failed is dropped (M NaN); the intervals use the finite replicates.
"""
OUT = U.OUT / "a453"
CELLS = U.DATA / "cells"
ATLAS = PAPER / "exploratory" / "celltype_organ_atlas" / "output"
BASE, CORE, META, log = U.BASE, U.CORE, U.META, U.log
SEED = 453
C0, Z90 = 0.65, 1.645
FAMS = ("SV", "par", "mye", "lym")
SCEN0 = {"SV": 0.65, "par": 0.54, "mye": 0.33, "lym": 0.10}
ALT_PAR = 0.16
N_REP, N_BOOT, N_SET, MIN_DONORS = 200, 200, 100, 10
PAIRS = {"COAD": "colon", "LUAD": "lung", "LUSC": "lung", "lung_mixed": "lung", "BRCA": "breast", "KIRC": "kidney",
         "LIHC": "liver", "PAAD": "pancreas"}
ORGANS = sorted(set(PAIRS.values()))
BATCH = {"lung": "a429", "kidney": "a429", "liver": "a429", "colon": "a429", "breast": "a442", "pancreas": "a442"}
HFAM = {"stromal-vascular": "SV", "parenchyma/epithelial": "par", "myeloid/blood": "mye", "lymphocyte": "lym"}
TFAM = {"fib": "SV", "endo": "SV", "mural": "SV", "cancer": "par", "myel": "mye", "tnk": "lym", "bpl": "lym"}
TUM_FAM = {Q.KEYS[k]: f for k, f in TFAM.items()}
CANCERS = sorted(PAIRS)
FITS = [dict(i=i, kind="healthy", unit=o) for i, o in enumerate(ORGANS)] + \
       [dict(i=len(ORGANS) + i, kind="tumour", unit=c) for i, c in enumerate(CANCERS)]
WF = cs.gtex()
_S: dict = {}  # shared state, set before the pool forks


# ---- healthy fits (A429 / A442 design) --------------------------------------------------------------------------------------------

def h_labels(organ: str) -> pd.Series:
    b = BATCH[organ]
    t = pd.read_csv(ATLAS / ("a429_labels.csv" if b == "a429" else "a442/a442_labels.csv"))
    t = t[t.enters & (t.organ == organ)].drop_duplicates("fine_type")
    return t.set_index("fine_type").family


def h_table(organ: str, genes) -> pd.DataFrame:
    """A429 `table`: types with >= MIN_DONORS donors, donors with >= 2 rows; columns restricted to `genes`."""
    f = CELLS / f"{BATCH[organ]}_celltype_map" / f"pseudobulk_{organ}.parquet"
    pb = pd.read_parquet(f, columns=["donor", "compartment", "stratum", "depth", *genes])
    n = pb.groupby("compartment").donor.nunique()
    pb = pb[pb.compartment.isin(n.index[n >= MIN_DONORS])]
    return pb[pb.groupby("donor").compartment.transform("size") >= 2].reset_index(drop=True)


def h_anchors(organ: str, comps) -> list:
    """A17 rule: stromal-vascular types (lymphatic EC excluded), >= 3 present; else all compartments (free host)."""
    fam = h_labels(organ)
    sv = [c for c in comps if fam.get(c) == "stromal-vascular" and "lymphatic" not in c]
    return sv if len(sv) >= 3 else list(comps)


def h_sets(organ: str) -> list:
    b = BATCH[organ]
    s = pd.read_csv(ATLAS / ("a429_sets.csv" if b == "a429" else "a442/a442_sets.csv"))
    return s[s.organ == organ].sort_values("set").genes.tolist()


def h_scramble(pb: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Code check: every clock gene's rate (count / depth) permuted independently across donors within stratum x compartment, counts =
    rate x own depth (a permutation of raw counts across rows of different depth breaks the genome-wide depth bound)."""
    pb = pb.copy()
    rng = np.random.default_rng([SEED, 8, seed])
    for _, ix in pb.groupby(["stratum", "compartment"]).indices.items():
        d = pb.depth.to_numpy()[ix]
        for g in BASE.genes:
            r = pb[g].to_numpy()[ix] / d
            pb.iloc[ix, pb.columns.get_loc(g)] = np.round(rng.permutation(r) * d)
    return pb


def h_dataset(organ: str, wf, scramble: bool = False) -> cs.Dataset:
    pb = h_table(organ, sorted(set(wf.genes) | set(BASE.genes)) if scramble else wf.genes)
    if scramble:
        pb = h_scramble(pb, 100 + FITS_IDX[("healthy", organ)])[["donor", "compartment", "stratum", "depth", *wf.genes]]
    comps = sorted(pb.compartment.unique())
    return cs.Dataset(pb, anchors=h_anchors(organ, comps), waveform=wf, min_donors=MIN_DONORS)


def h_family(ds: cs.Dataset, organ: str) -> dict:
    fam = h_labels(organ)
    return {k: HFAM[fam[k]] for k in ds.compartments}


FITS_IDX = {(f["kind"], f["unit"]): f["i"] for f in FITS}


# ---- tumour fits (A447 coupling table) ----------------------------------------------------------------------------------------------

def t_dsets(c: str, wf, source: str = "clock", scramble: bool = False) -> dict:
    """{compartment: Dataset} of cancer c as `a447.coupling_table` (anchors fibroblast / endothelial / mural with >= 5 patients, the
    target excluded from its own anchors; mixed strata): one dataset per target. source 'clock': anchor rows of the A441 cache (14
    clock genes); 'units': anchor rows of the A447 unit frames (companion genes)."""
    units, N = _S["units"][c], _S["counts"]
    if source == "clock":
        Gc = _S["anchors"][c]
    else:
        Gc = pd.concat([units[k].assign(compartment=Q.KEYS[k]) for k in ("fib", "endo", "mural") if k in units], ignore_index=True)
    cols = META + list(wf.genes)
    classes = [a for a in U.ANCH if Gc[Gc.compartment == a].donor.nunique() >= 5]
    out = {}
    for key, comp in Q.KEYS.items():
        if key not in units or not bool(N.loc[c, f"enters_{Q.NAME[key]}"]):
            continue
        anchors = [a for a in classes if a != comp]
        if len(anchors) < 2:
            continue
        tgt = units[key][cols].copy()
        tgt["compartment"] = comp
        t = pd.concat([Gc[Gc.compartment.isin(anchors)][cols], tgt], ignore_index=True)
        try:
            out[comp] = cs.Dataset(t, anchors=anchors, waveform=wf, mixed_strata=True)
        except Exception:  # noqa: BLE001
            continue
    return out


# ---- readout --------------------------------------------------------------------------------------------------------------------------

def family_frame(Cm: pd.DataFrame, fam: dict) -> pd.DataFrame:
    """rows x families of mean c* (NaN where the family is absent from the fit, all NaN where no stromal-vascular member)."""
    L = pd.DataFrame(logit(np.clip(Cm.to_numpy(float), 0.001, 0.999)), index=Cm.index, columns=Cm.columns)
    sv = [k for k in L if fam.get(k) == "SV"]
    ref = L[sv].mean(axis=1) if sv else pd.Series(np.nan, index=L.index)
    cstar = expit(logit(C0) + L.sub(ref, axis=0))
    out = pd.DataFrame(index=Cm.index, columns=list(FAMS), dtype=float)
    for f in FAMS:
        mem = [k for k in L if fam.get(k) == f]
        out[f] = cstar[mem].mean(axis=1) if mem else np.nan
    return out


def contrast(H: dict, T: dict) -> pd.DataFrame:
    """Rows of Delta_par, Delta_mye, Delta_lym, Delta_SV, M from family frames: H {organ: frame}, T {cancer: frame}; row i of every
    fit enters row i. Cancers within an organ averaged first, then organs (equal weights); a family missing on one side of an
    organ drops from that organ's Delta; an organ with a fit lacking stromal-vascular or parenchyma members does not enter."""
    rows = next(iter(H.values())).index
    full = lambda fr: fr.SV.notna().any() and fr.par.notna().any()  # noqa: E731  (a fit without stromal-vascular or parenchymal members)
    H = {o: h for o, h in H.items() if full(h) and any(full(t) for c, t in T.items() if PAIRS[c] == o)}
    T = {c: t for c, t in T.items() if full(t) and PAIRS[c] in H}
    ok = pd.Series(True, index=rows)
    for fr in [*H.values(), *T.values()]:
        ok &= fr.notna().any(axis=1)  # a failed fit empties its row
    organs = {}
    for o, h in H.items():
        cs_ = [T[c] for c in T if PAIRS[c] == o]
        if not cs_:
            continue
        t = sum(c.fillna(0) for c in cs_) / sum(c.notna().astype(float) for c in cs_).replace(0, np.nan)
        enter = h.SV.notna() & h.par.notna() & t.SV.notna() & t.par.notna()
        organs[o] = (t - h).mul(np.where(enter.to_numpy(), 1.0, np.nan), axis=0)
    D = {f: pd.concat([organs[o][f] for o in organs], axis=1).mean(axis=1, skipna=True) for f in FAMS}
    out = pd.DataFrame(D).rename(columns={f: f"Delta_{f}" for f in FAMS})
    out["M"] = out.Delta_par - (out.Delta_mye + out.Delta_lym) / 3.0
    out["n_organs"] = pd.concat([organs[o].par.notna() for o in organs], axis=1).sum(axis=1)
    return out.mul(np.where(ok.to_numpy(), 1.0, np.nan), axis=0)


# ---- power stage ------------------------------------------------------------------------------------------------------------------------

def _init():
    limit_threads(1)
    warnings.filterwarnings("ignore")
    _S["cache"] = {}


def _clock_dsets(fit: dict) -> dict:
    """Cached {compartment: Dataset} of a fit: healthy one dataset (all compartments), tumour one per target."""
    k = (fit["kind"], fit["unit"])
    if k not in _S["cache"]:
        if fit["kind"] == "healthy":
            ds = h_dataset(fit["unit"], BASE)
            _S["cache"][k] = {c: ds for c in ds.compartments}
        else:
            _S["cache"][k] = t_dsets(fit["unit"], BASE)
    return _S["cache"][k]


def power_task(t):
    fi, comp = t
    fit = FITS[fi]
    ds = _clock_dsets(fit)[comp]
    ci = sorted(_clock_dsets(fit)).index(comp)
    fam = h_family(ds, fit["unit"]) if fit["kind"] == "healthy" else TUM_FAM
    f = fam[comp]
    try:
        lk = like(ds, comp, loading=1)
    except ValueError:
        return fi, comp, None
    res = np.full((2, N_REP), np.nan)
    for s in (0, 1):
        c = ALT_PAR if (s == 1 and fit["kind"] == "tumour" and f == "par") else SCEN0[f]
        for r in range(N_REP):
            res[s, r] = lk.draw(c, np.random.default_rng([SEED, 1, s, r, fi, ci]))["coupling"]
    return fi, comp, res


def comp_task(t):
    """One companion fit: healthy set j of an organ, or tumour set j of a cancer (all targets): {compartment: coupling, z2, psi}."""
    fi, j = t
    fit = FITS[fi]
    w = _S["sets"][(fit["kind"], fit["unit"])][j]
    try:
        if fit["kind"] == "healthy":
            ds = h_dataset(fit["unit"], w)
            tab = ds.fit(n_boot=0, gate=False).table
        else:
            rows = []
            for comp, ds in t_dsets(fit["unit"], w, "units").items():
                rows.append(ds.fit(n_boot=0, gate=False, targets=[comp]).table.loc[[comp]])
            tab = pd.concat(rows)
        return fi, j, tab[["coupling", "z2", "psi"]].reset_index().rename(columns={"compartment": "comp"}), ""
    except Exception as e:  # noqa: BLE001
        return fi, j, None, f"{type(e).__name__}: {e}"[:200]


def load_state(check: bool = False, need_companion_genes: bool = False):
    """Real tables (clock genes, and the genes of the companion sets when asked) of the six organs and eight cancers."""
    args = SimpleNamespace(smoke=False, jobs=1, genome_jobs=1)
    units, _ = Q.load_units(args)
    N = pd.read_csv(Q.OUT / "power" / "counts.csv")
    N = N[N.tier == "map"].set_index("cancer")
    Aall = P.load_anchors(args)
    st = dict(units={}, anchors={}, counts=N, sets={})
    allc = sorted(units)
    for c in CANCERS:
        genes = set(BASE.genes)
        if need_companion_genes:
            common = None
            for f in units[c].values():
                g = {x for x in f.columns if x not in META and x != "n_cells"}
                common = g if common is None else common & g
            fr = pd.concat([f[["donor", "depth", *sorted(common)]] for f in units[c].values()], ignore_index=True)
            frac = fr[sorted(common)].div(fr.depth.to_numpy(), axis=0)
            lm = np.log(frac.mean() + 1e-12)
            lm = lm[(fr[sorted(common)].mean() >= 1) | lm.index.isin(list(BASE.genes))]
            ws = pseudo_waveforms(lm, N_SET, np.random.default_rng([SEED, 50, allc.index(c)]), BASE, "matched")
            st["sets"][("tumour", c)] = ws
            genes |= {g for w in ws for g in w.genes}
        keep = set(META) | genes
        st["units"][c] = {k: f[[x for x in f.columns if x in keep]].reset_index(drop=True) for k, f in units[c].items()}
        Gc = Aall[Aall.cancer == c]
        st["anchors"][c] = Gc[META + list(BASE.genes)].reset_index(drop=True)
        if check:
            st["units"][c] = {k: P.scramble(f, 10 * allc.index(c) + i) for i, (k, f) in enumerate(st["units"][c].items())}
            st["anchors"][c] = P.scramble(st["anchors"][c], 90 + allc.index(c))
    for o in ORGANS:
        st["sets"][("healthy", o)] = [cs.Waveform(tuple(g.split(";")), WF.amp, WF.psi, None, None, f"pseudo{j}")
                                      for j, g in enumerate(h_sets(o))]
    return st


def run_pool(fn, tasks, jobs, what, t0):
    out = []
    ctx = mp.get_context("fork")
    with ctx.Pool(jobs, initializer=_init) as pool:
        for i, r in enumerate(pool.imap_unordered(fn, tasks, chunksize=1)):
            out.append(r)
            if (i + 1) % 25 == 0 or i + 1 == len(tasks):
                log(f"{what} {i + 1}/{len(tasks)} ({(time.time() - t0) / 60:.1f} min)")
    return out


def run_companions(st, jobs, t0, n_sets=N_SET) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Companion fits of every paired fit; returns (per-fit compartment table, M_j table)."""
    _S.update(st)
    tasks = [(f["i"], j) for j in range(n_sets) for f in FITS]
    res = run_pool(comp_task, tasks, jobs, "companion fits", t0)
    rows, err = [], []
    for fi, j, tab, e in res:
        if tab is None:
            err.append(dict(fit=FITS[fi]["unit"], set=j, error=e))
            continue
        rows.append(tab.assign(fit=FITS[fi]["unit"], kind=FITS[fi]["kind"], set=j))
    if err:
        log(f"companion fits failed: {len(err)}\n{pd.DataFrame(err).head().to_string()}")
    return pd.concat(rows, ignore_index=True), pd.DataFrame(err)


def comp_M(CF: pd.DataFrame, n_sets: int) -> pd.DataFrame:
    """M_j and Deltas of the index-paired companion sets from the per-fit compartment table."""
    H, T = {}, {}
    sets = np.arange(n_sets)
    for (kind, fit), g in CF.groupby(["kind", "fit"]):
        Cm = g.pivot(index="set", columns="comp", values="coupling").reindex(sets)
        if kind == "healthy":
            fam = {k: HFAM[h_labels(fit)[k]] for k in Cm.columns}
            H[fit] = family_frame(Cm, fam)
        else:
            T[fit] = family_frame(Cm, TUM_FAM)
    out = contrast(H, T)
    out.index.name = "set"
    return out


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_set = 10 if args.smoke else N_SET
    st = load_state(need_companion_genes=True)
    global N_REP
    if args.smoke:
        N_REP = 6
    # ---- simulations at the real designs
    _S.update(st)
    _S["cache"] = {}
    comps = {}
    for f in FITS:
        if f["kind"] == "healthy":
            ds = h_dataset(f["unit"], BASE)
            comps[f["i"]] = sorted(ds.compartments)
        else:
            comps[f["i"]] = sorted(t_dsets(f["unit"], BASE))
    ent = {f["unit"]: {"SV", "par"} <= set(fam_of_f(f, comps[f["i"]]).values()) for f in FITS}
    log("fits with >= 1 stromal-vascular and >= 1 parenchymal compartment (enter the contrast): " + str(ent)
        + "\ncompartments per tumour fit: " + str({f["unit"]: [k.split(":")[-1] for k in comps[f["i"]]] for f in FITS if f["kind"] == "tumour"}))
    tasks = [(f["i"], k) for f in FITS for k in comps[f["i"]]]
    log(f"power: {len(tasks)} compartment designs, {N_REP} replicates x 2 scenarios")
    res = run_pool(power_task, tasks, args.jobs, "design simulations", t0)
    draws = {(fi, k): r for fi, k, r in res}
    missing = [(FITS[fi]["unit"], k) for (fi, k), r in draws.items() if r is None]
    if missing:
        log(f"no host for {missing}")
    fam_of = {}
    for f in FITS:
        fam_of[f["i"]] = {k: (HFAM[h_labels(f["unit"])[k]] if f["kind"] == "healthy" else TUM_FAM[k]) for k in comps[f["i"]]}
    scen = {}
    for s in (0, 1):
        H, T = {}, {}
        for f in FITS:
            Cm = pd.DataFrame({k: draws[(f["i"], k)][s] for k in comps[f["i"]] if draws[(f["i"], k)] is not None})
            fr = family_frame(Cm, fam_of[f["i"]])
            (H if f["kind"] == "healthy" else T)[f["unit"]] = fr
        scen[s] = contrast(H, T)
        scen[s].to_csv(out / f"replicates_scenario{s}.csv", index_label="rep")
    nul, alt = scen[0], scen[1]
    se = {k: float(nul[k].std(ddof=1)) for k in ("M", "Delta_mye", "Delta_lym", "Delta_par")}
    se_alt = {k: float(alt[k].std(ddof=1)) for k in ("M", "Delta_mye", "Delta_lym", "Delta_par")}
    pw = float(np.mean((alt.M + Z90 * se["M"] < 0).to_numpy()))
    pw_alt = float(np.mean((alt.M + Z90 * se_alt["M"] < 0).to_numpy()))
    pd.DataFrame([dict(scenario=n, n_rep=len(s), n_finite=int(s.M.notna().sum()), **{f"mean_{k}": float(s[k].mean()) for k in s.columns if k != "n_organs"},
                       **{f"sd_{k}": float(s[k].std(ddof=1)) for k in ("M", "Delta_par", "Delta_mye", "Delta_lym")})
                  for n, s in (("null", nul), ("alt_tumour_parenchyma_0.16", alt))]).assign(
        power_H453_1=[np.nan, pw], power_altSE=[np.nan, pw_alt]).to_csv(out / "power.csv", index=False)
    dk = {k: float(np.ceil(2.93 * se[k] * 100 - 1e-9) / 100) for k in ("Delta_mye", "Delta_lym")}
    dec = pd.DataFrame([
        dict(hypothesis="H453.1", se=se["M"], se_alt=se_alt["M"], power=pw, power_altSE=pw_alt, delta_k=np.nan, scored=bool(pw >= 0.8),
             rule="power (M + 1.645 SE_M < 0 under the alternative) >= 0.8"),
        *[dict(hypothesis=f"H453.2 {k.split('_')[1]}", se=se[k], se_alt=se_alt[k], power=np.nan, delta_k=dk[k], scored=bool(dk[k] <= 0.15),
               rule="delta_k = 2.93 SE rounded up to 0.01 <= 0.15") for k in ("Delta_mye", "Delta_lym")]])
    dec.to_csv(out / "decision.csv", index=False)
    log("power\n" + pd.read_csv(out / "power.csv").round(4).T.to_string() + "\ndecision\n" + dec.round(4).to_string(index=False))
    # ---- companions
    CF, err = run_companions(st, args.jobs, t0, n_set)
    CF.to_csv(out / "companions_fits.csv", index=False)
    if len(err):
        err.to_csv(out / "companions_errors.csv", index=False)
    M = comp_M(CF, n_set)
    M.to_csv(out / "companions.csv")
    q = M.M.quantile([0.05, 0.25, 0.5, 0.75, 0.95])
    log(f"companion M (n finite {int(M.M.notna().sum())}/{n_set}): " + ", ".join(f"q{int(100 * a):02d}={v:.4f}" for a, v in q.items()) +
        f"\ncompanion Deltas medians: {M[['Delta_par', 'Delta_mye', 'Delta_lym']].median().round(4).to_dict()}")
    log(f"done {(time.time() - t0) / 60:.1f} min")


# ---- score stage ---------------------------------------------------------------------------------------------------------------------

def point_task(t):
    """Point fit of a fit with a waveform: {compartment: coupling, z2, psi}."""
    fi, wname = t
    fit = FITS[fi]
    wf = {"14": BASE, "core": CORE}[wname]
    if fit["kind"] == "healthy":
        ds = h_dataset(fit["unit"], wf, scramble=_S["check"])
        tab = ds.fit(n_boot=0, gate=False).table
    else:
        rows = []
        for comp, ds in t_dsets(fit["unit"], wf, "clock").items():
            rows.append(ds.fit(n_boot=0, gate=False, targets=[comp]).table.loc[[comp]])
        tab = pd.concat(rows)
    return fi, wname, tab[["n", "coupling", "z2", "psi"]].reset_index().rename(columns={"compartment": "comp"})


def _boot_state(fit):
    k = ("boot", fit["kind"], fit["unit"])
    if k not in _S["cache"]:
        if fit["kind"] == "healthy":
            _S["cache"][k] = h_dataset(fit["unit"], BASE, scramble=_S["check"])
        else:
            _S["cache"][k] = {c: (ds, {r: np.flatnonzero(ds.data.resection == r) for r in np.unique(ds.data.resection)})
                              for c, ds in t_dsets(fit["unit"], BASE, "clock").items()}
    return _S["cache"][k]


def boot_task(t):
    """Replicates b0..b1 of fit fi: coupling of every compartment on the refitted host (rows b)."""
    fi, b0, b1 = t
    fit = FITS[fi]
    obj = _boot_state(fit)
    rows = []
    for b in range(b0, b1):
        rng = np.random.default_rng([SEED, fi, b])
        row = {}
        try:
            if fit["kind"] == "healthy":
                ds = obj
                d, _ = ds.data.resample(rng)
                H = A._hosts(d, ds.anchors, ds.compartments, max_iter=A.BOOT_MAX_ITER)
                row = {k: A.on_host(d, k, H[k])["coupling"] if H[k] is not None else np.nan for k in ds.compartments}
            else:
                ids = sorted(set().union(*(set(pos) for _, pos in obj.values())))
                pick = rng.choice(ids, len(ids), replace=True)
                for comp, (ds, pos) in obj.items():
                    idx, res = [], []
                    for j, p in enumerate(pick):
                        if p in pos:
                            idx.append(pos[p])
                            res.append(np.full(len(pos[p]), f"{p}#{j}"))
                    d = ds.data.take(np.concatenate(idx), np.concatenate(res))
                    try:
                        H = A._hosts(d, ds.anchors, [comp], max_iter=A.BOOT_MAX_ITER)
                        row[comp] = A.on_host(d, comp, H[comp])["coupling"]
                    except (ValueError, np.linalg.LinAlgError):
                        row[comp] = np.nan
        except (ValueError, np.linalg.LinAlgError):
            pass
        rows.append(pd.Series(row, name=b, dtype=float))
    return fi, pd.DataFrame(rows)


def fam_of_f(fit, comps) -> dict:
    return fam_dict(fit, comps)


def fam_dict(fit, comps) -> dict:
    if fit["kind"] == "tumour":
        return {k: TUM_FAM[k] for k in comps}
    fam = h_labels(fit["unit"])
    return {k: HFAM[fam[k]] for k in comps}


def interval(x: pd.Series) -> tuple[float, float]:
    x = x.dropna()
    return (float(x.quantile(0.05)), float(x.quantile(0.95))) if len(x) else (np.nan, np.nan)


def stage_score(args):
    out = OUT / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    dec = pd.read_csv(OUT / "power" / "decision.csv").set_index("hypothesis")
    scored1, scored2 = bool(dec.loc["H453.1", "scored"]), {k: bool(dec.loc[f"H453.2 {k}", "scored"]) for k in ("mye", "lym")}
    delta_k = {k: float(dec.loc[f"H453.2 {k}", "delta_k"]) for k in ("mye", "lym")}
    if not args.check and not scored1:
        sys.exit("power of H453.1 below 0.8: not decidable (registered); not scored")
    nb = 5 if args.check else N_BOOT
    st = load_state(check=args.check)
    st["check"] = args.check
    _S.update(st)
    fits = [f for f in FITS if f["kind"] == "healthy" or t_dsets(f["unit"], BASE)]  # a tumour unit with no compartment is skipped (power stage)
    log("fits without any compartment (skipped): " + str([f["unit"] for f in FITS if f not in fits]))
    CF = pd.read_csv(OUT / "power" / "companions_fits.csv")
    CM = pd.read_csv(OUT / "power" / "companions.csv")
    # ---- point fits (14 genes and core loop)
    res = run_pool(point_task, [(f["i"], w) for f in fits for w in ("14", "core")], args.jobs, "point fits", t0)
    pts = {(fi, w): tab for fi, w, tab in res}
    if args.check:  # the tumour point fit of the package route equals a447.coupling_table on the same (scrambled) frames
        c = "BRCA"
        units = {c: {k: v for k, v in st["units"][c].items()}}
        Aa = st["anchors"][c].assign(cancer=c)
        ref = Q.coupling_table(units, c, "myel", Aa)
        mine = pts[(FITS_IDX[("tumour", c)], "14")].set_index("comp").loc[Q.KEYS["myel"], "coupling"]
        log(f"check: tumour point fit vs a447.coupling_table (scrambled BRCA myeloid): {mine:.6f} vs {ref['coupling']:.6f}")
        assert abs(mine - ref["coupling"]) < 1e-6
    # ---- bootstraps
    step = 5 if args.check else 10
    tasks = [(f["i"], b, min(b + step, nb)) for f in fits for b in range(0, nb, step)]
    res = run_pool(boot_task, tasks, args.jobs, "bootstrap chunks", t0)
    boots = {}
    for fi, fr in res:
        boots[fi] = pd.concat([boots[fi], fr]) if fi in boots else fr
    for fi in boots:
        boots[fi] = boots[fi].sort_index()
    # ---- families / contrasts
    def frames(wname):
        H, T, F = {}, {}, {}
        for f in fits:
            tab = pts[(f["i"], wname)].set_index("comp")
            fam = fam_dict(f, tab.index)
            fr = family_frame(tab[["coupling"]].T.rename(index={"coupling": 0}), fam)
            (H if f["kind"] == "healthy" else T)[f["unit"]] = fr
            F[f["unit"]] = (tab, fam, fr)
        return H, T, F
    H14, T14, F14 = frames("14")
    Hc, Tc, Fc = frames("core")
    pt14, ptc = contrast(H14, T14).iloc[0], contrast(Hc, Tc).iloc[0]
    HB, TB = {}, {}
    for f in fits:
        fam = fam_dict(f, boots[f["i"]].columns)
        (HB if f["kind"] == "healthy" else TB)[f["unit"]] = family_frame(boots[f["i"]], fam)
    BB = contrast(HB, TB)
    cm = CM.M.dropna()
    q05 = float(cm.quantile(0.05))
    rows, fam_rows = [], []
    lo, hi = interval(BB.M)
    rows.append(dict(hypothesis="H453.1", statistic="M", readout="14", value=pt14.M, lo90=lo, hi90=hi, companion_q05=q05,
                     companion_median=float(cm.median()), n_companions=len(cm), n_boot=int(BB.M.notna().sum()), n_organs=int(pt14.n_organs),
                     scored=scored1 or args.check, PASS=bool(pt14.M < 0 and hi < 0 and pt14.M < q05)))
    for k in ("mye", "lym"):
        lo_, hi_ = interval(BB[f"Delta_{k}"])
        rows.append(dict(hypothesis=f"H453.2 {k}", statistic=f"Delta_{k}", readout="14", value=pt14[f"Delta_{k}"], lo90=lo_, hi90=hi_,
                         delta_k=delta_k[k], scored=scored2[k] or args.check,
                         PASS=bool((scored2[k] or args.check) and lo_ > -delta_k[k] and hi_ < delta_k[k])))
    for nm, v in (("M", ptc.M), *((f"Delta_{k}", ptc[f"Delta_{k}"]) for k in ("par", "mye", "lym"))):
        rows.append(dict(hypothesis="core loop (descriptive)", statistic=nm, readout="core", value=v, scored=False))
    for f in FAMS:
        a, b = interval(BB[f"Delta_{f}"])
        fam_rows.append(dict(family=f, readout="14", Delta=pt14[f"Delta_{f}"], lo90=a, hi90=b, n_boot=int(BB[f"Delta_{f}"].notna().sum()),
                             Delta_core=ptc[f"Delta_{f}"]))
    pd.DataFrame(rows).to_csv(out / "tests.csv", index=False)
    pd.DataFrame(fam_rows).to_csv(out / "families.csv", index=False)
    # ---- pairs (per cancer-organ pair, point values, 14 genes and core loop)
    prow = []
    for c, o in PAIRS.items():
        if c not in T14:
            prow.append(dict(cancer=c, organ=o, readout="14"))
            continue
        for wname, (H, T) in (("14", (H14, T14)), ("core", (Hc, Tc))):
            d = (T[c] - H[o]).iloc[0]
            prow.append(dict(cancer=c, organ=o, readout=wname, Delta_par=d.par, Delta_mye=d.mye, Delta_lym=d.lym, Delta_SV=d.SV,
                             M=d.par - (d.mye + d.lym) / 3 if np.isfinite(d.mye + d.lym) else np.nan,
                             healthy_par=H[o].par.iloc[0], tumour_par=T[c].par.iloc[0]))
    pd.DataFrame(prow).to_csv(out / "pairs.csv", index=False)
    # ---- descriptive: z2 relative to the stromal family, psi relative to the companions' median of the same compartment
    cmed = CF.groupby(["fit", "comp"]).psi.median()
    drows = []
    for f in fits:
        tab, fam, fr = F14[f["unit"]]
        t = tab.copy()
        t["fam"] = pd.Series(fam)
        t["psi_ratio"] = [np.log(r.psi / cmed.get((f["unit"], k), np.nan)) for k, r in t.iterrows()]
        z2sv = t[t.fam == "SV"].z2.mean()
        for fam_ in FAMS:
            g = t[t.fam == fam_]
            if len(g):
                drows.append(dict(fit=f["unit"], kind=f["kind"], family=fam_, n_types=len(g), cstar=fr[fam_].iloc[0],
                                  coupling_mean=g.coupling.mean(), log_z2_ratio_to_SV=float(np.log(g.z2.mean() / z2sv)) if z2sv > 0 and g.z2.mean() > 0 else np.nan,
                                  log_psi_ratio_to_companion_median=float(g.psi_ratio.mean()),
                                  cstar_core=Fc[f["unit"]][2][fam_].iloc[0] if fam_ in Fc[f["unit"]][2] else np.nan))
    pd.DataFrame(drows).to_csv(out / "descriptive.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("tests\n" + pd.read_csv(out / "tests.csv").round(4).to_string(index=False) + "\nfamilies\n" + pd.read_csv(out / "families.csv").round(4).to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--smoke", action="store_true", help="power: 6 replicates, 10 companion sets (outputs overwrite nothing: power_smoke/)")
    ap.add_argument("--check", action="store_true", help="score code check on scrambled clock genes, 5 bootstraps")
    ap.add_argument("--go", action="store_true", help="the one registered scoring run")
    args = ap.parse_args()
    if args.stage == "score" and not (args.check or args.go):
        sys.exit("score needs --check or --go")
    args.jobs = min(args.jobs, 6)
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    if args.smoke:
        globals()["OUT"] = OUT / "smoke"
        OUT.mkdir(parents=True, exist_ok=True)
    {"power": stage_power, "score": stage_score}[args.stage](args)


if __name__ == "__main__":
    main()
