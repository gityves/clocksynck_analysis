"""A429 cell-type clock map per organ: power stage and scoring stage.

Design per organ (`pseudobulk_<organ>.parquet`, `a429_census.py --stage pb`): compartments = fine types (+ one pooled
`lymphocytes` reference row), one `clocksync.Dataset`; anchors = the organ's stromal-vascular types (A17 rule: >= 3
present, lymphatic endothelium excluded; otherwise the free host, all compartments anchors); every type read
leave-one-out on the host of the others (`Dataset.fit`, relative amplitude and phase offset against the mean over types).
Types need >= MIN_DONORS donors in the table.

Stages
  power  (companions only; NEVER the clock genes): the 100 matched companion sets of `a429_sets.csv` through the same
         design; donor-bootstrap SDs (N_BOOT donor resamples per set, `Dataset.resample` + `fit(gate=False)`) of every
         type's log gain and offset, of the pairwise contrasts (H429.1 pairs) and of the H429.2 pooled ratio.
         Gates (registered): H429.1 decidable if the expected 90 % half-width (1.645 x median over sets of the bootstrap SD) of
         every pairwise log gain ratio <= 0.15 and of every pairwise phase offset <= 0.8 h; H429.2 decidable if the power
         to detect log ratio -0.3 at the companion q05 is >= 0.8: P(est < min(q05, -1.645 SE)), est ~ N(-0.3, SE), SE the
         median bootstrap SD of the ratio.
  score  the 14 clock genes: gate, fit with 200 donor bootstraps, H429.1, H429.2 with the companions' band, descriptive
         tables. Implemented, run only after the power note.

    paper/common/run.sh paper/exploratory/celltype_organ_atlas/scripts/a429.py --stage power --jobs 4
Outputs (`../output/`): power_types.csv, power_pairs.csv, power_gates.csv (power); score_*.csv (score). Aggregates only.
"""
import argparse
import os
import time
import warnings
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

import clocksync as cs
from clocksync import stats as S
from clocksync.config import limit_threads
from clocksync._core import host as A
from clocksync.dataset import _centred

HERE = Path(__file__).resolve()
OUT = Path(os.environ.get("A429_OUT", HERE.parents[1] / "output"))
DATA = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "cells" / "a429_celltype_map"
ORGANS = ["lung", "kidney", "liver", "heart", "colon"]
MIN_DONORS, N_BOOT, N_SETS_BOOT, Z90 = 10, 30, 25, 1.645
LIVER_ZONES = ["hepatocyte CL", "hepatocyte MZ", "hepatocyte PP"]
COLON_PROLIF = ["crypt stem", "transit amplifying"]
COLON_DIFF = ["enterocyte", "absorptive", "colonocyte", "goblet"]
WF = cs.gtex()
G = {}


def labels() -> pd.DataFrame:
    t = pd.read_csv(OUT / "a429_labels.csv")
    return t[t.enters].drop_duplicates(["organ", "fine_type"])[["organ", "fine_type", "family", "role"]]


def table(organ: str) -> pd.DataFrame:
    """Pseudobulk table of an organ: lymphocytes pooled row kept, types with >= MIN_DONORS donors, donors with >= 2 rows."""
    pb = pd.read_parquet(DATA / f"pseudobulk_{organ}.parquet")
    n = pb.groupby("compartment").donor.nunique()
    pb = pb[pb.compartment.isin(n.index[n >= MIN_DONORS])]
    return pb[pb.groupby("donor").compartment.transform("size") >= 2].reset_index(drop=True)


def anchors_of(organ: str, comps) -> tuple[list, str]:
    """A17 rule on fine types: stromal-vascular family (not lymphatic EC), >= 3 present; else all compartments (free host)."""
    fam = labels().query("organ == @organ").set_index("fine_type").family
    sv = [c for c in comps if fam.get(c) == "stromal-vascular" and "lymphatic" not in c]
    return (sv, "stromal-vascular") if len(sv) >= 3 else (list(comps), "free host (< 3 stromal-vascular types)")


def make_dataset(pb: pd.DataFrame, waveform, anchors) -> cs.Dataset:
    cols = ["donor", "compartment", "stratum", "depth", *waveform.genes]
    return cs.Dataset(pb[cols], anchors=anchors, waveform=waveform, min_donors=MIN_DONORS)


def pooled(x: pd.DataFrame | pd.Series, members, weights: pd.Series):
    """Donor-weighted mean of the log gains of `members` (columns or index)."""
    m = [k for k in members if k in (x.columns if isinstance(x, pd.DataFrame) else x.index)]
    w = weights.reindex(m).to_numpy(float)
    return (x[m].to_numpy(float) @ w) / w.sum() if isinstance(x, pd.DataFrame) else float(x[m].to_numpy(float) @ w / w.sum())


def boot_fit(ds: cs.Dataset, n_boot: int, seed: int, gate=False):
    """Point table and donor-bootstrap replicates of log gain (log_amp_rel) and offset (h) of every compartment, the
    replicates as in `Dataset.fit` (donor resample, hosts refitted with BOOT_MAX_ITER EM maps, leave-one-out readout,
    centred on the mean over compartments). Returns (table, log_amp DataFrame, offset DataFrame); table None if withheld."""
    f = ds.fit(n_boot=0, gate=gate, seed=seed)
    if f.table is None:
        return None, None, None
    if n_boot == 0:
        return f.table, None, None
    comps = ds.compartments
    rng = np.random.default_rng([seed, 7])
    la, off = [], []
    for _ in range(n_boot):
        b, _ = ds.data.resample(rng)
        try:
            Hb = A._hosts(b, ds.anchors, comps, max_iter=A.BOOT_MAX_ITER)
            zb = {k: A.readout_z(b, k, Hb, ds.anchors, "loo") for k in comps}
        except (ValueError, np.linalg.LinAlgError):
            continue
        a, o = _centred(zb)
        la.append(a), off.append(o)
    return f.table, pd.DataFrame(la), pd.DataFrame(off)


def wrap(x):
    return (np.asarray(x, float) + 12) % 24 - 12


def circ_sd(x) -> float:
    """SD (h) of a phase series around its circular mean (differences wrapped to +-12 h)."""
    x = pd.Series(wrap(x)).dropna()
    c = np.angle(np.exp(2j * np.pi * x / 24).mean()) * 24 / (2 * np.pi)
    return float(pd.Series(wrap(x - c)).std())


def pair_stats(la: pd.DataFrame, off: pd.DataFrame, pairs):
    """SD of pairwise log gain ratios and (wrapped) phase offset differences over replicates."""
    rows = []
    for k, l in pairs:
        if k in la and l in la:
            d = (la[k] - la[l]).dropna()
            rows.append(dict(k=k, l=l, sd_logratio=float(d.std()), sd_offset=circ_sd(off[k] - off[l])))
    return pd.DataFrame(rows)


def setup_organ(organ: str):
    pb = table(organ)
    comps = sorted(pb.compartment.unique())
    anc, rule = anchors_of(organ, comps)
    return pb, comps, anc, rule


def init(state):
    G.update(state)
    limit_threads(1)
    warnings.filterwarnings("ignore")


def task(args):
    organ, j = args
    pb, anc = G["pb"][organ], G["anchors"][organ]
    genes = G["sets"][organ][j].split(";")
    w = cs.Waveform(tuple(genes), WF.amp, WF.psi, None, None, f"pseudo{j}")
    ds = make_dataset(pb, w, anc)
    try:
        tab, la, off = boot_fit(ds, N_BOOT if j < G.get("nbs", N_SETS_BOOT) else 0, seed=429_000 + j)
    except Exception as e:  # noqa: BLE001
        return organ, j, None, f"{type(e).__name__}: {e}"[:200]
    if tab is None:
        return organ, j, None, "withheld"
    res = dict(point=tab[["log_amp_rel", "offset_h", "n"]])
    if la is not None:
        pairs = [p for p in combinations(tab.index, 2) if organ == "liver" and set(p) <= set(LIVER_ZONES)]
        res.update(sd_la=la.std(), sd_off=pd.Series({k: circ_sd(off[k]) for k in off}), pairs=pair_stats(la, off, pairs))
    if organ == "colon":
        wts = G["donors"][organ]
        res["colon"] = dict(point=pooled(tab.log_amp_rel, COLON_PROLIF, wts) - pooled(tab.log_amp_rel, COLON_DIFF, wts))
        if la is not None:
            res["colon"]["boots"] = pooled(la, COLON_PROLIF, wts) - pooled(la, COLON_DIFF, wts)
    return organ, j, res, ""


def power(jobs: int):
    t0 = time.time()
    sets = pd.read_csv(OUT / "a429_sets.csv")
    st = dict(pb={}, anchors={}, sets={}, donors={}, nbs=N_SETS_BOOT)
    info = {}
    for o in ORGANS:
        pb, comps, anc, rule = setup_organ(o)
        st["pb"][o], st["anchors"][o] = pb, anc
        st["sets"][o] = sets[sets.organ == o].sort_values("set").genes.tolist()
        st["donors"][o] = pb.groupby("compartment").donor.nunique()
        info[o] = (comps, anc, rule)
        print(o, "types", len(comps), "anchors", len(anc), rule, f"donors {pb.donor.nunique()}", flush=True)
    todo = [(o, j) for o in ORGANS for j in range(len(st["sets"][o]))]
    out = {o: [] for o in ORGANS}
    errors = []
    with Pool(jobs, initializer=init, initargs=(st,)) as p:
        for n, (o, j, r, err) in enumerate(p.imap_unordered(task, todo, chunksize=1)):
            if r is None:
                errors.append((o, j, err))
            else:
                out[o].append(r)
            if n % 20 == 0:
                print(f"{n}/{len(todo)} sets done, {len(errors)} failed, {time.time() - t0:.0f}s", flush=True)
    lab = labels()
    types, pairs, gates = [], [], []
    for o in ORGANS:
        comps, anc, rule = info[o]
        R = out[o]
        if not R:
            gates.append(dict(organ=o, note="no companion fit succeeded", anchor_rule=rule))
            continue
        RB = [r for r in R if "sd_la" in r]
        sl = pd.concat([r["sd_la"] for r in RB], axis=1)
        so = pd.concat([r["sd_off"] for r in RB], axis=1)
        d = st["donors"][o]
        pb = st["pb"][o]
        ds_n = pb.groupby("compartment").stratum.agg(lambda s: s.str[:8].nunique())
        for k in comps:
            types.append(dict(organ=o, type=k, family=lab[(lab.organ == o) & (lab.fine_type == k)].family.squeeze(),
                              donors=int(d[k]), datasets=int(ds_n[k]), anchor=k in anc, sets_boot=int(sl.loc[k].notna().sum()),
                              sd_log_gain_median=float(sl.loc[k].median()), sd_offset_h_median=float(so.loc[k].median())))
        g = dict(organ=o, anchor_rule=rule, anchors=";".join(anc), types=len(comps), donors=int(pb.donor.nunique()),
                 sets_fitted=len(R), sets_failed=100 - len(R), sets_boot=len(RB))
        if o == "liver":
            P = pd.concat([r["pairs"] for r in RB])
            P = P.groupby(["k", "l"]).agg(sd_logratio=("sd_logratio", "median"), sd_offset=("sd_offset", "median"),
                                          n_sets=("sd_logratio", "size")).reset_index()
            P["hw_logratio"], P["hw_offset_h"] = Z90 * P.sd_logratio, Z90 * P.sd_offset
            P["organ"] = o
            pairs.append(P)
            if len(P) == 3:
                g.update(max_hw_logratio=float(P.hw_logratio.max()), max_hw_offset_h=float(P.hw_offset_h.max()),
                         H429_1_decidable=bool(P.hw_logratio.max() <= 0.15 and P.hw_offset_h.max() <= 0.8))
            else:
                g.update(H429_1_decidable=False, note="zone types missing from the table")
        if o == "colon":
            c = [r["colon"] for r in R]
            pts = np.array([x["point"] for x in c])
            sd = np.array([np.nanstd(x["boots"]) for x in c if "boots" in x])
            q05, se = float(np.nanquantile(pts, 0.05)), float(np.nanmedian(sd))
            thr = min(q05, -Z90 * se)
            g.update(ratio_q05=q05, ratio_se=se, power_m0_3=float(norm.cdf((thr + 0.3) / se)))
            g["H429_2_decidable"] = bool(g["power_m0_3"] >= 0.8)
            g["colon_members_present"] = ";".join(k for k in COLON_PROLIF + COLON_DIFF if k in comps)
        gates.append(g)
    pd.DataFrame(types).to_csv(OUT / "power_types.csv", index=False)
    if pairs:
        pd.concat(pairs).to_csv(OUT / "power_pairs.csv", index=False)
    pd.DataFrame(gates).to_csv(OUT / "power_gates.csv", index=False)
    pd.DataFrame(errors, columns=["organ", "set", "error"]).to_csv(OUT / "power_errors.csv", index=False)
    print(pd.DataFrame(gates).T.to_string())
    print(f"done {time.time() - t0:.0f}s", flush=True)


# ---- scoring (implemented, not run before the power note) --------------------------------------------------------

def score(jobs: int):
    """The 14 clock genes of every organ: gate, fit (200 bootstraps), H429.1 / H429.2 against the companions' band."""
    sets = pd.read_csv(OUT / "a429_sets.csv")
    types, tests = [], []
    for o in ORGANS:
        pb, comps, anc, rule = setup_organ(o)
        ds = make_dataset(pb, WF, anc)
        gate = ds.gate(n_perm=1000, seed=429)
        tab, la, off = boot_fit(ds, 200, seed=429, gate=gate) if gate.passes else (None, None, None)
        row = dict(organ=o, anchor_rule=rule, gate_passes=bool(gate.passes), gate_p_pairing=float(gate.p_pairing),
                   gate_p_acrophase=float(gate.p_acrophase))
        if tab is None:
            tests.append({**row, "status": "gate failed: uninformative"})
            continue
        for k in comps:
            types.append(dict(organ=o, type=k, donors=int(tab.loc[k, "n"]), coupling=tab.loc[k, "coupling"],
                              coupling_lo=tab.loc[k, "coupling_lo"], coupling_hi=tab.loc[k, "coupling_hi"],
                              log_gain=tab.loc[k, "log_amp_rel"], log_gain_lo=la[k].quantile(0.05), log_gain_hi=la[k].quantile(0.95),
                              offset_h=tab.loc[k, "offset_h"], offset_lo=tab.loc[k, "offset_h"] + np.quantile(wrap(off[k] - tab.loc[k, "offset_h"]), 0.05),
                              offset_hi=tab.loc[k, "offset_h"] + np.quantile(wrap(off[k] - tab.loc[k, "offset_h"]), 0.95)))
        # companions: same pairs / ratio on the same design
        comp = _companion_points(o, pb, anc, sets, jobs)
        if o == "liver":
            for k, l in combinations(LIVER_ZONES, 2):
                d = la[k] - la[l]
                do = wrap(off[k] - off[l])
                est, eo = float(tab.log_amp_rel[k] - tab.log_amp_rel[l]), float(wrap(tab.offset_h[k] - tab.offset_h[l]))
                lo, hi = np.quantile(d, [0.05, 0.95])
                olo, ohi = eo + np.quantile(wrap(do - eo), [0.05, 0.95])
                cd = comp["la"][k] - comp["la"][l]
                tests.append({**row, "test": "H429.1", "pair": f"{k} vs {l}", "log_ratio": est, "lo": lo, "hi": hi, "offset_h": eo,
                              "off_lo": olo, "off_hi": ohi, "inside_margin": bool(lo > -np.log(1.25) and hi < np.log(1.25) and olo > -1 and ohi < 1),
                              "companion_q05": float(cd.quantile(0.05)), "companion_q95": float(cd.quantile(0.95)),
                              "outside_companions": bool(est < cd.quantile(0.05) or est > cd.quantile(0.95))})
        if o == "colon":
            w = pb.groupby("compartment").donor.nunique()
            est = pooled(tab.log_amp_rel, COLON_PROLIF, w) - pooled(tab.log_amp_rel, COLON_DIFF, w)
            b = pooled(la, COLON_PROLIF, w) - pooled(la, COLON_DIFF, w)
            cr = pooled(comp["la"], COLON_PROLIF, w) - pooled(comp["la"], COLON_DIFF, w)
            hi = float(np.quantile(b, 0.95))
            q05 = float(np.quantile(cr, 0.05))
            tests.append({**row, "test": "H429.2", "log_ratio": float(est), "lo": float(np.quantile(b, 0.05)), "hi": hi,
                          "companion_q05": q05, "passes": bool(est < 0 and hi < 0 and est < q05)})
    pd.DataFrame(types).to_csv(OUT / "score_types.csv", index=False)
    pd.DataFrame(tests).to_csv(OUT / "score_tests.csv", index=False)


def _companion_points(o, pb, anc, sets, jobs):
    genes = sets[sets.organ == o].sort_values("set").genes.tolist()
    st = dict(pb={o: pb}, anchors={o: anc}, nbs=0, sets={o: genes}, donors={o: pb.groupby('compartment').donor.nunique()})
    rows = []
    with Pool(jobs, initializer=init, initargs=(st,)) as p:
        for _, _, r, _ in p.imap_unordered(task, [(o, j) for j in range(len(genes))]):
            if r is not None:
                rows.append(r["point"].log_amp_rel)
    return dict(la=pd.DataFrame(rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    {"power": power, "score": score}[a.stage](min(a.jobs, 4))
