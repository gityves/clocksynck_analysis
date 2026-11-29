"""A437: are cell-type phase offsets within an organ real, do louder types lead, and does glucocorticoid input set the lead?

Registered in paper/docs/registered_experiments.md (A437). Design, anchors, waveform and companion sets of A429 unchanged
(`a429.py` functions).

Parts
  h1h2   H437.1 (offset of every type against its companions' offsets), H437.2 (R = type-weighted mean over organs of the
         Spearman of log gain on offset; clock vs companions vs 200 clock bootstraps), D437 (i) detuning bound.
  mouse  H437.3: colon chrono-atlas arm C-DC (A273 design), compartments with timed coupling >= 0.5, Spearman of log timed
         amplitude on timed phase (centred on the circular mean), exact one-sided permutation p, leave-one-mouse-out signs.
  gc     H437.4: GC sharing excess per type (needs `a429_census.py --panel a437`) against offset; permutations within organ.

    paper/common/run.sh paper/exploratory/celltype_organ_atlas/scripts/a437.py --part h1h2 --jobs 6
Outputs (`../output/`): a437_types.csv, a437_tests.csv, a437_detuning.csv, a437_boot.parquet (clock replicates),
a437_companions.parquet (companion points), a437_mouse.csv, a437_gc_types.csv. Aggregates only.
"""
import argparse
import os
import itertools
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import a429 as B  # noqa: E402

OUT = B.OUT
ORGANS = B.ORGANS
SMOKE = bool(os.environ.get("A437_SMOKE"))  # 2 bootstraps, 3 companion sets per organ, outputs suffixed _smoke
N_BOOT, SEED = (2 if SMOKE else 200), 437
wrap = B.wrap


def circ_mean(h) -> float:
    h = np.asarray(h, float)
    h = h[np.isfinite(h)]
    return float(np.angle(np.exp(2j * np.pi * h / 24).mean()) * 24 / (2 * np.pi))


def R_stat(gain: dict, off: dict) -> tuple[float, dict]:
    """Type-weighted mean over organs of Spearman(log gain, offset); offsets wrapped around the organ's circular mean."""
    rho, n = {}, {}
    for o in gain:
        g, f = pd.Series(gain[o]), pd.Series(off[o])
        k = g.index.intersection(f.index)
        g, f = g[k].astype(float), f[k].astype(float)
        ok = g.notna() & f.notna()
        if ok.sum() < 4:
            continue
        rho[o] = spearmanr(g[ok], wrap(f[ok] - circ_mean(f[ok]))).statistic
        n[o] = int(ok.sum())
    tot = sum(n.values())
    return float(sum(n[o] * rho[o] for o in rho) / tot), rho


# ---- H437.1 / H437.2 / D437 (i) ---------------------------------------------------------------------------------

def companion_points(jobs: int) -> pd.DataFrame:
    """Point log gain and offset of every type for the 100 A429 companion sets of every organ (no bootstrap)."""
    sets = pd.read_csv(OUT / "a429_sets.csv")
    st = dict(pb={}, anchors={}, sets={}, donors={}, nbs=0)
    for o in ORGANS:
        pb, comps, anc, rule = B.setup_organ(o)
        st["pb"][o], st["anchors"][o] = pb, anc
        st["sets"][o] = sets[sets.organ == o].sort_values("set").genes.tolist()
        st["donors"][o] = pb.groupby("compartment").donor.nunique()
    todo = [(o, j) for o in ORGANS for j in range(3 if SMOKE else len(st["sets"][o]))]
    rows = []
    t0 = time.time()
    with Pool(jobs, initializer=B.init, initargs=(st,)) as p:
        for n, (o, j, r, err) in enumerate(p.imap_unordered(B.task, todo, chunksize=1)):
            if r is not None:
                pt = r["point"]
                rows += [dict(organ=o, set=j, type=k, log_gain=pt.log_amp_rel[k], offset_h=pt.offset_h[k]) for k in pt.index]
            if n % 50 == 0:
                print(f"companions {n}/{len(todo)} {time.time() - t0:.0f}s", flush=True)
    return pd.DataFrame(rows)


def clock_boot() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Clock-gene point table and 200 donor bootstraps per organ (A429 `boot_fit`, gate as A429)."""
    pts, reps = [], []
    for o in ORGANS:
        t0 = time.time()
        pb, comps, anc, rule = B.setup_organ(o)
        ds = B.make_dataset(pb, B.WF, anc)
        gate = ds.gate(n_perm=50 if SMOKE else 1000, seed=429)
        tab, la, off = B.boot_fit(ds, N_BOOT, seed=SEED, gate=gate)
        if tab is None:
            print(o, "gate failed", flush=True)
            continue
        pts.append(tab[["log_amp_rel", "offset_h", "n"]].rename(columns={"log_amp_rel": "log_gain"}).assign(organ=o)
                   .rename_axis("type").reset_index())
        for b in range(len(la)):
            reps += [dict(organ=o, rep=b, type=k, log_gain=la.iloc[b][k], offset_h=off.iloc[b][k]) for k in la.columns]
        print(f"{o} clock fit, {len(la)} bootstraps, {time.time() - t0:.0f}s", flush=True)
    return pd.concat(pts, ignore_index=True), pd.DataFrame(reps)


def detuning(pts: pd.DataFrame) -> pd.DataFrame:
    """D437 (i): per organ, log gain = c + log cos(offset - phi*) (phi* on a 0.05 h grid, types with |offset - phi*| < 6 h);
    share of the log-gain variance explained, and the gain ratio detuning alone could make given the phase spread."""
    rows = []
    for o, x in pts.groupby("organ"):
        g, f = x.log_gain.to_numpy(float), x.offset_h.to_numpy(float)
        best = None
        for ph in np.arange(-6, 6, 0.05):
            d = wrap(f - ph)
            if np.any(np.abs(d) >= 6):
                continue
            lc = np.log(np.cos(2 * np.pi * d / 24))
            c = np.mean(g - lc)
            sse = np.sum((g - c - lc) ** 2)
            if best is None or sse < best[0]:
                best = (sse, ph, lc)
        sse, ph, lc = best
        rows.append(dict(organ=o, types=len(x), phi_star_h=ph, r2_cos=1 - sse / np.sum((g - g.mean()) ** 2),
                         max_log_gain_range_detuning=float(lc.max() - lc.min()), log_gain_range=float(g.max() - g.min()),
                         gain_ratio_detuning=float(np.exp(lc.max() - lc.min())), gain_ratio_observed=float(np.exp(g.max() - g.min()))))
    return pd.DataFrame(rows)


def part_h1h2(jobs: int):
    pts, reps = clock_boot()
    reps.to_parquet(OUT / ("a437_boot" + ("_smoke" if SMOKE else "") + ".parquet"))
    comp = companion_points(jobs)
    comp.to_parquet(OUT / ("a437_companions" + ("_smoke" if SMOKE else "") + ".parquet"))
    lab = B.labels().rename(columns={"fine_type": "type"})
    # H437.1 per type
    types = []
    for _, r in pts.iterrows():
        o, k = r.organ, r.type
        b = reps[(reps.organ == o) & (reps.type == k)].offset_h.to_numpy(float)
        lo, hi = r.offset_h + np.quantile(wrap(b - r.offset_h), [0.05, 0.95])
        c = comp[(comp.organ == o) & (comp.type == k)].offset_h.to_numpy(float)
        cq05, cq95 = np.quantile(wrap(c), [0.05, 0.95]) if len(c) else (np.nan, np.nan)
        ci_excl = bool(lo > 0 or hi < 0)
        outside = bool(r.offset_h < cq05 or r.offset_h > cq95)
        fam = lab[(lab.organ == o) & (lab.type == k)].family
        types.append(dict(organ=o, type=k, family=fam.iloc[0] if len(fam) else "lymphocyte", donors=int(r.n),
                          log_gain=r.log_gain, offset_h=r.offset_h, offset_lo=lo, offset_hi=hi, companion_q05=cq05,
                          companion_q95=cq95, companion_sets=len(c), ci_excludes_0=ci_excl, outside_companions=outside,
                          beyond_companions=ci_excl and outside))
    types = pd.DataFrame(types)
    types.to_csv(OUT / ("a437_types" + ("_smoke" if SMOKE else "") + ".csv"), index=False)
    tests = []
    for o, x in types.groupby("organ"):
        csd = comp[comp.organ == o].groupby("set").offset_h.apply(B.circ_sd)
        sd = B.circ_sd(x.offset_h)
        tests.append(dict(test="H437.1", organ=o, types=len(x), beyond=int(x.beyond_companions.sum()),
                          expected_by_chance=0.1 * len(x), circ_sd_clock=sd, circ_sd_companion_median=float(csd.median()),
                          circ_sd_companion_q05=float(csd.quantile(0.05)), circ_sd_companion_q95=float(csd.quantile(0.95)),
                          frac_companion_sd_below_clock=float((csd < sd).mean())))
    # H437.2
    def R_of(df, drop_ly=False):
        if drop_ly:
            df = df[df.type != "lymphocytes"]
        g = {o: x.set_index("type").log_gain for o, x in df.groupby("organ")}
        f = {o: x.set_index("type").offset_h for o, x in df.groupby("organ")}
        return R_stat(g, f)
    for drop in (False, True):
        R, rho = R_of(pts, drop)
        Rc = np.array([R_of(x, drop)[0] for _, x in comp.groupby("set")])
        Rb = np.array([R_of(x, drop)[0] for _, x in reps.groupby("rep")])
        q05, ub = float(np.quantile(Rc, 0.05)), float(np.quantile(Rb, 0.95))
        tests.append(dict(test="H437.2" + (" (no lymphocytes)" if drop else ""), R=R, companion_q05=q05,
                          companion_median=float(np.median(Rc)), frac_companion_below=float((Rc <= R).mean()),
                          boot_lo=float(np.quantile(Rb, 0.05)), boot_ub95=ub,
                          passes=bool(R < q05 and ub < 0) if not drop else np.nan,
                          **{f"rho_{o}": v for o, v in rho.items()}))
    pd.DataFrame(tests).to_csv(OUT / ("a437_tests" + ("_smoke" if SMOKE else "") + ".csv"), index=False)
    detuning(pts).to_csv(OUT / ("a437_detuning" + ("_smoke" if SMOKE else "") + ".csv"), index=False)
    print(pd.DataFrame(tests).T.to_string())


# ---- H437.3 mouse ---------------------------------------------------------------------------------------------------

def part_mouse():
    sys.path.insert(0, str(HERE.parents[3]))
    import clocksync as cs
    from common import data
    A273 = HERE.parents[2] / "A273_pairwise_offset_truth" / "scripts"
    sys.path.insert(0, str(A273))
    import score_a273 as M

    pb, donors = data.load("colon_chrono")
    donors = donors.set_axis(donors.index.astype(str))
    rows, tests = [], []
    for arm in ("C-DC", "R-DC", "R-PC"):
        t = M.arm_table(pb, donors, arm)
        T = M.timed(t, donors)
        keep = T.index[T.coupling >= M.MIN_COUPLING]
        ph = pd.Series(wrap(T.clock_offset_h[keep] - circ_mean(T.clock_offset_h[keep])), index=keep)
        la = np.log(T.abs_amplitude[keep].astype(float))
        for k in T.index:
            rows.append(dict(arm=arm, compartment=k, timed_coupling=T.coupling[k], log_amplitude=np.log(T.abs_amplitude[k]),
                             phase_centred_h=ph[k] if k in keep else np.nan, rhythmic=k in keep))
        n = len(keep)
        rho = spearmanr(la, ph).statistic
        # one-sided permutation p: all n! orders of the phases for n <= 9, else 200,000 random orders
        r_la = rankdata(la) - (n + 1) / 2
        r_ph = rankdata(ph) - (n + 1) / 2
        perms = (np.array(list(itertools.permutations(r_ph))) if n <= 9 else
                 np.array([np.random.default_rng([SEED, i]).permutation(r_ph) for i in range(200_000)]))
        rp = perms @ r_la / np.sum(r_la ** 2)
        p = float(np.mean(rp <= rho + 1e-12))
        loo = []
        for m in sorted(t.donor.unique()):
            Tm = M.timed(t, donors, leave=m)
            km = [k for k in keep if k in Tm.index]
            loo.append(spearmanr(np.log(Tm.abs_amplitude[km].astype(float)),
                                 wrap(Tm.clock_offset_h[km] - circ_mean(Tm.clock_offset_h[km]))).statistic)
        loo = np.array(loo)
        tests.append(dict(test="H437.3" if arm == "C-DC" else "H437.3 descriptive", arm=arm, compartments=n, rho=rho, p_exact=p,
                          loo_min=float(loo.min()), loo_max=float(loo.max()), loo_all_negative=bool(np.all(loo < 0)),
                          passes=bool(rho < 0 and p < 0.05 and np.all(loo < 0)) if arm == "C-DC" else np.nan))
    pd.DataFrame(rows).to_csv(OUT / "a437_mouse_compartments.csv", index=False)
    pd.DataFrame(tests).to_csv(OUT / "a437_mouse.csv", index=False)
    print(pd.DataFrame(tests).to_string())


# ---- H437.4 glucocorticoid sharing ------------------------------------------------------------------------------------

GC = ["FKBP5", "TSC22D3", "ZBTB16", "KLF9"]


def sharing(pb: pd.DataFrame, genes: list[str]) -> pd.Series:
    """Per type: Pearson over donors of the type's score (mean log CPM of `genes`, centred within type x stratum) with the
    mean score of the donor's other types (leave-k-out)."""
    x = np.log1p(pb[genes].to_numpy(float) / pb.depth.to_numpy(float)[:, None] * 1e6).mean(1)
    d = pb[["donor", "compartment", "stratum"]].assign(s=x)
    d["s"] = d.s - d.groupby(["compartment", "stratum"]).s.transform("mean")
    W = d.pivot_table(index="donor", columns="compartment", values="s")
    out = {}
    for k in W.columns:
        others = W.drop(columns=k).mean(1)
        ok = W[k].notna() & W.drop(columns=k).notna().any(axis=1)
        out[k] = np.corrcoef(W[k][ok], others[ok])[0, 1] if ok.sum() >= 8 else np.nan
    return pd.Series(out)


def part_gc():
    sets = pd.read_csv(OUT / "a437_sets.csv")
    types = pd.read_csv(OUT / ("a437_types" + ("_smoke" if SMOKE else "") + ".csv"))
    rows = []
    for o in ORGANS:
        pb = pd.read_parquet(B.DATA / f"pseudobulk_{o}_a437.parquet")
        keep = B.table(o)[["donor", "compartment"]].drop_duplicates()
        pb = pb.merge(keep, on=["donor", "compartment"])
        s = sharing(pb, GC)
        cs_ = pd.concat([sharing(pb, g.split(";")) for g in sets[sets.organ == o].sort_values("set").genes], axis=1)
        nr = np.log1p(pb.NR3C1 / pb.depth * 1e6).groupby(pb.compartment).mean()
        gcl = np.log1p(pb[GC].div(pb.depth, axis=0) * 1e6).mean(1).groupby(pb.compartment).mean()
        for k in s.index:
            rows.append(dict(organ=o, type=k, gc_sharing=s[k], companion_sharing_median=float(cs_.loc[k].median()),
                             gc_excess=s[k] - float(cs_.loc[k].median()), nr3c1_logcpm=nr[k], gc_score_logcpm=gcl[k]))
    g = pd.DataFrame(rows).merge(types[["organ", "type", "log_gain", "offset_h"]], on=["organ", "type"])
    g.to_csv(OUT / "a437_gc_types.csv", index=False)
    rng = np.random.default_rng(SEED)

    def stat(df, col, partial=False):
        num, den = 0.0, 0
        for o, x in df.groupby("organ"):
            x = x.dropna(subset=[col, "offset_h", "log_gain"])
            if len(x) < 4:
                continue
            f = wrap(x.offset_h - circ_mean(x.offset_h))
            a, b = rankdata(x[col]), rankdata(f)
            if partial:  # rank regression: residuals of both ranks on the rank of log gain
                c = rankdata(x.log_gain)
                a = a - np.polyval(np.polyfit(c, a, 1), c)
                b = b - np.polyval(np.polyfit(c, b, 1), c)
            num += len(x) * np.corrcoef(a, b)[0, 1]
            den += len(x)
        return num / den

    def perm_p(df, col, partial=False, n=2000):
        obs = stat(df, col, partial)
        null = []
        for _ in range(n):
            d = df.copy()
            d[col] = d.groupby("organ")[col].transform(lambda v: rng.permutation(v.to_numpy()))
            null.append(stat(d, col, partial))
        return obs, float((np.sum(np.array(null) <= obs) + 1) / (n + 1))

    tests = []
    for label, df in (("all types", g), ("no lymphocytes", g[g.type != "lymphocytes"])):
        for col, partial in (("gc_excess", False), ("gc_excess", True), ("nr3c1_logcpm", False)):
            obs, p = perm_p(df, col, partial)
            primary = label == "all types" and col == "gc_excess" and not partial
            tests.append(dict(test="H437.4" if primary else "H437.4 reported", set=label, x=col, partial_log_gain=partial,
                              stat=obs, p_one_sided=p, passes=bool(obs < 0 and p < 0.05) if primary else np.nan))
    pd.DataFrame(tests).to_csv(OUT / "a437_gc_tests.csv", index=False)
    print(pd.DataFrame(tests).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["h1h2", "mouse", "gc"], required=True)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    from clocksync.config import limit_threads
    limit_threads(1 if a.part != "mouse" else 4)
    {"h1h2": lambda: part_h1h2(min(a.jobs, 6)), "mouse": part_mouse, "gc": part_gc}[a.part]()
