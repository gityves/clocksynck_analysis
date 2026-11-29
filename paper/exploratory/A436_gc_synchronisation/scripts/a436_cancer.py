"""A436 part A (registered in paper/docs/registered_experiments.md, "A436"): do cancer cells that hear the glucocorticoid
signal better than their own tumour stroma keep more of the tumour's time?

Pool, hosts, y and statistics as A410 / A411 (`a410.py`: 12 P401 cancers, 574 patients, tumour-stroma host, y = per-patient
malignant contribution Re(m conj(b h)) / mean |m|^2, stratum-centred, covariate-residualised, patient-weighted pooled slope).
x is relative to the same tumour: for every genome-wide gene, z (within cancer x cohort) of log2 CPM in the malignant pseudobulk
minus the same z in the tumour stromal pseudobulk (fibroblast + endothelial + mural counts of the patient summed); scores are
means over genes.
  x1  GC score FKBP5 TSC22D3 ZBTB16 KLF9 DUSP1 (sensitivities: without DUSP1; A136 set FKBP5 TSC22D3 ZBTB16 KLF15 DDIT4)
  x2  NR3C1
  covariate added to A410's: relative immediate-early score (FOS FOSB JUN JUNB EGR1 EGR2 EGR3 IER2 ATF3 NR4A1)
A cohort whose frame lacks a GC gene or NR3C1 has no x and drops out (counts.csv).
  power  counts, pooled-slope null from 2,000 within-cohort shuffles of x (seed [436, 9]), MDE = 2.49 SD, scored if <= 0.20; sizes
         of the decile pools of the x companions   -> output/{counts,power,companion_pools}.csv
         (NO observed relation of any x with y or with any contribution is computed or written)
  score  H436.1 / H436.2: one-sided permutation p (10,000), y companions (200 matched [436, 0], responsive [436, 1] pseudo-
         waveforms), x companions (200 random relative 5-gene scores [436, 2]; 200 random genes of NR3C1's decile [436, 3]),
         Holm over the scored hypotheses; descriptive: sensitivities, host-phase-free x (A403c), 13-gene y without PER1,
         tumour-fibroblast y, per-cancer slopes with 90 % bootstrap, copy-number-called cohorts alone
                                                 -> output/{tests,per_cancer,companions_y,companions_x}.csv
    python a436_cancer.py --stage power|score [--jobs 4] [--genome-jobs 2] [--smoke]       (long: paper/common/run.sh)
--smoke: first sources only, no pool assertions, output to output/smoke/.
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A401_cancer_timekeeping" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import a403_a405_score as S  # noqa: E402
from a402_a405 import ANCH, BASE, CORE, META, U, B, cancer_hosts, cs, loudness_frame, log, trim  # noqa: E402
from a403c import phase_free  # noqa: E402
from a410 import COVS, MALT, FIB, N_BOOT, N_PERM, N_SET, GATE, contrib, perm_null, pooled_slope, units  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

OUT = HERE.parent / "output"
SEED = 436
SETS = {"GC": "FKBP5 TSC22D3 ZBTB16 KLF9 DUSP1",
        "GC_noDUSP1": "FKBP5 TSC22D3 ZBTB16 KLF9",
        "GC_A136": "FKBP5 TSC22D3 ZBTB16 KLF15 DDIT4",
        "NR3C1": "NR3C1",
        "IEG": "FOS FOSB JUN JUNB EGR1 EGR2 EGR3 IER2 ATF3 NR4A1"}
SETS = {k: [canonical(g) for g in v.split()] for k, v in SETS.items()}
REQUIRED = SETS["GC"] + SETS["NR3C1"]            # a cohort lacking one has no x
XCOL = {"GC": "x1", "GC_noDUSP1": "x1_nodusp", "GC_A136": "x1_a136", "NR3C1": "x2", "IEG": "rel_ieg"}
COVS436 = COVS + ["rel_ieg"]
EXTRA = [g for g in SETS["GC_A136"] if g not in SETS["GC"]]
CLOCK = set(cs.gtex().genes) | set(BASE.genes) | set(CORE.genes) | {"PER1"}
EXCLUDED = CLOCK | {g for v in SETS.values() for g in v}


def zgrp(df, key):
    """z (population SD) of every column within the groups `key`; zero-variance -> NaN."""
    g = df.groupby(key)
    return (df - g.transform("mean")) / g.transform(lambda x: x.std(ddof=0)).replace(0, np.nan)


def lcpm(M, genes):
    return pd.DataFrame(np.log2(M[genes].to_numpy(np.float64) / M.depth.to_numpy(np.float64)[:, None] * 1e6 + 1),
                        index=M.donor.to_numpy() if "donor" in M else M.index, columns=genes)


def relative_expression(frames, donors, cancers):
    """Per source frame that has the required genes: log2 CPM of the malignant and the summed tumour-stroma pseudobulk of every
    patient of the retained cancers, on the genes shared by the retained frames. Returns (R: z_mal - z_stroma, patients x genes;
    malignant mean log2 CPM per gene; detection fraction; frame table)."""
    ok = {s: all(g in f.columns for g in REQUIRED) for s, f in frames.items()}
    keep = [s for s in frames if ok[s]]
    common = sorted(set.intersection(*[set(frames[s].columns) for s in keep]) - set(META))
    lm, ls, canc = [], [], []
    for s in keep:
        f = frames[s]
        for c in cancers:
            ids = set(donors[donors.cancer == c].donor)
            M = f[f.donor.isin(ids) & (f.compartment == MALT)].drop_duplicates("donor")
            T = f[f.donor.isin(ids) & f.compartment.isin(ANCH)]
            if not len(M) or not len(T):
                continue
            cols = common + [g for g in EXTRA if g in f.columns and g not in common]  # A136-set genes not in every frame: NaN where absent
            St = T.groupby("donor")[cols + ["depth"]].sum()
            both = M.donor[M.donor.isin(St.index)].to_numpy()
            M = M.set_index("donor").loc[both]
            lm.append(lcpm(M.reset_index(), cols))
            ls.append(lcpm(St.loc[both], cols))
            canc += [c] * len(both)
    Lm, Ls = pd.concat(lm), pd.concat(ls)
    key = pd.Series([f"{c}|{d.split('|')[0]}" for c, d in zip(canc, Lm.index)], index=Lm.index)
    R = (zgrp(Lm, key) - zgrp(Ls, key)).astype(np.float32)
    det = pd.concat([(Lm > 0).mean(), (Ls > 0).mean()], axis=1).min(axis=1)
    return R, Lm.mean(), det, pd.DataFrame({"source": list(frames), "has_required_genes": [ok[s] for s in frames]})


def x_table(R, genes_by_set):
    """Patient x score table from the relative matrix (mean over the present genes of each set)."""
    out = {}
    for k, gl in genes_by_set.items():
        g = [x for x in gl if x in R.columns]
        out[XCOL[k]] = R[g].mean(axis=1, skipna=(k == "IEG")) if len(g) == len(gl) else pd.Series(np.nan, index=R.index)
    return pd.DataFrame(out)


def decile_pools(mean_mal, det):
    """Decile (of the malignant mean log2 CPM, over detected non-clock non-IEG non-GC genes plus the target genes) of every target
    gene and the pool of eligible genes in the same decile (target excluded)."""
    targets = sorted({g for k in ("GC", "NR3C1") for g in SETS[k]})
    elig = mean_mal[(det >= 0.5) & ~mean_mal.index.isin(EXCLUDED)]
    base = pd.concat([elig, mean_mal.reindex(targets)])
    dec = pd.qcut(base.rank(method="first"), 10, labels=False)
    pools = {g: [x for x in elig.index[dec.reindex(elig.index) == dec[g]] if x != g] for g in targets}
    rows = [dict(gene=g, decile=int(dec[g]), mean_log2cpm_malignant=float(mean_mal[g]), pool_size=len(pools[g])) for g in targets]
    return pools, pd.DataFrame(rows), len(elig)


def build(args):
    """Patient table (y, x scores, covariates, host phase), hosts, malignant frames for the y companions, relative matrix."""
    frames, donors, f388 = U.pool_sources(args, OUT)
    from joblib.externals.loky import get_reusable_executor
    get_reusable_executor().shutdown(wait=True)
    p401 = pd.read_csv(U.OUT / "power" / "p401.csv")
    cancers = [c for c in p401[(p401.readout.astype(str) == "14") & p401.p401_pass].cancer if c in set(donors.cancer) and c != "unspecified"]
    donors = donors[donors.cancer.isin(cancers)].reset_index(drop=True)
    hosts = cancer_hosts(frames, donors, cancers)
    R, mean_mal, det, ftab = relative_expression(frames, donors, list(hosts))
    mal = {}
    for c in hosts:
        ids = set(donors[donors.cancer == c].donor)
        parts = [f[f.donor.isin(ids) & (f.compartment == MALT)] for f in frames.values()]
        Mc = pd.concat([p for p in parts if len(p)], join="inner", ignore_index=True)
        mal[c] = Mc[sorted(set(hosts[c]["Gc"].columns) & set(Mc.columns))].reset_index(drop=True)
    coh = pd.read_csv(B.FEAS.parent / "cohorts.csv").set_index("study").malignant_label
    cnv = {s for s in f388 if s not in B.BREAST and coh.get(s) == "tumour:malignant"}
    frames.clear()
    trim()
    loud = loudness_frame(hosts)
    if not args.smoke:
        assert len(hosts) == 12 and len(loud) == 574, "pool differs from A403"
    X = x_table(R, SETS)
    rows = []
    for c, Mc in mal.items():
        h = hosts[c]
        m1 = Mc.drop_duplicates("donor").set_index("donor")
        y = contrib(Mc.drop_duplicates("donor"), h["host"], h["stratum"], BASE)
        Gc = h["Gc"]
        yf = contrib(Gc[Gc.compartment == FIB].drop_duplicates("donor"), h["host"], h["stratum"], BASE) if (Gc.compartment == FIB).any() else pd.Series(dtype=float)
        d = pd.DataFrame({"y": y, "y_fib": yf}).reindex(y.index)
        d["log_mal_depth"] = np.log(m1.depth.reindex(d.index).astype(float))
        d["log_mal_cells"] = np.log(m1.n_cells.reindex(d.index).astype(float))
        d["phi"] = np.angle((h["host"].x + 1j * h["host"].y).reindex(d.index).to_numpy())
        d["cancer"] = c
        rows.append(d.rename_axis("donor").reset_index())
    df = pd.concat(rows, ignore_index=True).merge(S.covariates(hosts), on="donor", how="left")
    df = df.merge(X, left_on="donor", right_index=True, how="left")
    df["cohort"] = df.donor.str.split("|").str[0]
    df["stratum"] = df.donor.map(loud.set_index("donor").stratum)
    df["cnv_called"] = df.cohort.isin(cnv)
    log(f"table: {len(df)} patients; y in {df.y.notna().sum()}, x1 in {df.x1.notna().sum()}, x2 in {df.x2.notna().sum()}")
    return df, hosts, mal, R, mean_mal, det, ftab


def counts_table(df, ftab):
    rows = []
    for (c, k), g in df.groupby(["cancer", "cohort"]):
        row = dict(cancer=c, cohort=k, cnv_called=bool(g.cnv_called.iloc[0]), patients_y=int(g.y.notna().sum()),
                   patients_x1=int(g.x1.notna().sum()), patients_x2=int(g.x2.notna().sum()), patients_rel_ieg=int(g.rel_ieg.notna().sum()))
        for col in ("x1", "x2"):
            u = units(g, "y", col, COVS436)
            row[f"in_slope_{col}"] = bool(u)
        row["reason_dropped"] = "" if row["in_slope_x1"] else (
            "no genome-wide GC / NR3C1 genes or stroma" if row["patients_x1"] == 0 else "fewer than 4 patients or no variance")
        rows.append(row)
    return pd.DataFrame(rows)


def p_one(obs, nul):
    return float((np.sum(nul >= obs - 1e-12) + 1) / (len(nul) + 1))


def stage_power(args):
    df, _, _, R, mean_mal, det, ftab = build(args)
    pools, P, n_elig = decile_pools(mean_mal, det)
    P.assign(eligible_genes=n_elig, n_sets_5gene=N_SET, n_sets_single=N_SET).to_csv(OUT / "companion_pools.csv", index=False)
    C = counts_table(df, ftab)
    C.to_csv(OUT / "counts.csv", index=False)
    rows = []
    for lab, col in (("H436.1 relative GC score", "x1"), ("H436.2 relative NR3C1", "x2"),
                     ("sensitivity: GC without DUSP1", "x1_nodusp"), ("sensitivity: A136 set", "x1_a136")):
        un = units(df, "y", col, COVS436)
        nul = perm_null(un, 2000, [SEED, 9])
        sd = float(nul.std())
        rows.append(dict(x=lab, column=col, patients_y=int(df.y.notna().sum()), patients_x=int(df[col].notna().sum()),
                         patients=int(sum(u["n"] for u in un)), cohorts=len(un), null_mean=float(nul.mean()), null_sd=sd, mde=2.49 * sd,
                         gate=GATE, scored=bool(2.49 * sd <= GATE) if col in ("x1", "x2") else np.nan))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "power.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    log("counts per cancer\n" + C.groupby("cancer")[["patients_y", "patients_x1", "patients_x2", "in_slope_x1", "in_slope_x2"]].sum().to_string())
    log("cohorts not in the x1 slope\n" + C[~C.in_slope_x1][["cancer", "cohort", "patients_y", "patients_x1", "reason_dropped"]].to_string(index=False))
    log("pools\n" + P.to_string(index=False))
    log("power\n" + T.round(4).to_string(index=False))


def pseudo_one(c, Gc, Mc, classes, stratum, w):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    try:
        genes = sorted(set(w.genes) | set(BASE.genes))
        h = cs.Dataset(Gc[META + genes], anchors=classes, waveform=w, mixed_strata=True).host()
        return contrib(Mc.drop_duplicates("donor"), h, stratum, w)
    except Exception:  # noqa: BLE001  (pseudo waveform without a fit: no value)
        return pd.Series(dtype=float)


def slope_with(df, ycol, xcol, covs=COVS436):
    u = units(df, ycol, xcol, covs)
    return pooled_slope(u) if u else np.nan


def y_companions(df, hosts, mal, jobs):
    """Slopes of x1 and x2 on y from 200 matched / responsive pseudo-waveforms (as A410 `stage_score`)."""
    from clocksync.paired import pseudo_waveforms
    comp = {"matched": [[] for _ in range(N_SET)], "responsive": [[] for _ in range(N_SET)]}
    for c, Mc in mal.items():
        h = hosts[c]
        Gc = h["Gc"]
        genes = [g for g in Gc.columns if g not in META]
        frac = Gc[genes].div(Gc.depth, axis=0)
        lm = np.log(frac.mean() + 1e-12)[(Gc[genes].mean() >= 1) | frac.columns.isin(list(BASE.genes))]
        lm = lm[lm.index.isin(Mc.columns)]
        for code, fam in enumerate(("matched", "responsive")):
            ws = pseudo_waveforms(lm, N_SET, np.random.default_rng([SEED, code]), BASE, fam)
            res = Parallel(n_jobs=jobs)(delayed(pseudo_one)(c, Gc, Mc, h["classes"], h["stratum"], w) for w in ws)
            for j, r in enumerate(res):
                comp[fam][j].append(r)
        log(f"y companions {c}")
    rows = []
    for fam, sets in comp.items():
        for j, parts in enumerate(sets):
            yj = pd.concat(parts) if parts else pd.Series(dtype=float)
            d2 = df.drop(columns="y").merge(yj.rename("y"), left_on="donor", right_index=True)
            rows.append(dict(family=fam, set=j, slope_x1=slope_with(d2, "y", "x1"), slope_x2=slope_with(d2, "y", "x2")))
    return pd.DataFrame(rows)


def x_companions(df, R, pools, y_ok):
    """Slopes (observed y) of 200 random relative 5-gene scores (one gene per GC gene from its decile) and of 200 random genes
    of NR3C1's decile; seeds [436, 2] and [436, 3]."""
    rng5, rng1 = np.random.default_rng([SEED, 2]), np.random.default_rng([SEED, 3])
    rows, base = [], df.drop(columns=["x1", "x2"])
    for j in range(N_SET):
        gs = []
        for g in SETS["GC"]:
            gs.append(rng5.choice([x for x in pools[g] if x not in gs]))
        x = R[gs].mean(axis=1, skipna=True)
        rows.append(dict(family="random 5-gene score", set=j, genes=" ".join(gs),
                         slope=slope_with(base.assign(x1=base.donor.map(x), x2=0.0), "y", "x1")))
    for j in range(N_SET):
        g = str(rng1.choice(pools["NR3C1"]))
        rows.append(dict(family="random single gene", set=j, genes=g,
                         slope=slope_with(base.assign(x2=base.donor.map(R[g]), x1=0.0), "y", "x2")))
    return pd.DataFrame(rows)


def stage_score(args):
    pw = pd.read_csv(OUT / "power.csv").set_index("column")
    df, hosts, mal, R, mean_mal, det, ftab = build(args)
    pools, _, _ = decile_pools(mean_mal, det)
    Cy = y_companions(df, hosts, mal, args.jobs)
    Cy.to_csv(OUT / "companions_y.csv", index=False)
    Cx = x_companions(df, R, pools, None)
    Cx.to_csv(OUT / "companions_x.csv", index=False)
    rows = []
    for k, (hyp, col, xfam) in enumerate((("H436.1", "x1", "random 5-gene score"), ("H436.2", "x2", "random single gene"))):
        un = units(df, "y", col, COVS436)
        obs = pooled_slope(un)
        nul = perm_null(un, N_PERM, [SEED, 10 + k])
        row = dict(hypothesis=hyp, scored=bool(pw.loc[col, "scored"]), patients=int(sum(u["n"] for u in un)), cohorts=len(un), slope=obs,
                   null_sd=float(nul.std()), p_one_sided=p_one(obs, nul))
        for fam in ("matched", "responsive"):
            v = Cy[Cy.family == fam][f"slope_{col}"].dropna().to_numpy()
            row.update({f"y_{fam}_n": len(v), f"y_{fam}_q95": float(np.quantile(v, .95)), f"y_{fam}_pct": float(100 * np.mean(v < obs))})
        v = Cx[Cx.family == xfam].slope.dropna().to_numpy()
        row.update(x_companion_n=len(v), x_companion_q95=float(np.quantile(v, .95)), x_companion_pct=float(100 * np.mean(v < obs)))
        rows.append(row)
    T = pd.DataFrame(rows)
    sc = T[T.scored].sort_values("p_one_sided")  # Holm over the scored hypotheses
    T["p_holm"] = np.nan
    run = 0.0
    for i, ix in enumerate(sc.index):
        run = max(run, float(sc.p_one_sided.loc[ix]) * (len(sc) - i))
        T.loc[ix, "p_holm"] = min(1.0, run)
    T["pass"] = (T.scored & (T.p_holm < 0.05) & (T.slope > T.y_matched_q95) & (T.slope > T.x_companion_q95)).astype(bool)
    # descriptive variants of the same statistic
    var = []

    def add(lab, d, ycol, xcol, seed):
        u = units(d, ycol, xcol, COVS436)
        if not u:
            return
        nul = perm_null(u, N_PERM, [SEED, 20 + seed])
        o = pooled_slope(u)
        var.append(dict(hypothesis=lab, scored=False, patients=int(sum(w["n"] for w in u)), cohorts=len(u), slope=o, null_sd=float(nul.std()), p_one_sided=p_one(o, nul)))
    n = 0
    for lab, col in (("x1 without DUSP1", "x1_nodusp"), ("x1 A136 set", "x1_a136")):
        add(lab, df, "y", col, n)
        n += 1
    # x residualised on the host phase harmonics within stratum (A403c)
    d = df.copy()
    for col in ("x1", "x2"):
        ok = d[col].notna() & d.phi.notna()
        d.loc[ok, col + "_pf"] = phase_free(d.loc[ok, col].reset_index(drop=True), d.loc[ok, "phi"].to_numpy(),
                                            d.loc[ok, "stratum"].to_numpy(), d.loc[ok, "cancer"].to_numpy())[0].to_numpy()
    for col in ("x1", "x2"):
        add(f"{col} host-phase-free (A403c)", d, "y", col + "_pf", n)
        n += 1
    # 13-gene y without PER1
    w13 = BASE.drop("PER1")
    parts = []
    for c, Mc in mal.items():
        h = hosts[c]
        h13 = cs.Dataset(h["tab"][META + list(w13.genes)], anchors=h["classes"], waveform=w13, mixed_strata=True).host()
        parts.append(contrib(Mc.drop_duplicates("donor"), h13, h["stratum"], w13))
    d13 = df.drop(columns="y").merge(pd.concat(parts).rename("y"), left_on="donor", right_index=True)
    for col in ("x1", "x2"):
        add(f"y without PER1 (13 genes), {col}", d13, "y", col, n)
        n += 1
    for col in ("x1", "x2"):
        add(f"tumour-fibroblast contribution on {col}", df, "y_fib", col, n)
        n += 1
        add(f"copy-number-called cohorts only, {col}", df[df.cnv_called], "y", col, n)
        n += 1
    T = pd.concat([T, pd.DataFrame(var)], ignore_index=True)
    T.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("tests\n" + T.round(4).to_string(index=False))
    pc = []
    for c, dc in df.groupby("cancer"):
        for col in ("x1", "x2"):
            uc = units(dc, "y", col, COVS436)
            if not uc:
                continue
            rng = np.random.default_rng([SEED, 5, sum(map(ord, c)), int(col[1])])
            bs = []
            for _ in range(N_BOOT):
                idx = np.concatenate([rng.choice(g.index.to_numpy(), len(g)) for _, g in dc.groupby("cohort")])
                ub = units(dc.loc[idx].reset_index(drop=True), "y", col, COVS436)
                bs.append(pooled_slope(ub) if ub else np.nan)
            pc.append(dict(cancer=c, x=col, patients=int(sum(u["n"] for u in uc)), cohorts=len(uc), slope=pooled_slope(uc),
                           lo90=float(np.nanquantile(bs, .05)), hi90=float(np.nanquantile(bs, .95)), mean_contribution=float(dc.y.mean())))
    P = pd.DataFrame(pc)
    P.to_csv(OUT / "per_cancer.csv", index=False)
    log("per cancer\n" + P.round(4).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--genome-jobs", type=int, default=2)
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    global OUT
    if args.smoke:
        OUT = OUT / "smoke"
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    (stage_power if args.stage == "power" else stage_score)(args)
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
