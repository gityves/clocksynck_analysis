"""A432: is the PER1 deficit a tumour-environment effect on epithelium?
(registered in paper/docs/registered_experiments.md, A432; one scoring run, power gate first.)

Per cohort (A431 D2 cohorts: copy-number calls, paired adjacent-normal sample) and gene g over patients i:
  E_ig   = copy-number-normal epithelium of the tumour sample - adjacent-normal epithelium   (>= 50 cells each)
  DiD_ig = E_ig - (tumour-sample fibroblasts - adjacent-sample fibroblasts)                  (patients with both fibroblast rows)
  contrast_ig = a_g + b_IEG dIEG_i + e   (A431 model without the sampling term; dIEG = epithelium contrast)
pooled by REML + HKSJ; companions: 200 expression-decile-matched gene sets per cohort (reference = adjacent-normal epithelium).

    python -I a432.py --stage build [--jobs 3]   pseudobulks of the copy-number-normal tumour epithelium (rebuilt from stored calls),
                                                  adjacent-normal epithelium and fibroblasts -> $SCCC_DATA/cache_a432
    python -I a432.py --stage power              counts.csv, power.csv (companions only; PER1 / RORA / PER3 values never computed)
    python -I a432.py --stage score [--smoke --out DIR]   (refuses to run without power.csv)
--smoke: labels (tumour-sample vs adjacent) swapped at random within patient, separately for epithelium and fibroblasts."""
import argparse
import sys
import warnings
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--stage", choices=["build", "power", "score"], required=True)
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--jobs", type=int, default=3)
ap.add_argument("--out", type=Path, default=HERE.parent / "output" / "a432")
args = ap.parse_args()
args.jobs = min(args.jobs, 4)
OUT = args.out
if args.smoke:
    assert OUT != HERE.parent / "output" / "a432", "--smoke needs --out DIR"
OUT.mkdir(parents=True, exist_ok=True)
sys.argv = ["a431", "--stage", "score", "--out", str(OUT)]
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import a431 as C  # noqa: E402
from a431 import A, B, L, M, GENES, IEG, ols, holm, limit_threads, canonical, say  # noqa: E402

CACHE = C.DATA / "cache_a432"
NONMAL, NORM, TF, AF = "tumour:epithelial_nonmalignant", C.NORM, "tumour:fibroblast", "adjacent_normal:fibroblast"
MIN_CELLS, MIN_PAT, N_SETS, MDE_K, MDE_MAX = 50, 4, 200, 2.49, 0.40
PRIMARY = "PER1"


# ---- build ---------------------------------------------------------------------------------------------------------------------------
def d2_cohorts():
    return sorted(f.stem for f in C.CACHE.glob("*.parquet")
                  if (pd.read_parquet(f, columns=["compartment"]).compartment == C.MALC).any())


def build_one(study):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    f = CACHE / f"{study}.parquet"
    if f.exists():
        return study, "cached"
    try:
        M.K.install()
        pb = M.table(study)
        pb = pb.drop_duplicates(["donor", "compartment"]).set_index(["donor", "compartment"])
        pts = sorted({d for d, c in pb.index if c == NORM})
        calls = L.new_calls(study) if study in L.NEW else L.ST.read_calls(study)
        us, _ = L.ST.units(study)
        us = [u for u in L.ST.majority_chemistry(us) if u[1] in set(pts)]
        want = (NONMAL, NORM, TF, AF)
        sums, depth, cells, genes = {}, {}, {}, None
        for sample, patient, kind, load, chem, _ in us:
            X, _g, umi, comp, barcodes, sym = load()
            lab = L.B._labels(comp, kind, sample, barcodes, calls)
            genes = pd.Index(sym) if genes is None else genes
            for c in want:
                i = np.flatnonzero(lab == c)
                if len(i):
                    k = (patient, c)
                    sums[k] = sums.get(k, 0) + np.asarray(X[i].sum(0)).ravel()
                    depth[k] = depth.get(k, 0) + float(umi[i].sum())
                    cells[k] = cells.get(k, 0) + len(i)
        keys = sorted(sums)
        G = pd.DataFrame(np.vstack([sums[k] for k in keys]).astype(np.float32), columns=genes)
        G.columns = [canonical(str(g)) for g in G.columns]
        G = G.T.groupby(level=0).sum().T
        meta = pd.DataFrame({"donor": [k[0] for k in keys], "compartment": [k[1] for k in keys], "depth": [depth[k] for k in keys],
                             "cells_raw": [cells[k] for k in keys]})
        # n_cells: A149 table row for NORM / fibroblasts (>= 50 cells, sample median UMI >= 1,500); counted cells for the called-normal rows
        meta["n_cells"] = [cells[k] if k[1] == NONMAL else (pb.n_cells.get(k, np.nan)) for k in keys]
        G = pd.concat([meta, G.reset_index(drop=True)], axis=1)
        G["cancer"] = M.cancer(study)
        CACHE.mkdir(parents=True, exist_ok=True)
        G.to_parquet(f)
        return study, f"ok {G.shape}"
    except Exception as e:  # noqa: BLE001
        return study, f"ERROR {type(e).__name__}: {e}"[:300]


def stage_build():
    CACHE.mkdir(parents=True, exist_ok=True)
    res = Parallel(n_jobs=args.jobs)(delayed(build_one)(s) for s in d2_cohorts())
    for s, r in res:
        say(s, r)
    pd.DataFrame(res, columns=["study", "status"]).to_csv(CACHE / "build_status.csv", index=False)


# ---- data layer ----------------------------------------------------------------------------------------------------------------------
GMETA = ["donor", "compartment", "depth", "cells_raw", "n_cells", "cancer"]


def l2(G, idx, gc):
    X = G.loc[idx, gc].to_numpy(np.float64)
    return np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1.0)


def cohorts(rng_swap):
    """Per cohort: patients with E (called-normal >= 50, adjacent epithelium >= 50) and the DiD subset (both fibroblast rows)."""
    out = []
    for f in sorted(CACHE.glob("*.parquet")):
        G = pd.read_parquet(f)
        G = G[G.n_cells.notna() & (G.n_cells >= MIN_CELLS)].reset_index(drop=True)
        gc = [c for c in G.columns if c not in GMETA and G[c].notna().all()]
        rows = {c: dict(zip(G.donor[G.compartment == c], G.index[G.compartment == c])) for c in (NONMAL, NORM, TF, AF)}
        pe = sorted(set(rows[NONMAL]) & set(rows[NORM]))
        if len(pe) < MIN_PAT:
            continue
        pf = [p for p in pe if p in rows[TF] and p in rows[AF]]
        it, ir = [rows[NONMAL][p] for p in pe], [rows[NORM][p] for p in pe]
        if rng_swap is not None:
            s = rng_swap.random(len(pe)) < 0.5
            it, ir = [r if x else t for t, r, x in zip(it, ir, s)], [t if x else r for t, r, x in zip(it, ir, s)]
        T, R = l2(G, it, gc), l2(G, ir, gc)
        ft = fa = None
        if len(pf) >= MIN_PAT:
            a, b = [rows[TF][p] for p in pf], [rows[AF][p] for p in pf]
            if rng_swap is not None:
                s = rng_swap.random(len(pf)) < 0.5
                a, b = [y if x else w for w, y, x in zip(a, b, s)], [w if x else y for w, y, x in zip(a, b, s)]
            ft, fa = l2(G, a, gc), l2(G, b, gc)
        out.append(dict(cohort=f.stem, cancer=G.cancer.iloc[0], genes=pd.Index(gc), pe=pe, pf=pf, T=T, R=R, FT=ft, FA=fa,
                        cells=G.loc[it, "n_cells"].to_numpy(float), cells_ref=G.loc[ir, "n_cells"].to_numpy(float),
                        umi=(G.loc[it, "depth"] / G.loc[it, "cells_raw"]).to_numpy(), umi_ref=(G.loc[ir, "depth"] / G.loc[ir, "n_cells"]).to_numpy()))
    return out


def dieg_of(co):
    P = dict(genes=co["genes"], T=co["T"], R=co["R"])
    return C.ieg_score(P)[0]


def fdiff(co):
    """tumour - adjacent fibroblast difference of the patients with both fibroblast rows (aligned to co['pf'] order)."""
    return None if co["FT"] is None else co["FT"] - co["FA"]


def cohort_fits(co, genes, nsets, with_own):
    """For each gene: own E / DiD fits (if with_own) and companion fits (nsets random genes of the same reference decile). Deterministic
    per (cohort, gene) so the power stage and the score stage draw the same sets."""
    genes_idx = co["genes"]
    n = len(co["pe"])
    dieg = dieg_of(co)
    dE = co["T"] - co["R"]
    pos = {p: i for i, p in enumerate(co["pe"])}
    sub = np.array([pos[p] for p in co["pf"]]) if co["FT"] is not None else None
    dF = fdiff(co)
    P = dict(genes=genes_idx, R=co["R"])
    cand, dec, edges, mref = C.decile_pools(P, None)
    out = {}
    for g in genes:
        if g not in genes_idx:
            continue
        gi = genes_idx.get_loc(g)
        rng = np.random.default_rng([432, 0, zlib.crc32(co["cohort"].encode()), GENES.index(g)])
        pool = cand[dec == np.digitize(mref[gi], edges)]
        pool = pool[pool != gi]
        pick = rng.choice(pool, nsets, replace=True)
        X = np.column_stack([np.ones(n), dieg])
        r = dict(comp_E=ols(dE[:, pick], X))
        if sub is not None:
            Xs = np.column_stack([np.ones(len(sub)), dieg[sub]])
            r["comp_D"] = ols(dE[sub][:, pick] - dF[:, pick], Xs)
        if with_own:
            y = dE[:, gi]
            r["E"] = (ols(y[:, None], X), y.mean(), y.std(ddof=1) / np.sqrt(n))
            if sub is not None:
                yd = dE[sub][:, gi] - dF[:, gi]
                r["D"] = (ols(yd[:, None], Xs), yd.mean(), yd.std(ddof=1) / np.sqrt(len(sub)), dF[:, gi].mean())
        out[g] = r
    return out


def pool_companions(fits, genes, which, nsets):
    """pooled companion intercepts per gene and set (REML point estimate over cohorts having the contrast)."""
    res = {}
    for g in genes:
        est, se = [], []
        for co, f in fits:
            v = f.get(g, {}).get(which)
            if v is not None:
                est.append(v[0][0]); se.append(v[1][0])
        if len(est) < 2:
            continue
        est, se = np.array(est), np.array(se)
        vals = []
        for k in range(nsets):
            r = A.pool(est[:, k], se[:, k])
            vals.append(np.nan if r is None else r["pooled"])
        res[g] = np.array(vals)
    return res


# ---- stages --------------------------------------------------------------------------------------------------------------------------
def counts_table(cos):
    rows = []
    for co in cos:
        rows.append(dict(level="cohort", cohort=co["cohort"], cancer=co["cancer"], patients_E=len(co["pe"]), patients_DiD=len(co["pf"]),
                         median_cells_called_normal=np.median(co["cells"]), median_cells_adjacent=np.median(co["cells_ref"]),
                         mean_umi_called_normal=np.median(co["umi"]), mean_umi_adjacent=np.median(co["umi_ref"])))
    c = pd.DataFrame(rows)
    agg = [dict(level="cancer", cohort="", cancer=k, cohorts=len(x), patients_E=x.patients_E.sum(), patients_DiD=x.patients_DiD.sum())
           for k, x in c.groupby("cancer")]
    agg.append(dict(level="all", cohort="", cancer="all", cohorts=len(c), patients_E=c.patients_E.sum(), patients_DiD=c.patients_DiD.sum(),
                    cohorts_DiD=int((c.patients_DiD >= MIN_PAT).sum())))
    return pd.concat([pd.DataFrame(agg), c], ignore_index=True)


def stage_power():
    cos = cohorts(None)
    counts_table(cos).to_csv(OUT / "counts.csv", index=False)
    say("counts written", len(cos), "cohorts")
    fits = [(co, cohort_fits(co, [PRIMARY], N_SETS, with_own=False)) for co in cos]     # companions only
    cE = pool_companions(fits, [PRIMARY], "comp_E", N_SETS)[PRIMARY]
    cD = pool_companions(fits, [PRIMARY], "comp_D", N_SETS).get(PRIMARY)
    sd = float(np.nanstd(cE))
    pw = dict(gene=PRIMARY, contrast="E", cohorts=len(cos), patients=sum(len(c["pe"]) for c in cos), n_sets=int(np.isfinite(cE).sum()),
              companion_sd=sd, companion_median=float(np.nanmedian(cE)), companion_q05=float(np.nanquantile(cE, .05)),
              mde=MDE_K * sd, mde_threshold=MDE_MAX, gate_pass=bool(MDE_K * sd <= MDE_MAX))
    rows = [pw]
    if cD is not None:
        rows.append(dict(gene=PRIMARY, contrast="DiD", cohorts=sum(len(c["pf"]) >= MIN_PAT for c in cos),
                         patients=sum(len(c["pf"]) for c in cos if len(c["pf"]) >= MIN_PAT), n_sets=int(np.isfinite(cD).sum()),
                         companion_sd=float(np.nanstd(cD)), companion_median=float(np.nanmedian(cD)),
                         companion_q05=float(np.nanquantile(cD, .05)), mde=MDE_K * float(np.nanstd(cD)), mde_threshold=MDE_MAX,
                         gate_pass=np.nan))
    pd.DataFrame(rows).to_csv(OUT / "power.csv", index=False)
    say("power written")


def stage_score():
    smoke = args.smoke
    pwf = OUT / "power.csv" if not smoke else HERE.parent / "output" / "a432" / "power.csv"
    assert pwf.exists(), "run --stage power first"
    gate = pd.read_csv(pwf)
    gate_E = gate[gate.contrast == "E"].iloc[0]
    nsets = 10 if smoke else N_SETS
    cos = cohorts(np.random.default_rng(1) if smoke else None)
    if smoke:
        counts_table(cos).to_csv(OUT / "counts.csv", index=False)
    fits = []
    for co in cos:
        fits.append((co, cohort_fits(co, GENES, nsets, with_own=True)))
        say(co["cohort"], "n", len(co["pe"]), len(co["pf"]))
    # per gene x cohort
    rows = []
    for co, f in fits:
        for g, r in f.items():
            row = dict(cohort=co["cohort"], cancer=co["cancer"], gene=g)
            (fe, de, se_e) = r["E"]
            row.update(n_E=len(co["pe"]), E_unadj=de, se_E_unadj=se_e)
            if fe is not None:
                row.update(E_a=fe[0][0, 0], se_E_a=fe[1][0, 0], E_b_ieg=fe[0][1, 0])
            if "D" in r:
                (fd, dd, se_d, dfm) = r["D"]
                row.update(n_D=len(co["pf"]), DiD_unadj=dd, se_DiD_unadj=se_d, fib_diff_mean=dfm)
                if fd is not None:
                    row.update(DiD_a=fd[0][0, 0], se_DiD_a=fd[1][0, 0])
            rows.append(row)
    pg = pd.DataFrame(rows)
    pg.to_csv(OUT / "per_gene_cohort.csv", index=False)
    out, comp_rows = [], []
    for name, a_, se_, un, sn, nn, wh in (("E", "E_a", "se_E_a", "E_unadj", "se_E_unadj", "n_E", "comp_E"),
                                           ("DiD", "DiD_a", "se_DiD_a", "DiD_unadj", "se_DiD_unadj", "n_D", "comp_D")):
        cp = pool_companions(fits, GENES, wh, nsets)
        for g in GENES:
            x = pg[pg.gene == g].dropna(subset=[a_])
            ra, ru = A.pool(x[a_], x[se_]), A.pool(x[un], x[sn])
            if ra is None or ru is None or g not in cp:
                continue
            c = cp[g]
            comp_rows += [dict(contrast=name, gene=g, set=k, a=v) for k, v in enumerate(c)]
            out.append(dict(contrast=name, gene=g, k_cohorts=ra["k"], n_patients=int(x[nn].sum()),
                            unadj=ru["pooled"], unadj_ci_lo=ru["ci_lo"], unadj_ci_hi=ru["ci_hi"],
                            a=ra["pooled"], a_ci_lo=ra["ci_lo"], a_ci_hi=ra["ci_hi"], a_se_hksj=ra["se_hksj"],
                            p_less_hksj=A.one_sided_p(ra, -1), tau=ra["tau"], I2=ra["I2"],
                            comp_q05=np.nanquantile(c, .05), comp_median=np.nanmedian(c), comp_q95=np.nanquantile(c, .95), comp_sd=np.nanstd(c),
                            comp_p_a_le=(1 + np.nansum(c <= ra["pooled"])) / (1 + np.isfinite(c).sum()), n_sets=int(np.isfinite(c).sum())))
    pooled = pd.DataFrame(out)
    pooled.to_csv(OUT / "pooled.csv", index=False)
    pd.DataFrame(comp_rows).to_csv(OUT / "companions_pooled.csv", index=False)
    # tests
    t = pooled[(pooled.gene == PRIMARY)].copy()
    t["hypothesis"] = t.contrast.map({"E": "H432.1", "DiD": "H432.2"})
    t["p_holm"] = holm(t.p_less_hksj)
    t["below_q05"] = t.a < t.comp_q05
    t["ci_hi_below_0"] = t.a_ci_hi < 0
    t["holds"] = (t.p_holm < 0.05) & t.below_q05
    t["gate_mde"] = gate_E.mde
    t["gate_pass"] = bool(gate_E.gate_pass)
    t["descriptive_only"] = not bool(gate_E.gate_pass)
    t["E_excluded_at_0.40"] = (t.a_ci_lo > -MDE_MAX) if True else np.nan
    t[["hypothesis", "contrast", "gene", "k_cohorts", "n_patients", "unadj", "a", "a_ci_lo", "a_ci_hi", "p_less_hksj", "p_holm", "ci_hi_below_0",
       "comp_q05", "comp_median", "comp_sd", "below_q05", "holds", "gate_mde", "gate_pass", "descriptive_only",
       "E_excluded_at_0.40"]].to_csv(OUT / "tests.csv", index=False)
    decomposition(cos, fits)
    pd.DataFrame(IMPL + [("smoke", str(smoke))], columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("done")


def decomposition(cos, fits):
    """D2 (malignant - adjacent) vs D1 (malignant - called-normal of the same sample, A423 rows) + E on the patients having all three."""
    rows = []
    for co, _ in fits:
        s = co["cohort"]
        f1, f2 = C.CACHE / f"{s}.parquet", C.A423C / f"split_{s}.parquet"
        if not (f1.exists() and f2.exists()):
            continue
        G1, G2 = pd.read_parquet(f1), pd.read_parquet(f2)
        G2 = G2[G2.compartment.isin([C.CALLN, C.CALLM])]
        G2 = G2.assign(donor=G2.donor.astype(str).str.split("|", n=1).str[1])
        r1 = {c: dict(zip(G1.donor[G1.compartment == c], G1.index[G1.compartment == c])) for c in (C.MALC, NORM)}
        r2 = {c: dict(zip(G2.donor[G2.compartment == c], G2.index[G2.compartment == c])) for c in (C.CALLN, C.CALLM)}
        pt = sorted(set(co["pe"]) & set(r1[C.MALC]) & set(r1[NORM]) & set(r2[C.CALLN]) & set(r2[C.CALLM]))
        if len(pt) < MIN_PAT:
            continue
        g1 = [c for c in G1.columns if c not in C.META and c != "cancer" and G1[c].notna().all()]
        g2 = [c for c in G2.columns if c not in C.META and c != "cancer" and G2[c].notna().all()]
        gc = [g for g in GENES if g in g1 and g in g2 and g in co["genes"]]
        d2 = l2(G1, [r1[C.MALC][p] for p in pt], g1) - l2(G1, [r1[NORM][p] for p in pt], g1)
        d1 = l2(G2, [r2[C.CALLM][p] for p in pt], g2) - l2(G2, [r2[C.CALLN][p] for p in pt], g2)
        ix = [co["pe"].index(p) for p in pt]
        e = (co["T"] - co["R"])[ix]
        for g in gc:
            v2, v1, ve = d2[:, g1.index(g)], d1[:, g2.index(g)], e[:, co["genes"].get_loc(g)]
            res = v2 - v1 - ve
            s1e = v1 + ve
            rows.append(dict(cohort=s, gene=g, n=len(pt), D2=v2.mean(), D1=v1.mean(), E=ve.mean(), D1_plus_E=(v1 + ve).mean(),
                             resid=res.mean(), se_D2=v2.std(ddof=1) / np.sqrt(len(pt)), se_D1=v1.std(ddof=1) / np.sqrt(len(pt)),
                             se_E=ve.std(ddof=1) / np.sqrt(len(pt)), se_resid=res.std(ddof=1) / np.sqrt(len(pt)),
                             se_D1_plus_E=s1e.std(ddof=1) / np.sqrt(len(pt))))
    pc = pd.DataFrame(rows)
    pc.to_csv(OUT / "decomposition_per_cohort.csv", index=False)
    out = []
    for g, x in pc.groupby("gene"):
        # a residual that is exactly 0 in every cohort has SE 0 (not poolable): report its mean and max |.| instead
        rr = {k: A.pool(x[k], x["se_" + k]) for k in ("D2", "D1", "E", "D1_plus_E")}
        if any(v is None for v in rr.values()):
            continue
        out.append(dict(gene=g, k_cohorts=len(x), n_patients=int(x.n.sum()), **{f"{k}_pooled": v["pooled"] for k, v in rr.items()},
                        **{f"{k}_ci_lo": v["ci_lo"] for k, v in rr.items()}, **{f"{k}_ci_hi": v["ci_hi"] for k, v in rr.items()},
                        resid_mean_over_cohorts=x.resid.mean(), resid_max_abs_cohort=x.resid.abs().max(),
                        resid_max_abs_se=x.se_resid.max()))
    pd.DataFrame(out).to_csv(OUT / "decomposition.csv", index=False)


IMPL = [
    ("rows", "copy-number-normal tumour-sample epithelium = cells labelled tumour:epithelial_nonmalignant by a149_lib / cancer_sc `_labels` with the stored "
             "A149 / A388 calls (`ST.read_calls` or `L.new_calls`), rebuilt from raw counts in cache_a432 (the A431 / A423 caches hold only the "
             "malignant and, in A423, called-normal rows of patients having both >= 50); cells counted from labels, >= 50 required. "
             "Adjacent-normal epithelium and fibroblast rows: n_cells from the A149 / A227 table (>= 50 cells, sample median UMI >= 1,500)"),
    ("cohorts", "the 17 A431 D2 cohorts (those with tumour:malignant rows in cache_a431); patients = every patient of the cohort with both epithelium "
                "rows (not required to have >= 50 malignant cells); DiD: patients with both fibroblast rows, cohort needs >= 4 such patients"),
    ("scale", "log2(CPM + 1), CPM on the row's own genome-wide library (as A431)"),
    ("model", "contrast ~ 1 + dIEG (A431 model without y_hat); dIEG = adjacent-sample-reference epithelium contrast (called-normal minus adjacent), "
              "z over the cohort's two epithelium rows per patient; used for DiD as well (patient subset)"),
    ("DiD", "E_ig - (tumour-sample fibroblast - adjacent-sample fibroblast)_ig, same gene; fibroblast difference not IEG-adjusted separately"),
    ("companions", "per cohort and gene: 200 random non-clock non-IEG genes from the same decile of the adjacent-epithelium mean log2 CPM (A431 rule); "
                   "rng seed [432, 0, crc32(cohort), gene index] so power and score draw identical sets; companions for DiD use the same genes with "
                   "their fibroblast differences; pooled per set by REML over cohorts; q05 over sets"),
    ("power gate", "stage power: companions only (the clock genes' own values are not computed); MDE = 2.49 x SD of the 200 pooled companion E values "
                   "of PER1's decile sets; gate passes if MDE <= 0.40; DiD companion SD given beside (not gated)"),
    ("decision", "holds = Holm (2) one-sided HKSJ p (a < 0) < 0.05 and a < companion q05; descriptive_only if the gate fails; E_excluded_at_0.40 = "
                 "HKSJ lower bound of E above -0.40"),
    ("decomposition", "per cohort on patients with E, D2 (A431 D2 rows) and D1 (A423 called-malignant / called-normal rows, >= 50 each): unadjusted mean D2, D1, E, "
                      "D1 + E and the patient-level residual D2 - D1 - E; pooled over cohorts (>= 2) by REML + HKSJ; genes present in all three tables"),
    ("decomposition pooling", "D1 + E pooled from the patient-level sums (own SE); the residual D2 - D1 - E is reported as mean and max over cohorts, not pooled"),
    ("UMI", "mean UMI per cell = depth / cells (the called-normal row uses the counted cells)"),
]

if __name__ == "__main__":
    {"build": stage_build, "power": stage_power, "score": stage_score}[args.stage]()
