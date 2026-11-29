"""A439: is the lower glucocorticoid response specific to the cancer cells (vs tumour fibroblasts, endothelium, normal tumour epithelium)?
(registered in paper/docs/registered_experiments.md, A439; power stage first, then one scoring run.)

Readout (log2(CPM + 1) of genome-wide pseudobulks, as A431 / A432): dGC = mean over FKBP5 TSC22D3 ZBTB16 KLF9 DUSP1 of the log2 CPM
difference (tumour sample - adjacent-normal sample, same cell type); per cohort dGC = a + b dIEG + e (>= 4 patients), a pooled by REML + HKSJ.
Contrasts: Delta_mal (A431 D2), Delta_fib (D3f), Delta_endo (D3e), Delta_E (A432: copy-number-normal tumour epithelium - adjacent epithelium),
DiD = Delta_mal - Delta_fib (patients with D2 and D3f rows; dIEG differenced too). Companions: 200 random 5-gene scores (one gene per GC
gene from its decile of the adjacent-epithelium mean log2 CPM; non-clock, non-IEG, non-GC), seed [439, 0, crc32(cohort)], the same sets in every
contrast of a cohort. R_fib = Delta_fib / Delta_mal (DiD patients), R_E = Delta_E / Delta_mal (patients with E and D2 rows), R_endo likewise
(descriptive); one-sided 95 % upper bound from a cohort bootstrap (2,000 draws, seed [439, 1]).

    python -I a439.py --stage power                 counts.csv, power.csv  (BLIND: no GC / NR3C1 value of fibroblasts, endothelium, E; no DiD)
    python -I a439.py --stage score [--smoke --out DIR]    refuses to run without power.csv
--smoke: tumour / adjacent labels swapped at random within patient in every contrast; writes to --out only, prints nothing about estimates."""
import argparse
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--stage", choices=["power", "score"], required=True)
ap.add_argument("--smoke", action="store_true")
ap.add_argument("--out", type=Path, default=HERE.parent / "output" / "a439")
args = ap.parse_args()
OUT = args.out
if args.smoke:
    assert OUT != HERE.parent / "output" / "a439", "--smoke needs --out DIR"
OUT.mkdir(parents=True, exist_ok=True)
sys.argv = ["a432", "--stage", "power", "--out", str(OUT)]          # a432 / a431 parse sys.argv at import
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a432 as E  # noqa: E402
import a431 as C  # noqa: E402
from a431 import A, ols, say  # noqa: E402

GC = ["FKBP5", "TSC22D3", "ZBTB16", "KLF9", "DUSP1"]
VARIANTS = {"GC": GC, "GC_noDUSP1": [g for g in GC if g != "DUSP1"], "A136": ["FKBP5", "TSC22D3", "ZBTB16", "KLF15", "DDIT4"],
            "NR3C1": ["NR3C1"], "PER1": ["PER1"], **{g: [g] for g in GC}}
N_SETS, MIN_PAT, MDE_K, R0, Z95, HW_MAX, N_BOOT = 200, 4, 2.49, 0.5, 1.645, 0.5, 2000
EXCL = set(C.GENES) | set(C.IEG) | set(GC)
CONTRASTS = ("D2", "D3f", "D3e", "E")
recs_cancer = {}


# ---- data layer: one record per cohort and contrast ------------------------------------------------------------------------------------
def record(P, pts, picks, own):
    """Patient-level summaries of one contrast: dIEG, companion scores (patients x sets), and (own=True) the readouts of VARIANTS.
    `own` is False for every BLIND contrast in the power stage, so no GC / NR3C1 value of those contrasts is ever computed."""
    delta = P["T"] - P["R"]
    rec = dict(pts=np.asarray(pts), dieg=C.ieg_score(P)[0], comp=None, var={})
    if picks is not None:
        rec["comp"] = delta[:, picks].mean(2)                                 # picks: sets x 5 column indices
    if own:
        for k, gl in VARIANTS.items():
            ix = [P["genes"].get_loc(g) for g in gl if g in P["genes"]]
            if ix:
                rec["var"][k] = delta[:, ix].mean(1)
    return rec


def draw_picks(P, cohort):
    """sets x 5 gene columns (per GC gene, same decile of the adjacent-epithelium mean log2 CPM), seed [439, 0, crc32(cohort)]."""
    genes = P["genes"]
    cand, dec, edges, m = C.decile_pools(P, None)
    bad = {genes.get_loc(g) for g in EXCL if g in genes}
    keep = np.array([i not in bad for i in cand])
    cand, dec = cand[keep], dec[keep]
    rng = np.random.default_rng([439, 0, zlib.crc32(cohort.encode())])
    return np.array([rng.choice(cand[dec == np.digitize(m[genes.get_loc(g)], edges)], N_SETS, replace=True) for g in GC]).T


def load(smoke, own_blind):
    """{cohort: {contrast: record}}; own_blind = contrasts whose own readouts may be computed."""
    rng = np.random.default_rng(1) if smoke else None
    ecos = {co["cohort"]: co for co in E.cohorts(np.random.default_rng(2) if smoke else None)}
    recs = {}
    for f in sorted(C.CACHE.glob("*.parquet")):
        s = f.stem
        G = pd.read_parquet(f)
        G = G[G.n_cells.notna()].reset_index(drop=True)
        r, picks, names, gnames = {}, None, None, None
        for d in ("D2", "D3f", "D3e"):                                         # D2 first: it carries the decile reference
            a, b = C.D23[d]
            pt = sorted(set(G[G.compartment == a].donor) & set(G[G.compartment == b].donor))
            if len(pt) < MIN_PAT:
                continue
            P = C.prepare(dict(G=G, pts=pt, tgt=a, ref=b), rng)
            if d == "D2":
                picks = draw_picks(P, s)
                names, gnames = P["genes"].to_numpy()[picks], P["genes"]
            r[d] = record(P, pt, picks, d in own_blind)
        if s in ecos:
            co = ecos[s]
            P = dict(genes=co["genes"], T=co["T"], R=co["R"])
            ix = None
            if names is not None:
                ix = co["genes"].get_indexer(names.ravel()).reshape(names.shape)
                ok = (ix >= 0).all(1)                                           # sets whose genes all exist in the A432 table
                say(s, "E companion sets with all genes present:", int(ok.sum()), "of", len(ok))
                ix = ix[ok][np.arange(len(ix)) % ok.sum()]                      # the others are replaced by cycling the valid sets
            r["E"] = record(P, co["pe"], ix, "E" in own_blind)
        if r:
            recs[s] = dict(r, cancer=G.cancer.iloc[0])
        say(s, {k: len(v["pts"]) for k, v in r.items()})
        del G
    return recs


# ---- record algebra --------------------------------------------------------------------------------------------------------------------
def restrict(rec, pts):
    pos = {p: i for i, p in enumerate(rec["pts"])}
    ix = [pos[p] for p in pts]
    return dict(pts=np.asarray(pts), dieg=rec["dieg"][ix], comp=None if rec["comp"] is None else rec["comp"][ix],
                var={k: v[ix] for k, v in rec["var"].items()})


def both(a, b):
    """records of two contrasts on their common patients (sorted)."""
    pts = sorted(set(a["pts"]) & set(b["pts"]))
    return (restrict(a, pts), restrict(b, pts)) if len(pts) >= MIN_PAT else (None, None)


def did(a, b):
    """a - b on common patients (dIEG, companion scores and readouts differenced)."""
    ra, rb = both(a, b)
    if ra is None:
        return None
    return dict(pts=ra["pts"], dieg=ra["dieg"] - rb["dieg"], comp=None if ra["comp"] is None or rb["comp"] is None else ra["comp"] - rb["comp"],
                var={k: ra["var"][k] - rb["var"][k] for k in ra["var"] if k in rb["var"]})


def fit(rec, key, adjust=True):
    """per-cohort a (and SE): key = None -> companion sets (vectors), else a readout of VARIANTS."""
    n = len(rec["pts"])
    X = np.column_stack([np.ones(n), rec["dieg"]]) if adjust else np.ones((n, 1))
    Y = rec["comp"] if key is None else rec["var"][key][:, None]
    f = ols(Y, X)
    return None if f is None else (f[0][0], f[1][0])


def collect(recs, key, adjust=True):
    """per cohort (>= 4 patients) fits of a list of (cohort, record)."""
    out = []
    for s, rec in recs:
        if rec is None or len(rec["pts"]) < MIN_PAT or (key is None and rec["comp"] is None) or (key is not None and key not in rec["var"]):
            continue
        f = fit(rec, key, adjust)
        if f is not None:
            out.append((s, len(rec["pts"]), f[0], f[1]))
    return out


def pool_own(fits):
    if len(fits) < 2:
        return None
    return A.pool([f[2][0] for f in fits], [f[3][0] for f in fits])


def pool_sets(fits):
    """REML point estimate of every companion set over the cohorts."""
    if len(fits) < 2:
        return None
    est, se = np.array([f[2] for f in fits]), np.array([f[3] for f in fits])
    return np.array([(lambda r: np.nan if r is None else r["pooled"])(A.pool(est[:, k], se[:, k])) for k in range(est.shape[1])])


def sel(recs, name, other=None):
    """[(cohort, record)] of contrast `name` (restricted to the patients shared with `other` when given)."""
    out = []
    for s, r in recs.items():
        if name not in r:
            continue
        if other is None:
            out.append((s, r[name]))
        elif other in r:
            out.append((s, both(r[name], r[other])[0]))
    return out


def sel_did(recs):
    return [(s, did(r["D2"], r["D3f"])) for s, r in recs.items() if "D2" in r and "D3f" in r]


# ---- power stage -----------------------------------------------------------------------------------------------------------------------
def counts(recs):
    rows = []
    sets = {"D2": sel(recs, "D2"), "D3f": sel(recs, "D3f"), "D3e": sel(recs, "D3e"), "E": sel(recs, "E"),
            "DiD (D2 and D3f)": [(s, both(r["D2"], r["D3f"])[0]) for s, r in recs.items() if "D2" in r and "D3f" in r],
            "E and D2": [(s, both(r["E"], r["D2"])[0]) for s, r in recs.items() if "E" in r and "D2" in r],
            "D3e and D2": [(s, both(r["D3e"], r["D2"])[0]) for s, r in recs.items() if "D3e" in r and "D2" in r]}
    for nm, lst in sets.items():
        ok = [(s, len(x["pts"])) for s, x in lst if x is not None and len(x["pts"]) >= MIN_PAT]
        rows.append(dict(level="all", contrast=nm, cohorts=len(ok), patients=sum(n for _, n in ok), cancers=len({recs[s]["cancer"] for s, _ in ok})))
        rows += [dict(level="cohort", contrast=nm, cohort=s, cancer=recs[s]["cancer"], patients=n) for s, n in ok]
    return pd.DataFrame(rows)


def sd(x):
    return float(np.nanstd(x)) if x is not None else np.nan


def stage_power():
    recs = load(False, own_blind={"D2"})                                        # own GC readout of D2 (cancer cells vs adjacent) only
    counts(recs).to_csv(OUT / "counts.csv", index=False)
    rows = []
    mal_full = collect(sel(recs, "D2"), "GC")
    mal_adj = pool_own(mal_full)
    unadj = pool_own(collect(sel(recs, "D2"), "GC", adjust=False))
    rows.append(dict(quantity="Delta_mal, A433 cohorts (all D2)", cohorts=len(mal_full), patients=sum(f[1] for f in mal_full),
                     estimate_adjusted=mal_adj["pooled"], ci_lo=mal_adj["ci_lo"], ci_hi=mal_adj["ci_hi"], estimate_unadjusted=unadj["pooled"],
                     comp_sd=sd(pool_sets(collect(sel(recs, "D2"), None)))))
    dmal_all = abs(mal_adj["pooled"])
    # H439.1: companions of the pooled DiD
    pairs = sel_did(recs)
    c_did = pool_sets(collect(pairs, None))
    nd = [f for f in collect(pairs, None)]
    rows.append(dict(quantity="H439.1 DiD companions", cohorts=len(nd), patients=sum(f[1] for f in nd), comp_sd=sd(c_did),
                     comp_median=float(np.nanmedian(c_did)), comp_q05=float(np.nanquantile(c_did, .05)), mde=MDE_K * sd(c_did),
                     delta_mal_abs=dmal_all, threshold=dmal_all / 2, scored=bool(MDE_K * sd(c_did) <= dmal_all / 2)))
    # ratios: half-width = 1.645 sqrt(SD_fib^2 + R0^2 SD_mal^2) / |Delta_mal| (companion SDs on the patients of the ratio; independent-sum formula);
    # hw_joint uses the SD of the companion combination fib - R0 mal (same sets in both contrasts: accounts for their correlation)
    for other, tag in (("D3f", "R_fib"), ("E", "R_E")):
        a_ = [(s, both(r["D2"], r[other])[0]) for s, r in recs.items() if "D2" in r and other in r]       # D2 on the patients of the ratio
        b_ = [(s, both(r["D2"], r[other])[1]) for s, r in recs.items() if "D2" in r and other in r]       # the other contrast, same patients
        cm, co_, fm = collect(a_, None), collect(b_, None), collect(a_, "GC")
        cohs = sorted({f[0] for f in cm} & {f[0] for f in co_} & {f[0] for f in fm})
        cm, co_, fm = ([f for f in x if f[0] in cohs] for x in (cm, co_, fm))
        dm = pool_own(fm)
        sm, so = pool_sets(cm), pool_sets(co_)
        hw = Z95 * np.sqrt(sd(so) ** 2 + R0 ** 2 * sd(sm) ** 2) / abs(dm["pooled"])
        rows.append(dict(quantity=f"{tag} half-width", cohorts=len(cohs), patients=sum(f[1] for f in cm), delta_mal=dm["pooled"],
                         comp_sd_mal=sd(sm), comp_sd_other=sd(so), R0=R0, halfwidth=hw,
                         halfwidth_joint=Z95 * sd(so - R0 * sm) / abs(dm["pooled"]), threshold=HW_MAX, scored=bool(hw < HW_MAX)))
        say(tag, "done")
    pd.DataFrame(rows).to_csv(OUT / "power.csv", index=False)
    say("power written")


# ---- score stage -----------------------------------------------------------------------------------------------------------------------
def summarise(lst, name, rows, companions=None):
    """pooled adjusted / unadjusted a of every variant for the cohorts of `lst`; returns the cohort fits of the primary readout."""
    for v in VARIANTS:
        for adj in (True, False):
            fits = collect(lst, v, adj)
            r = pool_own(fits)
            if r is None:
                continue
            row = dict(contrast=name, variant=v, adjusted=adj, cohorts=len(fits), patients=sum(f[1] for f in fits), a=r["pooled"], ci_lo=r["ci_lo"],
                       ci_hi=r["ci_hi"], p_less=A.one_sided_p(r, -1), tau=r["tau"], I2=r["I2"])
            if v == "GC" and adj and companions is not None:
                c = pool_sets(collect(lst, None))
                if c is not None:
                    row.update(comp_q05=float(np.nanquantile(c, .05)), comp_median=float(np.nanmedian(c)), comp_sd=sd(c),
                               comp_p_le=(1 + np.nansum(c <= r["pooled"])) / (1 + np.isfinite(c).sum()))
                    companions[name] = c
            rows.append(row)
    # per cancer (descriptive, GC and PER1)
    out = []
    for cancer in sorted({recs_cancer[s] for s, _ in lst}):
        for v in ("GC", "PER1", "NR3C1"):
            fits = collect([(s, r) for s, r in lst if recs_cancer[s] == cancer], v)
            if len(fits) >= 2:
                r = pool_own(fits)
                out.append(dict(contrast=name, cancer=cancer, variant=v, cohorts=len(fits), patients=sum(f[1] for f in fits), a=r["pooled"],
                                ci_lo=r["ci_lo"], ci_hi=r["ci_hi"], pooled_by="REML+HKSJ"))
            elif len(fits) == 1:
                f = fits[0]
                out.append(dict(contrast=name, cancer=cancer, variant=v, cohorts=1, patients=f[1], a=f[2][0], ci_lo=f[2][0] - 2 * f[3][0],
                                ci_hi=f[2][0] + 2 * f[3][0], pooled_by="single cohort (+-2 SE)"))
    return out


def ratio(num, den, rng):
    """pooled num / pooled den over the cohorts they share, and the cohort-bootstrap distribution of the ratio."""
    cohs = sorted({f[0] for f in num} & {f[0] for f in den})
    n_ = {f[0]: f for f in num}
    d_ = {f[0]: f for f in den}
    en, sn = np.array([n_[c][2][0] for c in cohs]), np.array([n_[c][3][0] for c in cohs])
    ed, sd_ = np.array([d_[c][2][0] for c in cohs]), np.array([d_[c][3][0] for c in cohs])
    pn, pd_ = A.pool(en, sn), A.pool(ed, sd_)
    boot = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(cohs), len(cohs))
        a, b = A.pool(en[i], sn[i]), A.pool(ed[i], sd_[i])
        if a is not None and b is not None and b["pooled"] != 0:
            boot.append(a["pooled"] / b["pooled"])
    return dict(cohorts=len(cohs), patients=sum(n_[c][1] for c in cohs), num=pn["pooled"], den=pd_["pooled"], ratio=pn["pooled"] / pd_["pooled"],
                upper95=float(np.quantile(boot, .95)), lower95=float(np.quantile(boot, .05)), n_boot_ok=len(boot)), boot


def stage_score():
    global recs_cancer
    pw = OUT.parent / "a439" / "power.csv" if args.smoke else OUT / "power.csv"
    assert pw.exists(), "run --stage power first"
    gate = pd.read_csv(pw).set_index("quantity")
    recs = load(args.smoke, own_blind=set(CONTRASTS))
    recs_cancer = {s: r["cancer"] for s, r in recs.items()}
    rows, per_cancer, comps = [], [], {}
    sets = {"Delta_mal (D2)": sel(recs, "D2"), "Delta_fib (D3f)": sel(recs, "D3f"), "Delta_endo (D3e)": sel(recs, "D3e"), "Delta_E": sel(recs, "E"),
            "DiD = mal - fib": sel_did(recs),
            "Delta_mal (DiD patients)": [(s, both(r["D2"], r["D3f"])[0]) for s, r in recs.items() if "D2" in r and "D3f" in r],
            "Delta_fib (DiD patients)": [(s, both(r["D2"], r["D3f"])[1]) for s, r in recs.items() if "D2" in r and "D3f" in r],
            "Delta_mal (E patients)": [(s, both(r["D2"], r["E"])[0]) for s, r in recs.items() if "D2" in r and "E" in r],
            "Delta_E (D2 patients)": [(s, both(r["D2"], r["E"])[1]) for s, r in recs.items() if "D2" in r and "E" in r],
            "Delta_mal (D3e patients)": [(s, both(r["D2"], r["D3e"])[0]) for s, r in recs.items() if "D2" in r and "D3e" in r],
            "Delta_endo (D2 patients)": [(s, both(r["D2"], r["D3e"])[1]) for s, r in recs.items() if "D2" in r and "D3e" in r]}
    for nm, lst in sets.items():
        per_cancer += summarise(lst, nm, rows, comps)
        say(nm, "done")
    pooled = pd.DataFrame(rows)
    pooled.to_csv(OUT / "pooled.csv", index=False)
    pd.DataFrame(per_cancer).to_csv(OUT / "per_cancer.csv", index=False)
    pd.DataFrame([dict(contrast=k, set=i, a=v) for k, c in comps.items() for i, v in enumerate(c)]).to_csv(OUT / "companions_pooled.csv", index=False)
    # tests
    tests = []
    g = pooled[(pooled.variant == "GC") & pooled.adjusted].set_index("contrast")
    r = g.loc["DiD = mal - fib"]
    ok1 = bool(gate.loc["H439.1 DiD companions", "scored"])
    tests.append(dict(hypothesis="H439.1", statement="DiD < 0, one-sided HKSJ p < 0.05 and below companion q05", estimate=r.a, ci_lo=r.ci_lo, ci_hi=r.ci_hi,
                      p_one_sided=r.p_less, companion_q05=r.comp_q05, companion_sd=r.comp_sd, below_q05=bool(r.a < r.comp_q05), power_gate_scored=ok1,
                      holds=bool(ok1 and r.p_less < .05 and r.a < r.comp_q05)))
    ratios = []
    for tag, num, den, hyp in (("R_fib", "Delta_fib (DiD patients)", "Delta_mal (DiD patients)", "H439.2"),
                               ("R_E", "Delta_E (D2 patients)", "Delta_mal (E patients)", "H439.3"),
                               ("R_endo", "Delta_endo (D2 patients)", "Delta_mal (D3e patients)", "R_endo (descriptive)")):
        rr, boot = ratio(collect(sets[num], "GC"), collect(sets[den], "GC"), np.random.default_rng([439, 1, len(tag)]))
        ok = bool(gate.loc[f"{tag} half-width", "scored"]) if f"{tag} half-width" in gate.index else False
        ratios.append(dict(ratio=tag, hypothesis=hyp, power_gate_scored=ok, **rr, holds=bool(ok and rr["upper95"] < HW_MAX) if tag != "R_endo" else np.nan))
        pd.DataFrame(dict(draw=range(len(boot)), ratio=boot)).to_csv(OUT / f"bootstrap_{tag}.csv", index=False)
    pd.DataFrame(tests).to_csv(OUT / "tests.csv", index=False)
    pd.DataFrame(ratios).to_csv(OUT / "ratios.csv", index=False)
    impl = [("scale", "log2(CPM + 1) of genome-wide pseudobulks (A431 caches cache_a431 for D2 / D3f / D3e, cache_a432 for E); dGC = mean over the GC genes "
                      "of the tumour-minus-adjacent log2 CPM difference; variants: VARIANTS in the script"),
            ("model", "per cohort (>= 4 patients) dGC = a + b dIEG (A431 IEG score of the contrast); a pooled REML + HKSJ; unadjusted = intercept only"),
            ("DiD", "D2 minus D3f on patients having both; dIEG differenced; ratios use the same patients in numerator and denominator"),
            ("R_E patients", "Delta_E and Delta_mal both on patients having the E and D2 rows (cohorts with >= 4)"),
            ("companions", "200 sets per cohort, one gene per GC gene from its decile of the D2 adjacent-epithelium mean log2 CPM (non-clock, non-IEG, non-GC; for E "
                           "restricted to genes in the A432 table); seed [439, 0, crc32(cohort)]; pooled per set by REML"),
            ("bootstrap", f"cohorts resampled with replacement ({N_BOOT}), numerator and denominator re-pooled on the same draw; one-sided 95 % upper bound = q95"),
            ("smoke", str(args.smoke))]
    pd.DataFrame(impl, columns=["choice", "value"]).to_csv(OUT / "implementation_choices.csv", index=False)
    say("done")


if __name__ == "__main__":
    {"power": stage_power, "score": stage_score}[args.stage]()
