"""A438 scoring (registered in `paper/docs/registered_experiments.md`, A438): does cell composition explain the fetal
clock-shaped covariation (C) or its two-dimensional shape (iota)? One run, after the power stage.

C (H438.1, each readout on its own: `dv:all`, `dv:core`, `liver:all`): `common.development.l1_test` with the readout's
composition columns appended to its design (`a438_common.cov_with`); 10,000 permutations within stage / cohort; 200
expression-matched and 200 responsive companions under the same adjustment (same gene sets in every variant).
PASS = p < 0.05 and C above the q95 of both companion families. The unadjusted C is recomputed in the same run (same
seeds) as reference; retained fraction = C_adj / C.
iota (H438.2: del Valle 14 genes and liver, Holm; del Valle core secondary): `power_a340.iota` with the composition
columns appended to Z; one-sided p = share of the re-drawn line references (`../output/power/iota_subsamples.csv`,
scale 0.75, augmented Z) that are <= the observed iota; 90 % interval from 2,000 bootstrap resamples within cohort.
Unadjusted iota (A340 references) as reference.
Descriptive: R^2 of the two clock-plane coordinates (readout covariates only removed) on the primary composition
columns against the R^2 of 200 expression-matched pseudo-clock sets.
Variants: `unadj`, `primary` (3 principal components of the marker-class scores), sensitivities `s1` (all class
scores), `s2`, `s3` (3 / 5 genome components); the sensitivities of iota use the primary references (approximate: their
Z is wider) and are never read alone. Decidability is read from `../output/power/{c_passrates,iota_decisions}.csv`.

`--check`: every clock gene permuted within stage / cohort before any statistic (no real clock value), 200
permutations, 10 sets, 200 bootstrap draws. `--reproduce`: unadjusted C and iota only (A328 part a `dv:all` 0.592,
`dv:core` 0.803, A243 `liver:all` 0.583, A340 del Valle 0.414 / 0.555, liver 0.677).

    python score_a438.py [--jobs 6] [--check | --reproduce]
Outputs (`../output/score[_check]/`): c.csv, iota.csv, r2.csv, verdicts.csv.
"""
import argparse
import sys
import time
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / "A340_fetal_geometry" / "scripts"))
sys.path.insert(0, str(HERE.parents[2] / "A337_timed_lead" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a438_common as K  # noqa: E402  (sets the import paths of the analysis repo)
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import projector, pseudo_waveforms  # noqa: E402
from common import development as dev  # noqa: E402
from power_a340 import iota  # noqa: E402
from score_a337 import boot  # noqa: E402

OUT = HERE.parents[1] / "output"
POWER, A340 = OUT / "power", HERE.parents[2] / "A340_fetal_geometry" / "output" / "power"
SEED, N_BOOT, N_PERM, N_PSEUDO = 4381, 2000, 10000, 200
VARIANTS = ("unadj", "primary", "s1", "s2", "s3")
C_TESTS = [("dv", "dv:all"), ("dv", "dv:core"), ("liver", "liver:all")]
I_TESTS = [("delvalle", "all"), ("delvalle", "core"), ("liver", "all")]
PAIR = dict(zip(C_TESTS, I_TESTS))
KNOWN = {"dv:all": 0.592, "dv:core": 0.803, "liver:all": 0.583, ("delvalle", "all"): 0.414,
         ("delvalle", "core"): 0.555, ("liver", "all"): 0.677}
S = {}


def _permute_clock(tab, rows, groups, rng):
    """Every clock gene of `tab` (samples x genes DataFrame) permuted within the groups of `rows` (index labels of
    `tab`; in place, check mode)."""
    pos, g = tab.index.get_indexer(rows), np.asarray(groups)
    for gene in K.GENES:
        v = tab[gene].to_numpy(float).copy()
        for c in np.unique(g):
            i = pos[g == c]
            v[i] = v[rng.permutation(i)]
        tab[gene] = v


def prepare(check: bool) -> None:
    """Readouts, iota units and their composition variants (state S)."""
    rng = np.random.default_rng(SEED)
    C, U = K.c_readouts(), K.iota_units()
    if check:
        for r in C.values():
            r["counts"] = r["counts"].copy()
            _permute_clock(r["counts"], r["obs"].index, r["obs"][r["strata"]].to_numpy(), rng)
        for u in U.values():
            u["s"] = u["s"].copy()
            _permute_clock(u["s"], u["obs"].index, u["obs"].cohort.to_numpy(), rng)
    comp = {}
    for n, r in C.items():
        o = r["obs"]
        comp[("c", n)] = K.composition(r["counts"].loc[o.index], o.depth.to_numpy(float), r["cov"](o), r["organ"])
    for n, u in U.items():
        o = u["obs"]
        comp[("i", n)] = K.composition(u["s"], o.depth_s.to_numpy(float), K.iota_covariates(o), u["organ"])
    S.update(C=C, U=U, comp=comp)


def cols(key, variant):
    """Composition columns of a readout under a variant (None for the unadjusted)."""
    return None if variant == "unadj" else S["comp"][key]["variants"][variant]


# ---- C --------------------------------------------------------------------------------------------------------------

def c_task(t):
    ro, test, var = t
    r = S["C"][ro]
    x = cols(("c", ro), var)
    obs = K.with_columns(r["obs"], x)
    j = [name for _, name in C_TESTS].index(test)
    row = dev.l1_test(r["counts"], obs, K.cov_with(r["cov"], 0 if x is None else x.shape[1]), r["waveforms"][test],
                      S["n_perm"], S["n_pseudo"], [r["seed"], 1, j], r["strata"])
    return dict(readout=ro, test=test, variant=var, n_comp=0 if x is None else x.shape[1], **row)


def c_only(ro, test) -> float:
    """Unadjusted C of a test (no permutations, no companions): the reproduction guard."""
    r = S["C"][ro]
    wf = r["waveforms"][test]
    tab = dev.adjust(dev.table(r["counts"], r["obs"], list(wf.genes)), list(wf.genes), r["cov"])[0]
    return dev.coherence(tab, wf)[0]


# ---- iota and R^2 ---------------------------------------------------------------------------------------------------

def iota_ref(unit, w, var):
    """Reference draws (line, scale 0.75) and quantiles: the A340 draws for the unadjusted iota, the A438 power draws
    (augmented Z) otherwise."""
    d = A340 if var == "unadj" else POWER
    f = d / ("subsamples.csv" if var == "unadj" else "iota_subsamples.csv")
    q = d / ("quantiles.csv" if var == "unadj" else "iota_quantiles.csv")
    if not f.exists():
        f, q = d / f.name.replace(".csv", "_check.csv"), d / q.name.replace(".csv", "_check.csv")
    ref, qq = pd.read_csv(f), pd.read_csv(q)
    ref, qq = ref[(ref.scale == 0.75) & (ref.unit == unit) & (ref.waveform == w)], \
        qq[(qq.scale == 0.75) & (qq.unit == unit) & (qq.waveform == w)].set_index("kind")
    return ref[ref.kind == "line"].iota.to_numpy(), qq


def iota_rows() -> list:
    rng, rows = np.random.default_rng([SEED, 1]), []
    wfs = {"all": K.WF, "core": K.WF.drop(["PER1", "PER2", "NR1D1"])}
    for unit, w in I_TESTS:
        u = S["U"][unit]
        obs, wf = u["obs"], wfs[w]
        s, ds, g = u["s"][list(wf.genes)].to_numpy(np.int64), obs.depth_s.to_numpy(float), obs.cohort.to_numpy()
        base = K.iota_covariates(obs)
        B = boot(g, rng, S["n_boot"])
        for var in VARIANTS:
            x = cols(("i", unit), var)
            Z = base if x is None else np.column_stack([base, x])
            val = iota(s, ds, Z, wf, g)
            bs = np.array([iota(s[b], ds[b], Z[b], wf, g[b]) for b in B])
            line, q = iota_ref(unit, w, var if var in ("unadj", "primary") else "primary")
            rows.append(dict(unit=unit, waveform=w, variant=var, n=len(obs), n_comp=0 if x is None else x.shape[1],
                             iota=val, iota_lo=float(np.quantile(bs, .05)), iota_hi=float(np.quantile(bs, .95)),
                             p_line=float((1 + np.sum(line <= val)) / (1 + len(line))),
                             line_q05=q.loc["line", "q05"], line_q95=q.loc["line", "q95"],
                             daily_q05=q.loc["daily", "q05"], daily_q95=q.loc["daily", "q95"],
                             noclock_q05=q.loc["noclock", "q05"], noclock_q95=q.loc["noclock", "q95"]))
    return rows


def plane_r2(x, depth, Z, comp, wf) -> float:
    """Multiple R^2 of the two clock-plane coordinates (log fractions residualised on Z, one projector) on `comp`."""
    L = projector(pd.DataFrame(x, columns=list(wf.genes)), wf)
    y = dev.residual(np.log((x + 0.5) / depth[:, None]), Z)
    b = (y - y.mean(0)) @ L.T
    M = np.column_stack([np.ones(len(b)), comp])
    res = b - M @ np.linalg.lstsq(M, b, rcond=None)[0]
    return float(1 - np.sum(res ** 2) / np.sum((b - b.mean(0)) ** 2))


def r2_task(t):
    kind, name, test = t
    rng = np.random.default_rng([SEED, 2, sum(map(ord, name + test))])
    if kind == "c":
        r = S["C"][name]
        o, counts, depth, Z = r["obs"], r["counts"].loc[r["obs"].index], r["obs"].depth.to_numpy(float), r["cov"](r["obs"])
        wf, key = r["waveforms"][test], ("c", name)
    else:
        u = S["U"][name]
        o, counts, depth, Z = u["obs"], u["s"], u["obs"].depth_s.to_numpy(float), K.iota_covariates(u["obs"])
        wf, key = ({"all": K.WF, "core": K.WF.drop(["PER1", "PER2", "NR1D1"])}[test]), ("i", name)
    comp = S["comp"][key]["variants"]["primary"]
    val = plane_r2(counts[list(wf.genes)].to_numpy(float), depth, Z, comp, wf)
    lm = dev.log_mean(counts, depth)
    ref = np.array([plane_r2(counts[list(w.genes)].to_numpy(float), depth, Z, comp, w)
                    for w in pseudo_waveforms(lm, S["n_pseudo"], rng, wf, "matched")])
    return dict(level=kind, readout=name, test=test, R2=val, matched_median=float(np.median(ref)),
                matched_q95=float(np.quantile(ref, .95)), matched_pct=float(100 * np.mean(ref < val)),
                p_matched=float((1 + np.sum(ref >= val)) / (1 + len(ref))))


# ---- readings -------------------------------------------------------------------------------------------------------

def decidability() -> tuple[dict, dict]:
    f = POWER / "c_passrates.csv"
    f = f if f.exists() else POWER / "c_passrates_check.csv"
    c = pd.read_csv(f)
    c = c[c.setting == "a0.75"].set_index("test").pass_rate.ge(0.8).to_dict()
    f = POWER / "iota_decisions.csv"
    f = f if f.exists() else POWER / "iota_decisions_check.csv"
    i = pd.read_csv(f)
    i = i[i.scale == 0.75].set_index(["unit", "waveform"]).separated.to_dict()
    return c, i


def verdicts(c: pd.DataFrame, i: pd.DataFrame) -> pd.DataFrame:
    dc, di = decidability()
    p = i[i.variant == "primary"].set_index(["unit", "waveform"])
    holm = pd.Series(dev.holm(p.loc[[("delvalle", "all"), ("liver", "all")], "p_line"].to_numpy()),
                     index=[("delvalle", "all"), ("liver", "all")])
    rows = []
    for ro, test in C_TESTS:
        pr = c[(c.test == test) & (c.variant == "primary")].iloc[0]
        un = c[(c.test == test) & (c.variant == "unadj")].iloc[0]
        key = PAIR[(ro, test)]
        ir = p.loc[key]
        h2 = holm[key] if key in holm.index else ir.p_line  # del Valle core: secondary, unadjusted p
        h1 = bool(pr.p < .05 and pr.clock_specific)
        h2_pass = bool(h2 < .05)
        # H438.2 FAIL means iota is not below the line q05: inside the line range or beyond it (more line-like)
        reading = ("composition (marker classes) explains neither the covariation nor its two-dimensional shape"
                   if h1 and h2_pass else "once composition is removed one axis remains: the second dimension was "
                   "composition" if h1 else "the covariation cannot be separated from composition at this size")
        rows.append(dict(readout=test, C_unadj=un.C, C_adj=pr.C, retained=pr.C / un.C, p_adj=pr.p,
                         matched_q95_adj=pr.matched_q95, responsive_q95_adj=pr.responsive_q95,
                         clock_specific_adj=pr.clock_specific, H438_1=h1, C_decidable=dc.get(test, False),
                         iota_adj=ir.iota, iota_unadj=i[(i.variant == "unadj") & (i.unit == key[0]) &
                                                          (i.waveform == key[1])].iota.iloc[0],
                         line_q05=ir.line_q05, p_line=ir.p_line, p_holm=h2, H438_2=h2_pass,
                         iota_decidable=di.get(key, False), reading=reading,
                         sens_C_pass="".join(
                             f"{v}:{'P' if (r.p < .05 and r.clock_specific) else 'F'} "
                             for v in ("s1", "s2", "s3")
                             for r in [c[(c.test == test) & (c.variant == v)].iloc[0]]).strip()))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--reproduce", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    limit_threads(1)
    pd.set_option("display.width", 250)
    S.update(n_perm=200 if a.check else N_PERM, n_pseudo=10 if a.check else N_PSEUDO, n_boot=200 if a.check else N_BOOT)
    prepare(a.check)
    print(f"load {time.time() - t0:.0f}s", flush=True)
    if a.reproduce:
        rows = [dict(test=test, C=c_only(ro, test), known=KNOWN[test]) for ro, test in C_TESTS]
        for unit, w in I_TESTS:
            u = S["U"][unit]
            wf = {"all": K.WF, "core": K.WF.drop(["PER1", "PER2", "NR1D1"])}[w]
            rows.append(dict(test=f"iota:{unit}:{w}", C=iota(u["s"][list(wf.genes)].to_numpy(np.int64),
                                                              u["obs"].depth_s.to_numpy(float),
                                                              K.iota_covariates(u["obs"]), wf,
                                                              u["obs"].cohort.to_numpy()), known=KNOWN[(unit, w)]))
        t = pd.DataFrame(rows).rename(columns={"C": "value"})
        t["match_3dp"] = (t.value.round(3) == t.known) | ((t.value - t.known).abs() < 0.0005 + 1e-9)
        print(t.round(4).to_string(index=False))
        return
    out = OUT / ("score_check" if a.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(ro, test, v) for v in VARIANTS for ro, test in C_TESTS]
    with Pool(a.jobs, initializer=limit_threads, initargs=(1,)) as pool:
        c = []
        for k, r in enumerate(pool.imap_unordered(c_task, tasks)):
            c.append(r)
            print(f"C {k + 1}/{len(tasks)} {r['test']} {r['variant']} {time.time() - t0:.0f}s", flush=True)
        r2 = pool.map(r2_task, [("c", ro, t) for ro, t in C_TESTS] + [("i", u, w) for u, w in I_TESTS])
    c = pd.DataFrame(c)
    un = c[c.variant == "unadj"].set_index("test").C
    c["retained"] = c.C / c.test.map(un)
    c = c.assign(_v=c.variant.map(VARIANTS.index)).sort_values(["test", "_v"]).drop(columns="_v")
    c.to_csv(out / "c.csv", index=False)
    i = pd.DataFrame(iota_rows())
    i.to_csv(out / "iota.csv", index=False)
    r2 = pd.DataFrame(r2)
    r2.to_csv(out / "r2.csv", index=False)
    v = verdicts(c, i)
    v.to_csv(out / "verdicts.csv", index=False)
    print(c.drop(columns=["logo_min_gene"]).round(4).to_string(index=False), i.round(3).to_string(index=False),
          r2.round(3).to_string(index=False), v.round(3).T.to_string(), f"runtime {time.time() - t0:.0f}s", sep="\n",
          flush=True)


if __name__ == "__main__":
    main()
