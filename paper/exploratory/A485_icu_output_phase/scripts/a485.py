"""A485 (registered in `paper/docs/registered_experiments.md`): in intensive care, do rhythmic output programmes keep their
phase to the organ's clock, or move with the systemic state?

Design A412 / A418 (GTEx fast deaths vs ventilated donors with a living brain, 12 body tissues, A412 matched design,
host anchored on the A164 tissues). One clock host (14 clock genes) is fitted on the matched donors; every gene set is
read on that same host (`host.on_host`, pooled prior), per arm.

Output sets: A418 rule, but cross-fitted: the 210 matched fast controls are split in two halves; in fold f the pool
(non-clock genes rhythmic by time of death, Fisher-combined cosinor over the 12 body tissues, BH q < 0.05) and each
set's waveform are fitted on the fast deaths outside the matched design plus half f, and the ventilated donors are
compared with the other half, so neither compared arm took part in selecting or fitting its sets. Folds are combined
by a circular mean. 200 sets of 14 genes, each clock gene
replaced by a pool gene of its peak-phase bin (6 x 4 h) and expression tercile.
Companions: for set j, 14 expression-matched genes that are not rhythmic in the FIT deaths (combined p > 0.5; same
exclusions, same terciles), read with set j's waveform: they carry no daily pattern, so any phase they acquire between
arms is a shared non-temporal state rotating the reading, not time.

Statistic (hours; + = the output peaks later relative to its organ's clock in ventilated donors):
  delta_jk = arg(z_j,vent / z_j,fast) - arg(z_clock,vent / z_clock,fast) in tissue k (tissues where z2 > 0 in both arms for
  the set and the clock); D_j = circular mean over tissues; D = circular mean over sets. D_c the same for companions.
  Primary: E = D - D_c.
Null: in each fold, arm labels permuted among its compared donors (counts kept), host fixed; the same permutations
for D, D_c, E.

  --stage power  sets, companions and the permutation null ONLY (no observed contrast is computed): SD of D, D_c, E
                 under the null, MDE (2.8 SD), equivalence power at truth 0 (|E| + 1.645 SD < 1 h). Gate: SD(E) <= 0.35 h.
  --stage score  observed D, D_c, E, permutation p, interval E +- 1.645 SD_null; descriptive per phase bin and per tissue.
Aggregates only (GTEx time of death and donors are controlled access).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A485_icu_output_phase/scripts/a485.py --stage power [--jobs 4]
"""
import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve()
A412 = HERE.parents[2] / "A412_icu_own_noise" / "scripts"
sys.path.insert(0, str(A412))
import a418 as Q  # noqa: E402  (A418 data, pool and waveform helpers)
import a412 as K  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync._core import host as A  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED = 485
N_SETS, N_PERM = 200, 200
WF = Q.WF
BODY = Q.H.BODY
H2 = 24 / (2 * np.pi)
G = {}  # globals shared with forked workers


# ---- pool, sets, companions -----------------------------------------------------------------------------------

def pool_and_null(pb, fit_ids, tod):
    """A418 pool on the FIT deaths, plus the non-rhythmic gene table (combined p > 0.5) for companions."""
    genes = [c for c in pb.columns if c not in ("donor", "compartment", "depth", "stratum")]
    expressed = pd.Series(pb[genes].to_numpy(np.float32).mean(0) >= 1, index=genes)
    genes = [g for g in genes if expressed[g] or g in WF.genes]
    amp, ph, pv, med = Q.cosinor(pb, fit_ids, tod, genes)
    ok = pv.notna().sum(axis=1)
    fis = -2 * np.log(np.clip(pv.to_numpy(float), 1e-300, 1)).sum(axis=1)
    p = pd.Series(np.where(ok > 0, stats.chi2.sf(fis, 2 * ok.clip(lower=1)), np.nan), index=genes)
    q = pd.Series(Q.bh(p.to_numpy()), index=genes)
    z = (amp * np.exp(1j * ph / H2)).sum(1)
    T = pd.DataFrame(dict(phase_h=np.mod(np.angle(z) * H2, 24), median_logfrac=med.median(1), p=p, q=q))
    T["bin"] = (T.phase_h // 4).astype(int) % 6
    excl = set(WF.genes) | {canonical(g) for g in list(Q.CLOCK_RELATED) + list(CLOCK_LIKE) + list(RESPONSIVE_GENES)}
    base = ~T.index.isin(excl) & (T.index == [canonical(g) for g in T.index]) & T.index.isin([g for g in genes if expressed[g]])
    pool, null = T[base & (T.q < 0.05)].copy(), T[base & (T.p > 0.5)].copy()
    cuts = np.quantile(pool.median_logfrac, [1 / 3, 2 / 3])
    for t in (pool, null):
        t["tercile"] = np.searchsorted(cuts, t.median_logfrac)
    ck = T.loc[list(WF.genes)].copy()
    ck["tercile"] = np.searchsorted(cuts, ck.median_logfrac)
    merged = [int(b) for b in range(6) if (pool[pool.bin == b].groupby("tercile").size().reindex(range(3), fill_value=0) < 10).any()]
    for b in merged:
        pool.loc[pool.bin == b, "tercile"] = 0
        ck.loc[ck.bin == b, "tercile"] = 0
    return pool, null, ck, dict(n_tested=len(genes), n_pool=len(pool), n_null=len(null), merged_bins=merged)


def companions(sets, null, ck):
    """Per set: 14 non-rhythmic genes, each of its clock gene's expression tercile (pool cuts, unmerged; no gene twice
    in a set)."""
    rng = np.random.default_rng([SEED, 1])
    by = {t: list(g.index) for t, g in null.groupby("tercile")}
    rows = []
    for i in sorted(sets.set.unique()):
        used = set()
        for pos, g in enumerate(WF.genes):
            avail = [x for x in by[int(ck.loc[g, "tercile_raw"])] if x not in used]
            c = avail[rng.integers(len(avail))]
            used.add(c)
            rows.append(dict(set=i, position=pos, clock_gene=g, gene=c))
    return pd.DataFrame(rows)


# ---- reading on the clock host ----------------------------------------------------------------------------------

def build(genes, wf, name):
    """Data of a gene set restricted to the host donors, and its rows per tissue on the clock hosts."""
    ds = cs.Dataset(G["pb"][["donor", "compartment", "depth"] + list(genes)], anchors=G["anc"], waveform=wf, name=name)
    d = ds.data
    d = d.take(np.flatnonzero(np.isin(d.resection, G["host_ids"])))
    rows = {k: A.host_rows(d, k, h) for k, h in G["Hs"].items() if h is not None and k in BODY and k in set(d.compartment)}
    return d, rows


def zs(d, rows, arms):
    """{tissue: (z_fast, z_vent)} with z = NaN where the debiased z2 <= 0."""
    out = {}
    for k, r in rows.items():
        v = []
        for ids in arms:
            e = A.on_host(d, k, G["Hs"][k], donors=ids, rows=r)
            v.append(e["z"] if np.isfinite(e["z2_debiased"]) and e["z2_debiased"] > 0 else np.nan + 0j)
        out[k] = tuple(v)
    return out


def cmean(a):
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    return float(np.angle(np.exp(1j * a).mean())) if len(a) else np.nan


def shift(zset, zclock):
    """D_j (radians) and per-tissue deltas."""
    dk = {}
    for k, (f, v) in zset.items():
        cf, cv = zclock.get(k, (np.nan, np.nan))
        if all(np.isfinite([f, v, cf, cv])):
            dk[k] = float(np.angle((v / f) / (cv / cf)))
    return cmean(list(dk.values())), dk


def statistics(fold, arms):
    """D, D_c, E (radians) and per-set D_j of one fold for one assignment of its arms."""
    zc = zs(*G["clock"], arms)
    Dj = [shift(zs(d, r, arms), zc)[0] for d, r in fold["out"]]
    Dc = [shift(zs(d, r, arms), zc)[0] for d, r in fold["comp"]]
    D, Dcm = cmean(Dj), cmean(Dc)
    return dict(D=D, D_c=Dcm, E=float(np.angle(np.exp(1j * (D - Dcm))))), Dj, Dc


def combine(per_fold):
    """Circular mean over folds, in hours."""
    return {c: cmean([s[c] for s in per_fold]) * H2 for c in ("D", "D_c", "E")}


def perm_task(seed):
    out = []
    for f, fold in enumerate(G["folds"]):
        rng = np.random.default_rng([SEED, 2, seed, f])
        lab = rng.permutation(fold["labels"])
        out.append(statistics(fold, (fold["ids"][lab == 0], fold["ids"][lab == 1]))[0])
    return combine(out)


# ---- stages -----------------------------------------------------------------------------------------------------

def prepare(a, t0):
    """Common clock host on the matched donors; two folds: the matched fast controls split in halves (seed 485); fold f
    selects and fits its sets on the fast deaths outside the matched design plus half f, and compares the ventilated
    donors with the other half."""
    pb, tod, anc, designs, fast_all = Q.load()
    m = designs["matched"]
    fast, vent = np.asarray(m["fast"], str), np.asarray(m["ventilated"], str)
    outside = sorted(set(fast_all) - set(fast) - set(vent))
    perm = np.random.default_rng([SEED, 0]).permutation(np.sort(fast))
    halves = [np.sort(perm[: len(perm) // 2]), np.sort(perm[len(perm) // 2:])]
    print(f"data {len(pb)} rows; matched fast {len(fast)}, ventilated {len(vent)}; fast outside the design "
          f"{len(outside)} ({time.time() - t0:.0f}s)", flush=True)
    host_ids = np.union1d(fast, vent)
    folds = []
    n = 3 if a.check else N_SETS
    for f in range(2):
        fit_ids = sorted(set(outside) | set(halves[f]))
        pool, null, ck, info = pool_and_null(pb, set(fit_ids), tod)
        sets = Q.draw_sets(pool, ck)
        sets = sets[sets.set < n].reset_index(drop=True)
        ck["tercile_raw"] = np.searchsorted(np.quantile(pool.median_logfrac, [1 / 3, 2 / 3]), ck.median_logfrac)
        comp = companions(sets, null, ck)
        held = halves[1 - f]
        folds.append(dict(fit_ids=fit_ids, pool=pool, sets=sets.assign(fold=f), comp_sets=comp.assign(fold=f),
                          info=info, arms=(held, vent), ids=np.concatenate([held, vent]),
                          labels=np.r_[np.zeros(len(held), int), np.ones(len(vent), int)]))
        print(f"fold {f}: fit deaths {len(fit_ids)}, pool {info['n_pool']}, non-rhythmic {info['n_null']}, "
              f"held-out fast {len(held)} ({time.time() - t0:.0f}s)", flush=True)
    need = sorted(set().union(*[set(F["sets"].gene) | set(F["comp_sets"].gene) for F in folds]) | set(WF.genes))
    pb = pb[["donor", "compartment", "depth"] + need].copy()
    G.update(pb=pb, anc=anc, host_ids=host_ids)
    ds_c = cs.Dataset(pb[["donor", "compartment", "depth"] + list(WF.genes)], anchors=anc, waveform=WF, name="a485 clock")
    d_c, Hs = K.restrict(ds_c, anc, host_ids)
    G["Hs"] = Hs
    G["clock"] = (d_c, {k: A.host_rows(d_c, k, h) for k, h in Hs.items() if h is not None and k in BODY})
    for f, F in enumerate(folds):
        Q.S.update(fit_rows=pb[pb.compartment.isin(BODY) & pb.donor.isin(F["fit_ids"])], tod=tod)
        F["out"], F["comp"] = [], []
        for i in range(n):
            g = list(F["sets"][F["sets"].set == i].sort_values("position").gene)
            wf = Q.set_waveform(g)
            F["out"].append(build(g, wf, f"a485 f{f} set {i}"))
            gc = list(F["comp_sets"][F["comp_sets"].set == i].sort_values("position").gene)
            F["comp"].append(build(gc, Waveform(tuple(gc), wf.amp, wf.psi, None, None, f"a485 f{f} comp {i}"),
                                   f"a485 f{f} comp {i}"))
            if (i + 1) % 20 == 0:
                print(f"fold {f}: built {i + 1}/{n} sets ({time.time() - t0:.0f}s)", flush=True)
    G["folds"] = folds
    return folds


def run_perms(a, t0):
    n = 5 if a.check else N_PERM
    rows = []
    with Pool(a.jobs, initializer=limit_threads, initargs=(1,)) as p:
        for k, r in enumerate(p.imap_unordered(perm_task, range(n))):
            rows.append(r)
            if (k + 1) % 10 == 0 or k + 1 == n:
                print(f"perm {k + 1}/{n} ({time.time() - t0:.0f}s)", flush=True)
    return pd.DataFrame(rows)


def csd(h):
    """Circular SD (hours) of values in hours."""
    R = np.abs(np.exp(1j * np.asarray(h) / H2).mean())
    return float(np.sqrt(-2 * np.log(R)) * H2)


def power(a):
    t0 = time.time()
    folds = prepare(a, t0)
    tag = "_check" if a.check else ""
    pd.concat([F["sets"] for F in folds]).to_csv(OUT / f"sets{tag}.csv", index=False)
    pd.concat([F["comp_sets"] for F in folds]).to_csv(OUT / f"companion_sets{tag}.csv", index=False)
    pd.concat([F["pool"].reset_index(names="gene").assign(fold=f) for f, F in enumerate(folds)]).to_csv(
        OUT / f"pool{tag}.csv", index=False)
    P = run_perms(a, t0)
    P.to_csv(OUT / f"power_null{tag}.csv", index=False)
    sd = {c: csd(P[c]) for c in ("D", "D_c", "E")}
    from scipy.stats import norm
    pe = float(2 * norm.cdf((1 - 1.645 * sd["E"]) / sd["E"]) - 1) if sd["E"] < 1 / 1.645 else 0.0
    row = dict(fast_outside=len(folds[0]["fit_ids"]) - len(folds[1]["arms"][0]), ventilated=len(folds[0]["arms"][1]))
    for f, F in enumerate(folds):
        row.update({f"fold{f}_fit": len(F["fit_ids"]), f"fold{f}_held_fast": len(F["arms"][0]),
                    f"fold{f}_pool": F["info"]["n_pool"], f"fold{f}_nonrhythmic": F["info"]["n_null"],
                    f"fold{f}_merged_bins": str(F["info"]["merged_bins"])})
    S = pd.DataFrame([dict(**row, sets=len(folds[0]["out"]), perms=len(P), sd_null_D=sd["D"], sd_null_Dc=sd["D_c"],
                           sd_null_E=sd["E"], mde_E_h=2.8 * sd["E"], equivalence_power_truth0=pe,
                           gate=bool(sd["E"] <= 0.35), runtime_s=round(time.time() - t0))])
    S.to_csv(OUT / f"power{tag}.csv", index=False)
    print(S.T.to_string(), flush=True)


def score(a):
    t0 = time.time()
    P0 = pd.read_csv(OUT / "power.csv").iloc[0]
    if not bool(P0.gate):
        sys.exit("gate not passed: score stage not run")
    folds = prepare(a, t0)
    tag = "_check" if a.check else ""
    if not a.check:
        assert pd.read_csv(OUT / "sets.csv").gene.tolist() == pd.concat([F["sets"] for F in folds]).gene.tolist()
        assert pd.read_csv(OUT / "companion_sets.csv").gene.tolist() == pd.concat([F["comp_sets"] for F in folds]).gene.tolist()
    res = [statistics(F, F["arms"]) for F in folds]
    obs = combine([r[0] for r in res])
    P = pd.read_csv(OUT / "power_null.csv")
    wrap = lambda x: (np.asarray(x) + 12) % 24 - 12  # noqa: E731
    rows = []
    for c in ("D", "D_c", "E"):
        sd = csd(P[c])
        p = (1 + np.sum(np.abs(wrap(P[c])) >= abs(obs[c]))) / (1 + len(P))
        rows.append(dict(statistic=c, value_h=obs[c], sd_null=sd, lo90=obs[c] - 1.645 * sd, hi90=obs[c] + 1.645 * sd,
                         p=p, fold0_h=res[0][0][c] * H2, fold1_h=res[1][0][c] * H2))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / f"tests{tag}.csv", index=False)
    per, sh = {}, []
    for f, F in enumerate(folds):
        zc = zs(*G["clock"], F["arms"])
        for i, (d, r) in enumerate(F["out"]):
            for k, v in shift(zs(d, r, F["arms"]), zc)[1].items():
                per.setdefault(k, []).append(v)
        sh.append(pd.DataFrame(dict(fold=f, set=range(len(res[f][1])), D_h=np.asarray(res[f][1]) * H2,
                                    Dc_h=np.asarray(res[f][2]) * H2)))
    pd.DataFrame([dict(tissue=k, n=len(v), shift_h=cmean(v) * H2, R=float(np.abs(np.exp(1j * np.asarray(v)).mean())))
                  for k, v in per.items()]).to_csv(OUT / f"tissues{tag}.csv", index=False)
    pd.concat(sh).to_csv(OUT / f"sets_shift{tag}.csv", index=False)
    print(T.round(3).to_string(index=False), f"\ndone {time.time() - t0:.0f}s", flush=True)


def main():
    warnings.simplefilter("ignore")
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--check", action="store_true", help="3 sets, 5 permutations")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    limit_threads(4)
    (power if a.stage == "power" else score)(a)


if __name__ == "__main__":
    main()
