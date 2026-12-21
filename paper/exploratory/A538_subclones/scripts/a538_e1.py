"""A538 E1 (post hoc, registered): is the clonal gap in marker-defined patients a normal-like (less aberrant), host-coupled subclone?

Per patient and subclone: aberrance a = median per-cell profile score (A538 `score`) over the subclone's cells, and the fraction of its cells above the
patient's reference q99 (`output/e1/reference_q.csv`, a538_e1_ref.py). L / M = less / more aberrant subclone (S1 / S2 of the equal-cell pseudobulks mapped by a).
(1) Coupling of the L and M pseudobulks to the patient's host (stroma anchors of the A470 e3 frames, as A486 / A513; A423 estimator
`cs.Dataset(...).fit(attenuation="df")`, pooled within strata over the cancers of the set, matched pseudo-waveform companions from the anchors'
expression, 200): Delta_c = c_L - c_M, paired bootstrap over patients within strata (2,000, patients relabelled when drawn twice), p = share of
Delta_b <= 0. (2) Subset with both subclones >= 90 % of cells above the reference q99 (size after singleton strata reported first; >= 15 patients ->
a538_score statistic and companions, else not estimable). (4) Spearman of the aberrance gap (a_M - a_L) with the centred jackknife influence of the
patient on T_half - T_sub. `--check`: clock genes of the L / M pseudobulks and of the A538 sims scrambled across patients within strata (the same
permutation for a patient's pseudobulks).

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A538_subclones/scripts/a538_e1.py [--check] [--jobs 4]
-> output/e1/{coupling,subset,patients}.csv  (output/e1_check/ in --check)
"""
from __future__ import annotations

import argparse
import time
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import spearmanr

import clocksync as cs
import a538_power as P
import a538_score as SCR
from clocksync.config import limit_threads
from clocksync.paired import pseudo_waveforms

OUT, BASE = P.OUT, P.BASE
FRAMES = P.PAPER / "exploratory/A470_compass_port_check/output/e3_frames"
ANCH = ["tumour:fibroblast", "tumour:endothelial", "tumour:mural"]
LNAME, MNAME = "tumour:L", "tumour:M"
SEED, NB, N_MATCH = 5381, 2000, 200
log = P.log


# ---- patient table (aberrance) ----------------------------------------------------------------------------------------------
def patient_table():
    ref = pd.read_csv(OUT / "e1/reference_q.csv").set_index("donor")
    pb = pd.read_csv(P.PB / "patients.csv")
    F = pd.read_csv(OUT / "feasibility/patients.csv").set_index("donor")
    rows = []
    cells = pd.concat([pd.read_csv(f, usecols=["donor", "score", "subclone"]) for f in (OUT / "subclones").glob("*.csv.gz")])
    cells = cells[cells.donor.isin(set(pb.donor)) & (cells.subclone > 0)]
    for d, g in cells.groupby("donor"):
        r = {"donor": d, "calls_stored": bool(F.loc[d, "calls_stored"]), "cancer": F.loc[d, "cancer"], "ref_q95": ref.loc[d, "ref_q95"], "ref_q99": ref.loc[d, "ref_q99"]}
        for k in (1, 2):
            s = g[g.subclone == k].score.to_numpy()
            r[f"a_S{k}"], r[f"frac_q99_S{k}"], r[f"n_S{k}"] = float(np.median(s)), float((s > ref.loc[d, "ref_q99"]).mean()), len(s)
        rows.append(r)
    T = pd.DataFrame(rows).merge(pb[["donor", "robust"]], on="donor")
    l_is_1 = T.a_S1 <= T.a_S2
    T["L"] = np.where(l_is_1, "S1", "S2")
    for q in ("a", "frac_q99"):
        T[f"{q}_L"] = np.where(l_is_1, T[f"{q}_S1"], T[f"{q}_S2"]); T[f"{q}_M"] = np.where(l_is_1, T[f"{q}_S2"], T[f"{q}_S1"])
    T["gap"] = T.a_M - T.a_L
    T["both_clear"] = (T.frac_q99_L >= 0.9) & (T.frac_q99_M >= 0.9)
    return T.set_index("donor")


# ---- coupling -------------------------------------------------------------------------------------------------------------------
def targets_table(D, T, scramble, rng):
    """L / M pseudobulks (genome-wide) of the patients of D, plus the strata."""
    parts = []
    for f in sorted(P.PB.glob("pb_*.parquet")):
        g = pd.read_parquet(f)
        parts.append(g[g.donor.isin(set(D.donors)) & g.pb.isin(["S1", "S2"])])
    A = pd.concat([p for p in parts if len(p)], join="inner", ignore_index=True)
    A["compartment"] = [LNAME if T.loc[d, "L"] == pb else MNAME for d, pb in zip(A.donor, A.pb)]
    if scramble:  # clock genes: fractions permuted across patients within stratum, same permutation for L and M
        idx = D.perm_index(1, rng)[0]
        pos = {d: i for i, d in enumerate(D.donors)}
        for comp in (LNAME, MNAME):
            m = (A.compartment == comp).to_numpy()
            sub = A[m].set_index("donor").loc[D.donors]
            f = sub[list(BASE.genes)].to_numpy(float) / sub.depth.to_numpy(float)[:, None]
            new = np.round(f[idx, np.arange(P.G)] * sub.depth.to_numpy(float)[:, None])
            A.loc[m, list(BASE.genes)] = pd.DataFrame(new, index=sub.index, columns=list(BASE.genes)).loc[A[m].donor].to_numpy()
    return A.drop(columns=["pb", "median_umi"])


def stroma_table(donors, cancer_of):
    parts = []
    for c in sorted({cancer_of[d] for d in donors}):
        f = FRAMES / f"{c}.parquet"
        if f.exists():
            fr = pd.read_parquet(f)
            parts.append(fr[fr.compartment.isin(ANCH) & fr.donor.isin(set(donors))])
    S = pd.concat([p for p in parts if len(p)], join="inner", ignore_index=True)
    return S


def build(w, D, T, scramble, rng):
    Tg = targets_table(D, T, scramble, rng)
    S = stroma_table(D.donors, T.cancer.to_dict())
    strata = dict(zip(D.donors, D.stratum))
    S["stratum"] = S.donor.map(strata)
    meta = ["donor", "compartment", "stratum", "depth"]
    genes = sorted((set(Tg.columns) & set(S.columns)) - set(meta))
    G = pd.concat([Tg[meta + genes], S[meta + genes]], ignore_index=True)
    have = set(S.donor) & set(Tg.donor)
    G = G[G.donor.isin(have)].reset_index(drop=True)
    classes = [a for a in ANCH if G[G.compartment == a].donor.nunique() >= 5]
    return G, classes, genes


def fit_c(G, classes, w, targets=(LNAME, MNAME)):
    mode = "loo" if len(classes) >= 3 else "full"
    t = cs.Dataset(G, anchors=classes, waveform=w, mixed_strata=True).fit(n_boot=0, gate=False, targets=list(targets), attenuation="df",
                                                                            anchor_readout=mode).table
    return float(t.loc[LNAME, "coupling"]), float(t.loc[MNAME, "coupling"])


def boot_chunk(Gc, classes, bidx, rngseed):
    """Gc: clock-gene table; bidx: list of (donor list) draws."""
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = []
    byd = {d: g for d, g in Gc.groupby("donor")}
    for draw in bidx:
        parts = []
        for k, d in enumerate(draw):
            g = byd[d].copy(); g["donor"] = f"{d}#{k}"; parts.append(g)
        try:
            cl, cm = fit_c(pd.concat(parts, ignore_index=True), classes, BASE)
            out.append((cl, cm))
        except Exception:  # noqa: BLE001
            out.append((np.nan, np.nan))
    return out


def companion_chunk(Gu, classes, ws):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = []
    for i, w in ws:
        try:
            out.append((i, *fit_c(Gu, classes, w)))
        except Exception:  # noqa: BLE001
            out.append((i, np.nan, np.nan))
    return out


def coupling(name, D, T, scramble, jobs, mask=None):
    """Delta_c = c_L - c_M with paired bootstrap and matched companions for the patients of D (optionally a boolean mask over D.donors)."""
    rng = np.random.default_rng([SEED, len(name), scramble])
    Dd = D
    G, classes, genes = build(name, Dd, T, scramble, rng)
    if mask is not None:
        keep = set(np.array(Dd.donors)[mask]) & set(G.donor)
        G = G[G.donor.isin(keep)].reset_index(drop=True)
    don = sorted(set(G[G.compartment == LNAME].donor) & set(G[G.compartment == MNAME].donor) & set(G[G.compartment.isin(classes)].donor))
    G = G[G.donor.isin(don)].reset_index(drop=True)
    st = G.drop_duplicates("donor").set_index("donor").stratum
    n_st = st.value_counts(); ok = set(st.index[st.map(n_st) >= 2])  # singleton strata dropped again within the (sub)set
    G = G[G.donor.isin(ok)].reset_index(drop=True)
    don = sorted(ok)
    classes = [a for a in ANCH if G[G.compartment == a].donor.nunique() >= 5]
    cl, cm = fit_c(G, classes, BASE)
    anc = G[G.compartment.isin(classes)]
    genes_all = [g for g in genes if g in G.columns]
    frac = anc[genes_all].div(anc.depth, axis=0)
    lm = np.log(frac.mean() + 1e-12)[(anc[genes_all].mean() >= 1) | frac.columns.isin(list(BASE.genes))]
    ws = list(enumerate(pseudo_waveforms(lm, N_MATCH, np.random.default_rng([SEED, 0]), BASE, "matched")))
    used = sorted({g for _, w in ws for g in w.genes} | set(BASE.genes))
    meta = ["donor", "compartment", "stratum", "depth"]
    Gu = G[meta + used]
    comp = [r for x in Parallel(n_jobs=jobs)(delayed(companion_chunk)(Gu, classes, ch) for ch in [ws[k::jobs * 2] for k in range(jobs * 2)] if ch) for r in x]
    comp = pd.DataFrame(comp, columns=["set", "c_L", "c_M"]).dropna()
    comp["delta"] = comp.c_L - comp.c_M
    Gc = G[meta + list(BASE.genes)]
    stc = dict(zip(don, st.loc[don]))
    groups = [np.array([d for d in don if stc[d] == s]) for s in sorted(set(stc.values()))]
    r2 = np.random.default_rng([SEED, 5, scramble])
    draws = []
    for _ in range(NB):
        draws.append(np.concatenate([r2.choice(g, len(g)) for g in groups]))
    bt = [r for x in Parallel(n_jobs=jobs)(delayed(boot_chunk)(Gc, classes, draws[k::jobs * 4], 0) for k in range(jobs * 4)) for r in x]
    bt = np.array(bt, float)
    db = bt[:, 0] - bt[:, 1]
    db = db[np.isfinite(db)]
    return dict(set=name, n_patients=len(don), n_strata=len(groups), anchors="+".join(a.split(":")[1] for a in classes), c_L=cl, c_M=cm, delta_c=cl - cm,
                delta_lo=float(np.quantile(db, .05)), delta_hi=float(np.quantile(db, .95)), delta_p_le0=float((db <= 0).mean()), n_boot_ok=len(db),
                c_L_lo=float(np.quantile(bt[:, 0][np.isfinite(bt[:, 0])], .05)), c_L_hi=float(np.quantile(bt[:, 0][np.isfinite(bt[:, 0])], .95)),
                c_M_lo=float(np.quantile(bt[:, 1][np.isfinite(bt[:, 1])], .05)), c_M_hi=float(np.quantile(bt[:, 1][np.isfinite(bt[:, 1])], .95)),
                matched_q95=float(comp.delta.quantile(.95)), matched_q05=float(comp.delta.quantile(.05)), matched_median=float(comp.delta.median()),
                n_matched=len(comp), beyond_matched_q95=bool(cl - cm > comp.delta.quantile(.95))), comp.assign(set=name)


# ---- subset (2) and descriptive (4) ------------------------------------------------------------------------------------------------
def sim_for(D, check, rng):
    return P.simulate(D, "a", 0.0, rng) if check else SCR.real_sim(D)


def influence(D, sim):
    """Centred jackknife influence of each patient on T_half - T_sub (strata centring kept as in the pooled statistic)."""
    y = sim.y

    def tt(ix):
        _, t1 = P.EST.one(y[0][None][:, ix], y[1][None][:, ix]); _, t2 = P.EST.one(y[2][None][:, ix], y[3][None][:, ix])
        return float(t2[0] - t1[0])
    full = tt(np.arange(D.n))
    inf = np.array([full - tt(np.delete(np.arange(D.n), i)) for i in range(D.n)])
    return inf - inf.mean()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = OUT / ("e1_check" if a.check else "e1")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    T = patient_table()
    crow, srow, prow, comps = [], [], [], []
    for w in ("primary", "all"):
        D = P.Data(w)
        Tw = T.loc[D.donors]
        rng = np.random.default_rng([SEED, 7, a.check, len(w)])
        log(f"{w}: n={D.n}, both_clear {int(Tw.both_clear.sum())}")
        r, c = coupling(w, D, T, a.check, a.jobs)
        crow.append(r); comps.append(c); log(f"{w} coupling: {r['c_L']:.3f} {r['c_M']:.3f} delta {r['delta_c']:.3f} [{r['delta_lo']:.3f},{r['delta_hi']:.3f}] q95 {r['matched_q95']:.3f}")
        if w == "all":
            for nm, m in (("all_marker", ~Tw.calls_stored.to_numpy()), ("all_stored", Tw.calls_stored.to_numpy())):
                r, c = coupling(nm, D, T, a.check, a.jobs, mask=m)
                crow.append(r); comps.append(c); log(f"{nm} coupling: delta {r['delta_c']:.3f} [{r['delta_lo']:.3f},{r['delta_hi']:.3f}] n {r['n_patients']}")
        # (2) clearly aberrant subset
        sub = list(Tw.index[Tw.both_clear])
        row = dict(set=w, n_set=D.n, n_clear_after_first_drop=len(sub))
        if sub:
            Ds = P.Data(w, donors=sub)
            row.update(n_clear_used=Ds.n, n_strata=len(Ds.groups))
        else:
            Ds = None; row.update(n_clear_used=0, n_strata=0)
        if Ds is not None and Ds.n >= 15:
            C, q = P.companions(Ds, P.N_SET)
            s2 = sim_for(Ds, a.check, np.random.default_rng([SEED, 8, a.check, len(w)]))
            res = SCR.score_one(s2, Ds, q, np.random.default_rng([SEED, 9, a.check, len(w)]))
            row.update(res, estimable=True, companion_D_q95_matched=q["matched"]["D95"], companion_D_q95_responsive=q["responsive"]["D95"],
                       companion_R_q05_matched=q["matched"]["R05"], companion_R_q05_responsive=q["responsive"]["R05"])
        else:
            row.update(estimable=False)
        srow.append(row)
        log(f"{w} subset: {row}")
        # (4) aberrance gap vs T influence (descriptive)
        sim = sim_for(D, a.check, np.random.default_rng([SEED, 10, a.check, len(w)]))
        inf = influence(D, sim)
        rho = spearmanr(Tw.gap.to_numpy(), inf)
        prow.append(dict(set=w, n=D.n, spearman_gap_vs_T_influence=float(rho[0]), p=float(rho[1])))
        log(f"{w}: gap vs T influence rho {rho[0]:.3f} p {rho[1]:.3f}")
        if w == "primary" or w == "all":
            T.loc[D.donors, f"T_influence_{w}"] = inf
    pd.DataFrame(crow).to_csv(out / "coupling.csv", index=False)
    pd.DataFrame(srow).to_csv(out / "subset.csv", index=False)
    pd.concat(comps).to_csv(out / "companions_coupling.csv", index=False)
    pd.DataFrame(prow).to_csv(out / "gap_vs_T.csv", index=False)
    T.reset_index().to_csv(out / "patients.csv", index=False)
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
