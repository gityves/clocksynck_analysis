"""A476 post hoc diagnosis: why Artery - Aorta's volume increase in hypertension (E5 htn, A475 design) is "moves with
gene sets" under the moment control (K6) while the refit called it "up".

Runs the A475 E5 design through compass up to stage 4, hooks `compass._moment_sets` to get the exact inputs (matched
donors, anchors, responsive sets), prints aggregates only, then stops. Controlled access: no donor rows leave memory.
1. Volume (log z2 ratio) of the aorta per plane family: clock, 40 off-plane planes, 20 responsive sets (estimate, z).
2. Arm components (|G|^2 debiased, host variance V_h, z2) for the clock, the off-plane median and the responsive median.
3. Gene level: aorta-vs-host covariance of each clock gene's log expression (residual on stratum), case / control;
   the same for 300 expression-matched non-clock genes (is the rise specific to clock genes?).
4. Donor covariates: correlation of the per-donor aorta x host product on the top off-plane planes with age, ischaemic
   time, RIN, cohort, within arm (pooled correlation; aggregates only).

    RUN_CAP_GB=20 paper/common/run.sh .../diag_aorta.py --jobs 2
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path[:0] = [str(EXP / "A475_compass_port_followup/scripts"), str(EXP / "A470_compass_port_check/scripts"),
                str(EXP.parent)]

import clocksync as cs  # noqa: E402
import importlib  # noqa: E402
C = importlib.import_module("clocksync.compass")
from clocksync import moments as M  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

TARGET = "Artery - Aorta"
KEYS = {"donor", "compartment", "stratum", "depth", "n_cells", "resection", "rin"}


class Done(Exception):
    pass


def q(v, p):
    return float(np.nanquantile(v, p))


def diagnose(table, anc, sets, lab, levels, targets, wf, n_perm, seed, donors):
    t = table.assign(donor=table.donor.astype(str))
    lab = lab.copy()
    lab.index = lab.index.astype(str)
    offs = M.off_plane(t, wf, C.N_OFF_PLANE, np.random.default_rng([seed, 41]))
    ws = {"clock": wf, **{f"off_{i}": w for i, w in enumerate(offs)},
          **{f"responsive_{i}": w for i, w in enumerate((sets or {}).get("responsive", []))}}
    print(f"anchors {len(anc)}; target in anchors: {TARGET in anc}; donors per level "
          f"{lab.value_counts().to_dict()}", flush=True)

    # 1. per-plane volume
    m = M.moment_contrast(t, ws, anc, lab, levels, targets=[TARGET], n_perm=n_perm, seed=seed, style=C.MOMENT_STYLE)
    m["family"] = m.source.str.replace(r"_\d+$", "", regex=True)
    for a in [x for x in ("volume", "shared", "noise", "coupling") if x in set(m.axis)]:
        r = m[m.axis == a]
        print(f"\n== {a}: clock estimate {r[r.family == 'clock'].estimate.iloc[0]:+.3f} z "
              f"{r[r.family == 'clock'].z.iloc[0]:+.2f}")
        for f in ("off", "responsive"):
            s = r[r.family == f]
            print(f"   {f:10s} n {len(s)}  estimate median {s.estimate.median():+.3f} q05 {q(s.estimate, .05):+.3f} "
                  f"q95 {q(s.estimate, .95):+.3f} | z median {s.z.median():+.2f} q95|z| {q(s.z.abs(), .95):.2f} "
                  f"max {s.z.max():+.2f}; share z > clock z {np.mean(s.z > r[r.family == 'clock'].z.iloc[0]):.2f}")
    vol = m[m.axis == "volume"].set_index("source")

    # 2. arm components
    sub = t[t.donor.isin(lab.index)].reset_index(drop=True)
    donors_all = np.array(sorted(set(sub.donor)), dtype=object)
    strat = sub.groupby("donor")["stratum"].first().reindex(donors_all).astype(str).to_numpy() if "stratum" in sub \
        else np.array(["all"] * len(donors_all))
    s_codes, s_idx = np.unique(strat, return_inverse=True)
    di = {d: i for i, d in enumerate(donors_all)}
    arm_d = (lab.reindex(donors_all).to_numpy() == levels[1]).astype(int)
    grp_arm = np.tile([0, 1], len(s_codes))
    idx = pd.MultiIndex.from_arrays([sub.compartment, sub.donor])
    hs = [j for j in anc if j != TARGET]

    def pair(w):
        xs, vs = M._states(sub, w)
        g = pd.DataFrame({"re": xs.real, "im": xs.imag, "v": vs}, index=idx).groupby(level=[0, 1]).mean()
        x = g.re + 1j * g.im
        xk = x.loc[TARGET]
        hk = pd.concat([x.loc[j] for j in hs if j in x.index.get_level_values(0)], axis=1).mean(axis=1)
        common = xk.index.intersection(hk.index)
        ii = np.array([di[d] for d in common])
        return (xk.loc[common].to_numpy(complex), hk.loc[common].to_numpy(complex),
                g.v.loc[TARGET].loc[common].to_numpy(float), s_idx[ii] * 2 + arm_d[ii], common)

    comp = []
    for name, w in ws.items():
        x, h, vx, code, _ = pair(w)
        arms = M._arm_fit(x, h, vx, code, grp_arm, 2 * len(s_codes))
        if any(a is None for a in arms):
            continue
        for lv, (G, G2, Vk, Vh, Vkr, n) in zip(levels, arms):
            comp.append(dict(source=name, level=lv, G2=G2, Vh=Vh, Vk=Vk, z2=G2 / Vh ** 2, corr=abs(G) / np.sqrt(Vkr * Vh)))
    comp = pd.DataFrame(comp)
    comp["family"] = comp.source.str.replace(r"_\d+$", "", regex=True)
    w = comp.pivot_table(index=["family", "source"], columns="level", values=["G2", "Vh", "Vk", "z2", "corr"])
    lr = pd.DataFrame({k: np.log(w[(k, levels[1])].clip(lower=1e-12) / w[(k, levels[0])].clip(lower=1e-12))
                       for k in ("G2", "Vh", "Vk", "z2")})
    lr["corr_" + levels[0]] = w[("corr", levels[0])]
    lr["corr_" + levels[1]] = w[("corr", levels[1])]
    print("\n== arm components, log(case / control); corr = |G| / sqrt(Vk Vh) per arm")
    print(lr.groupby(level=0).median().round(3).to_string())
    print("clock:", lr.xs("clock", level=0).round(3).to_string(header=False))

    # 4. covariates vs per-donor aorta x host product on the off-plane planes that rise most
    top = vol[vol.index.str.startswith("off_")].sort_values("z", ascending=False).index[:5]
    prod = []
    for name in ["clock", *top]:
        x, h, vx, code, common = pair(ws[name])
        xc = x - pd.Series(x).groupby(code).transform("mean").to_numpy()
        hc = h - pd.Series(h).groupby(code).transform("mean").to_numpy()
        prod.append(pd.Series(np.real(xc * np.conj(hc)), index=common, name=name))
    P = pd.concat(prod, axis=1)
    d = donors.copy()
    d.index = d.index.astype(str)
    d = d.reindex(P.index)
    d["case"] = (lab.reindex(P.index) == levels[1]).astype(float)
    d["vent"] = (d.get("cohort", pd.Series("x", index=d.index)) == "vent").astype(float)
    rin = sub[sub.compartment == TARGET].groupby("donor").rin.mean().reindex(P.index) if "rin" in sub else None
    if rin is not None:
        d["rin_aorta"] = rin
    covs = [c for c in ("case", "age", "male", "ischaemic_h", "vent", "rin_aorta", "hardy") if c in d]
    print("\n== Spearman correlation of per-donor aorta x host product (stratum x arm centred) with covariates")
    print(pd.DataFrame({c: P.corrwith(d[c].astype(float), method="spearman") for c in covs}).round(3).to_string())
    off_mean = P[list(top)].mean(axis=1)
    print("covariate balance case vs control (means):",
          d.groupby("case")[[c for c in covs if c != "case"]].mean().round(2).to_dict("index"))
    print("top-5 off-plane product mean by cohort x arm:",
          off_mean.groupby([d["vent"], d["case"]]).mean().round(4).to_dict())

    # 3. gene level: cross-tissue covariance of log expression, clock genes vs matched non-clock genes
    genes = [g for g in t.columns if g not in KEYS and pd.api.types.is_numeric_dtype(t[g])]
    clock = list(wf.genes)
    le = np.log1p(sub[genes].to_numpy(float) / sub.depth.to_numpy(float)[:, None] * 1e6)
    L = pd.DataFrame(le, columns=genes, index=idx)
    Lt = L.loc[TARGET]
    Lh = L[L.index.get_level_values(0).isin(hs)].groupby(level=1).mean()
    common = Lt.index.intersection(Lh.index)
    Lt, Lh = Lt.loc[common], Lh.loc[common]
    code = pd.Series(s_idx[[di[x] for x in common]] * 2 + arm_d[[di[x] for x in common]], index=common)
    Lt = Lt - Lt.groupby(code).transform("mean")
    Lh = Lh - Lh.groupby(code).transform("mean")
    case = arm_d[[di[x] for x in common]] == 1
    cov1 = (Lt[case] * Lh[case]).mean()
    cov0 = (Lt[~case] * Lh[~case]).mean()
    vt1, vt0 = Lt[case].var(), Lt[~case].var()
    mean_expr = sub[sub.compartment == TARGET][genes].div(sub[sub.compartment == TARGET].depth, axis=0).mean()
    nonclock = [g for g in genes if g not in clock and mean_expr[g] > 0]
    rng = np.random.default_rng(0)
    lo, hi = mean_expr[clock].quantile(0.1), mean_expr[clock].quantile(0.9)
    pool = [g for g in nonclock if lo <= mean_expr[g] <= hi]
    ctrl = list(rng.choice(pool, min(300, len(pool)), replace=False))
    tab = pd.DataFrame({"cov_control": cov0, "cov_case": cov1, "var_aorta_control": vt0, "var_aorta_case": vt1})
    tab["d_cov"] = tab.cov_case - tab.cov_control
    tab["log_var_ratio"] = np.log(tab.var_aorta_case / tab.var_aorta_control)
    print("\n== clock genes: aorta x host covariance of log expression per arm (residual on stratum x arm)")
    print(tab.loc[clock].round(4).to_string())
    print(f"matched non-clock genes (n {len(ctrl)}): d_cov median {tab.loc[ctrl].d_cov.median():+.4f} "
          f"q25 {tab.loc[ctrl].d_cov.quantile(.25):+.4f} q75 {tab.loc[ctrl].d_cov.quantile(.75):+.4f}; "
          f"share d_cov > 0 {np.mean(tab.loc[ctrl].d_cov > 0):.2f}; log var ratio median "
          f"{tab.loc[ctrl].log_var_ratio.median():+.3f}")
    print(f"clock genes: d_cov median {tab.loc[clock].d_cov.median():+.4f}; share > 0 "
          f"{np.mean(tab.loc[clock].d_cov > 0):.2f}; log var ratio median {tab.loc[clock].log_var_ratio.median():+.3f}")
    # gene-gene: the shared (host-locked) covariance matrix of the clock genes per arm, its leading direction
    for lv, msk in ((levels[0], ~case), (levels[1], case)):
        S = (Lt[clock][msk].T.to_numpy() @ Lh[clock][msk].to_numpy()) / msk.sum()
        S = (S + S.T) / 2
        ev, evec = np.linalg.eigh(S)
        v = evec[:, -1] * np.sign(evec[:, -1].sum())
        print(f"{lv}: shared clock-gene covariance, top eigenvalues {np.round(ev[::-1][:3], 4).tolist()}; leading "
              f"direction loadings {dict(zip(clock, np.round(v, 2)))}")
    raise Done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--style", default=None, help="compass MOMENT_STYLE (fit4: adds the shared-covariance rows, K8/K9)")
    a = ap.parse_args()
    if a.style:
        C.MOMENT_STYLE = a.style
    limit_threads(1 if a.jobs > 1 else 4)
    import p_gtex
    holder = {}

    def run(name, data, n_jobs, **kw):
        holder["donors"] = kw.get("donors")
        orig = C._moment_sets

        def hook(table, anc, sets, lab, levels, targets, wf, n_perm, seed, body_ks=None):
            diagnose(table, anc, sets, lab, levels, targets, wf, n_perm, seed, holder["donors"])
        C._moment_sets = hook
        try:
            cs.compass(data, mode="fast", seed=0, n_jobs=n_jobs, gene_set_stat="moments", **kw)
        except Done:
            print("\ndiagnosis done", flush=True)
        finally:
            C._moment_sets = orig

    p_gtex.run = run
    p_gtex.e5(a.jobs, "htn", "named")


if __name__ == "__main__":
    main()
