"""A565 post hoc checks of the HBCC lead (registered, post hoc, in the A565 entry before running). Clock-gene tables,
`gene_sets=False`, compass mode as stated. Outputs: output/posthoc/<check>.csv.

    python posthoc.py ref|c1|c2|c3|c4|c4b|c4c|c4d|c4e|c5|c6 [--jobs 8] [--mode fast|paper] [--splits 60]
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output/posthoc"
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import data  # noqa: E402
from common.paths import DATA  # noqa: E402

NEURONS = ["brain:excitatory", "brain:inhibitory_MGE", "brain:inhibitory_CGE", "brain:inhibitory_other"]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def hbcc():
    """HBCC clock-gene table; donors with the contrast labels and the recorded Census fields."""
    pb, d = data.load("psychad_hbcc")
    r = pd.read_csv(DATA / "atlas/psychad_hbcc/donors.csv").assign(donor=lambda x: "psychad_hbcc:" + x.donor_id).set_index("donor")
    d = d.join(r[["genetic_ancestry", "n_cells", "Tardive_dyskinesia", "ASCVD_status"]])
    return pb, d


def body_row(res, label, **extra):
    if res.body is None:
        return dict(run=label, verdict="no body-wide table (arm gate failed or < 4 compartments)", **extra)
    b = res.body.loc["coupling (d*)"]
    out = dict(run=label, d_star=b["estimate"], lo=b["lo"], hi=b["hi"], p=b["p"], mde=b["mde"], verdict=b["verdict"], **extra)
    return out


def compare(pb, d, col, levels, *, covariates=(), mode="fast", jobs=1, **kw):
    keep = d[d[col].isin(levels)]
    t = pb[pb.donor.isin(keep.index)].reset_index(drop=True)
    return cs.compass(t, donors=keep, groups=col, levels=tuple(levels), covariates=list(covariates), tissue="brain",
                      sampling="around the clock", mode=mode, seed=0, n_jobs=jobs, gene_sets=False, verbose=False, **kw)


def per_class(res, label):
    c = res.details.comparison
    if c is None or "d_star" not in c:
        return pd.DataFrame(dict(run=[label], compartment=["(no comparison: arm gate failed)"]))
    dn = [x for x in c.columns if x.startswith("donors_")]
    c = c.assign(donors_control=c[dn[0]], donors_case=c[dn[1]])
    return pd.DataFrame(dict(run=label, compartment=c.index, d_star=c.d_star.to_numpy(), lo=c.d_star_lo.to_numpy(),
                             hi=c.d_star_hi.to_numpy(), p=c.p_star.to_numpy(), n=[f"{a}/{b}" for a, b in zip(c.donors_control, c.donors_case)]))


def save(name, rows, classes=None):
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT / f"{name}.csv", index=False)
    if classes:
        pd.concat(classes).to_csv(OUT / f"{name}_classes.csv", index=False)
    print(pd.DataFrame(rows).round(3).to_string())


def ref(a):
    pb, d = hbcc()
    rows, cl = [], []
    for col in ("BD_hbcc", "SCZ_hbcc"):
        r = compare(pb, d, col, ("control", "case"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
        rows.append(body_row(r, f"{col} vs control ({a.mode}, no gene sets)")); cl.append(per_class(r, col))
    save("ref_" + a.mode, rows, cl)


def c1(a):
    frames = []
    spec = dict(HBCC=("psychad_hbcc", "BD_hbcc"), MSSM=("psychad_mssm", "SCZ_mssm"), RADC=("psychad_radc", "AD_radc"))
    pbs, ds = [], []
    for name, (table, col) in spec.items():
        pb, d = data.load(table)
        d = d[d[col] == "control"][["age", "sex"]].assign(cohort=name)
        pbs.append(pb[pb.donor.isin(d.index)]); ds.append(d)
    pb, d = pd.concat(pbs, ignore_index=True), pd.concat(ds)
    pb["stratum"] = "pooled"  # the cohort is the group (own baseline); strata cannot cross it
    rows, cl = [], []
    for ref_, case in (("MSSM", "HBCC"), ("RADC", "HBCC"), ("RADC", "MSSM")):
        r = compare(pb, d, "cohort", (ref_, case), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
        rows.append(body_row(r, f"{case} controls minus {ref_} controls ({a.mode})", donors=str(d.cohort.value_counts().to_dict())))
        cl.append(per_class(r, f"{case} vs {ref_}"))
        log("c1", case, ref_)
        save("c1_controls", rows, cl)
    save("c1_controls", rows, cl)


def c2(a):
    pb, d = hbcc()
    bd, sz = d.BD_hbcc == "case", d.SCZ_hbcc == "case"
    d = d.assign(dx=np.select([bd & ~sz, sz & ~bd], ["BD", "SCZ"], None))
    r = compare(pb, d, "dx", ("SCZ", "BD"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
    save("c2_bd_vs_scz", [body_row(r, f"BD minus SCZ, cases only ({a.mode})", donors=str(d.dx.value_counts().to_dict()))],
         [per_class(r, "BD vs SCZ")])


def _split(i, pb, d, mode):
    rng = np.random.default_rng([565, i])
    ctl = d.index[(d.BD_hbcc == "control")].to_numpy()
    perm = rng.permutation(ctl)
    A, B = set(perm[: len(perm) // 2]), set(perm[len(perm) // 2:])
    out = dict(split=i)
    for name, half in (("A", A), ("B", B)):
        dd = d[(d.BD_hbcc == "case") | d.index.isin(half)].copy()
        dd["g"] = np.where(dd.BD_hbcc == "case", "case", "control")
        r = compare(pb, dd, "g", ("control", "case"), covariates=["age", "sex"], mode=mode)
        b = r.body.loc["coupling (d*)"]
        out[f"BD_vs_{name}"], out[f"BD_vs_{name}_p"] = b["estimate"], b["p"]
    dd = d[d.index.isin(A | B)].copy()
    dd["g"] = np.where(dd.index.isin(A), "control", "case")  # B plays the case
    r = compare(pb, dd, "g", ("control", "case"), covariates=["age", "sex"], mode=mode)
    b = r.body.loc["coupling (d*)"]
    out["B_minus_A"], out["B_minus_A_p"] = b["estimate"], b["p"]
    return out


def c3(a):
    from joblib import Parallel, delayed
    pb, d = hbcc()
    log("c3", a.splits, "splits")
    rows = Parallel(n_jobs=a.jobs)(delayed(_split)(i, pb, d, a.mode) for i in range(a.splits))
    df = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "c3_splits.csv", index=False)
    s = dict(n=len(df), BD_halves_mean=float(df[["BD_vs_A", "BD_vs_B"]].stack().mean()),
             BD_halves_sd=float(df[["BD_vs_A", "BD_vs_B"]].stack().std()),
             share_BD_below_minus_027=float((df[["BD_vs_A", "BD_vs_B"]].stack() <= -0.27).mean()),
             halves_mean=float(df.B_minus_A.mean()), halves_sd=float(df.B_minus_A.std()),
             share_halves_le_minus_027=float((df.B_minus_A <= -0.27).mean()),
             share_halves_abs_ge_027=float((df.B_minus_A.abs() >= 0.27).mean()),
             share_halves_p_lt_005=float((df.B_minus_A_p < 0.05).mean()))
    pd.Series(s).to_csv(OUT / "c3_summary.csv"); print(pd.Series(s))


def smd(x, g):
    a, b = x[g == "control"], x[g == "case"]
    if pd.api.types.is_numeric_dtype(x):
        s = np.sqrt((a.var() + b.var()) / 2)
        return float((b.mean() - a.mean()) / s) if s > 0 else np.nan
    return {k: float(((b == k).mean() - (a == k).mean())) for k in x.dropna().unique()}


def c4(a):
    pb, d = hbcc()
    d = d.assign(male=(d.sex == "male").astype(float), european=(d.genetic_ancestry == "European").astype(float),
                 tardive=(d.Tardive_dyskinesia == "Yes").astype(float), ascvd=(d.ASCVD_status == "Yes").astype(float),
                 log_nuclei=np.log(d.n_cells))
    depth = pb.assign(logdepth=np.log(pb.depth), lognuc=np.log(pb.n_cells)).groupby("donor")[["logdepth", "lognuc"]].mean()
    d = d.join(depth)
    rows = []
    for col in ("BD_hbcc", "SCZ_hbcc"):
        g = d[col]
        for v in ("age", "male", "european", "tardive", "ascvd", "log_nuclei", "logdepth", "lognuc"):
            x = d.loc[g.isin(["control", "case"]), v]
            rows.append(dict(contrast=col, variable=v, smd=smd(x, g[x.index]), n_control=int((g == "control").sum()),
                             n_case=int((g == "case").sum())))
        for cls in sorted(pb.compartment.unique()):
            t = pb[(pb.compartment == cls) & pb.donor.isin(g.dropna().index)].set_index("donor")
            x = np.log(t.depth)
            rows.append(dict(contrast=col, variable=f"logdepth {cls}", smd=smd(x, g[x.index]), n_control=int((g[t.index] == "control").sum()),
                             n_case=int((g[t.index] == "case").sum()),
                             median_depth_control=float(t.depth[g[t.index] == "control"].median()),
                             median_depth_case=float(t.depth[g[t.index] == "case"].median()),
                             median_nuclei_control=float(t.n_cells[g[t.index] == "control"].median()),
                             median_nuclei_case=float(t.n_cells[g[t.index] == "case"].median())))
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT / "c4_smd.csv", index=False)
    print(pd.DataFrame(rows).round(3).to_string())
    # rerun BD matched on the unbalanced recorded ones (|smd| > 0.25 among age, male, european, log_nuclei)
    s = {r["variable"]: r["smd"] for r in rows if r["contrast"] == "BD_hbcc"}
    cov = [v for v in ("age", "male", "european", "log_nuclei") if abs(s[v]) > 0.25]
    log("c4 unbalanced:", cov)
    out, cl = [], []
    for name, covs in (("age, sex (the primary)", ["age", "sex"]), ("age, sex + unbalanced recorded", sorted(set(["age", "sex"]) | {c.replace("male", "sex") for c in cov}))):
        cv = [c for c in covs if c in d]
        r = compare(pb, d, "BD_hbcc", ("control", "case"), covariates=cv, mode=a.mode, jobs=a.jobs)
        out.append(body_row(r, f"BD, matched on {cv} ({a.mode})")); cl.append(per_class(r, f"BD matched {cv}"))
    if any(abs(s[v]) > 0.25 for v in ("european", "log_nuclei")):
        cv = ["age", "sex"] + [v for v in ("european", "log_nuclei") if abs(s[v]) > 0.25]
        r = compare(pb, d, "BD_hbcc", ("control", "case"), covariates=cv, mode=a.mode, jobs=a.jobs)
        out.append(body_row(r, f"BD, matched on {cv} ({a.mode})")); cl.append(per_class(r, f"BD matched {cv}"))
    save("c4_matched", out, cl)


def c4b(a):
    """Ancestry: BD and SCZ against controls within one genetic ancestry (the arms differ strongly: 86 % of BD cases and
    33 % of controls are European); and European against African controls."""
    pb, d = hbcc()
    rows, cl = [], []
    for anc in ("European", "African"):
        da = d[d.genetic_ancestry == anc]
        for col in ("BD_hbcc", "SCZ_hbcc"):
            x = da[col].value_counts()
            if x.get("case", 0) < 12 or x.get("control", 0) < 12:
                rows.append(dict(run=f"{col} vs control, {anc} only: too few ({x.get('control', 0)}/{x.get('case', 0)})"))
                continue
            r = compare(pb, da, col, ("control", "case"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
            rows.append(body_row(r, f"{col} vs control, {anc} only ({a.mode})", donors=f"{x.get('control', 0)}/{x.get('case', 0)}"))
            cl.append(per_class(r, f"{col} {anc}"))
            log("c4b", col, anc)
    ctl = d[(d.BD_hbcc == "control") & d.genetic_ancestry.isin(["European", "African"])]
    r = compare(pb, ctl, "genetic_ancestry", ("African", "European"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
    rows.append(body_row(r, f"European minus African controls ({a.mode})", donors=str(ctl.genetic_ancestry.value_counts().to_dict())))
    cl.append(per_class(r, "European vs African controls"))
    save("c4b_ancestry", rows, cl)


def c4c(a):
    """SCZ in MSSM within one genetic ancestry; European minus African MSSM controls."""
    pb, d = data.load("psychad_mssm")
    r0 = pd.read_csv(DATA / "atlas/psychad_mssm/donors.csv").assign(donor=lambda x: "psychad_mssm:" + x.donor_id).set_index("donor")
    d = d.join(r0[["genetic_ancestry"]])
    print(pd.crosstab(d.genetic_ancestry, d.SCZ_mssm))
    rows, cl = [], []
    for anc in ("European", "African"):
        da = d[d.genetic_ancestry == anc]
        x = da.SCZ_mssm.value_counts()
        if x.get("case", 0) < 12 or x.get("control", 0) < 12:
            rows.append(dict(run=f"SCZ_mssm vs control, {anc}: too few ({x.get('control', 0)}/{x.get('case', 0)})")); continue
        r = compare(pb, da, "SCZ_mssm", ("control", "case"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
        rows.append(body_row(r, f"SCZ_mssm vs control, {anc} only ({a.mode})", donors=f"{x.get('control', 0)}/{x.get('case', 0)}"))
        cl.append(per_class(r, f"SCZ MSSM {anc}")); log("c4c", anc)
    ctl = d[(d.SCZ_mssm == "control") & d.genetic_ancestry.isin(["European", "African"])]
    r = compare(pb, ctl, "genetic_ancestry", ("African", "European"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
    rows.append(body_row(r, f"MSSM European minus African controls ({a.mode})", donors=str(ctl.genetic_ancestry.value_counts().to_dict())))
    save("c4c_mssm_ancestry", rows, cl)


def c4d(a, ages=None, pairs=None):
    """Which group is unusual: HBCC controls, BD cases and SCZ cases, each against the MSSM controls of the same ancestry."""
    pb, d = hbcc()
    pm, dm = data.load("psychad_mssm")
    r0 = pd.read_csv(DATA / "atlas/psychad_mssm/donors.csv").assign(donor=lambda x: "psychad_mssm:" + x.donor_id).set_index("donor")
    dm = dm.join(r0[["genetic_ancestry"]])
    bd, sz = d.BD_hbcc == "case", d.SCZ_hbcc == "case"
    d = d.assign(who=np.select([bd & ~sz, sz & ~bd, d.BD_hbcc == "control"], ["HBCC BD", "HBCC SCZ", "HBCC control"], None))
    dm = dm.assign(who=np.where(dm.SCZ_mssm == "control", "MSSM control", None))
    keep = ["age", "sex", "genetic_ancestry", "who"]
    d = pd.concat([d[keep], dm[keep]]).dropna(subset=["who"])
    pb = pd.concat([pb, pm], ignore_index=True)
    pb = pb[pb.donor.isin(d.index)].reset_index(drop=True)
    pb["stratum"] = "pooled"  # the bank is the group (own baseline)
    rows, cl, name = [], [], "c4d_second_controls" if pairs is None else "c4e_second_controls_30_65"
    if pairs:
        d = d[(d.genetic_ancestry == "European") & d.age.between(*ages)]
        for ref_, case in pairs:
            n = d.who.value_counts()
            r = compare(pb, d, "who", (ref_, case), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
            rows.append(body_row(r, f"{case} minus {ref_}, European, {ages[0]}-{ages[1]} y ({a.mode})", donors=f"{n[ref_]}/{n[case]}"))
            cl.append(per_class(r, f"{case} vs {ref_}")); log("c4e", case, ref_)
            save(name, rows, cl)
        return
    for anc in ("European", "African"):
        da = d[d.genetic_ancestry == anc]
        n = da.who.value_counts()
        for case in ("HBCC control", "HBCC BD", "HBCC SCZ"):
            size = f"{n.get('MSSM control', 0)}/{n.get(case, 0)}"
            if min(n.get("MSSM control", 0), n.get(case, 0)) < 12:
                rows.append(dict(run=f"{case} minus MSSM control, {anc}: too few", donors=size)); continue
            r = compare(pb, da, "who", ("MSSM control", case), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
            rows.append(body_row(r, f"{case} minus MSSM control, {anc} ({a.mode})", donors=size))
            cl.append(per_class(r, f"{case} {anc}")); log("c4d", case, anc)
            save(name, rows, cl)
    save(name, rows, cl)


def c4e(a):
    """4d in European donors aged 30-65, where the ages of the two banks overlap."""
    c4d(a, ages=(30, 65), pairs=(("MSSM control", "HBCC control"), ("MSSM control", "HBCC BD"), ("HBCC control", "HBCC BD")))


def c5(a):
    pb, d = hbcc()
    rng = np.random.default_rng(565)
    lab = d.BD_hbcc
    gene = [c for c in pb.columns if c not in ("donor", "compartment", "stratum", "n_cells", "depth")]
    t = pb[pb.donor.isin(lab.dropna().index)].copy()
    t["arm"] = t.donor.map(lab)
    rows = []
    for cls, g in t.groupby("compartment"):
        m = g.groupby("arm").depth.median()
        lo, hi = m.idxmin(), m.idxmax()
        ratio = float(m[lo] / m[hi])
        rows.append(dict(compartment=cls, median_depth_control=float(m["control"]), median_depth_case=float(m["case"]), thinned_arm=hi, ratio=ratio))
        idx = g.index[g.arm == hi]
        t.loc[idx, gene] = rng.binomial(t.loc[idx, gene].round().astype(int).to_numpy(), ratio)
        t.loc[idx, "depth"] = t.loc[idx, "depth"] * ratio
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT / "c5_depth.csv", index=False)
    print(pd.DataFrame(rows).round(3))
    t = t.drop(columns="arm")
    r = compare(t, d, "BD_hbcc", ("control", "case"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
    save("c5_thinned", [body_row(r, f"BD, depth thinned to the lower arm per class ({a.mode})")], [per_class(r, "BD thinned")])


def c6(a):
    pb, d = hbcc()
    core = pb.drop(columns=["PER1", "PER2", "NR1D1"])
    rows, cl = [], []
    for name, t in (("14 genes", pb), ("core loop (no PER1, PER2, NR1D1)", core)):
        r = compare(t, d, "BD_hbcc", ("control", "case"), covariates=["age", "sex"], mode=a.mode, jobs=a.jobs)
        rows.append(body_row(r, f"BD, {name} ({a.mode})"))
        c = per_class(r, name); cl.append(c)
        rows[-1]["neuron_mean_d_star"] = float(c[c.compartment.isin(NEURONS)].d_star.mean())
        rows[-1]["all_mean_d_star"] = float(c.d_star.mean())
        res_full = r if name == "14 genes" else res_full
        if name == "14 genes":
            res_full = r
    save("c6_core", rows, cl)
    paired(a, pb, d)


def paired(a, pb, d):
    """Mean d* over all classes and over the neuronal classes, 14 genes minus core loop, on shared donor bootstraps
    (the compass dataset of the unmatched BD vs control contrast)."""
    keep = d[d.BD_hbcc.isin(["control", "case"])]
    t = pb[pb.donor.isin(keep.index)].reset_index(drop=True)
    r = cs.compass(t, donors=keep, groups="BD_hbcc", levels=("control", "case"), tissue="brain", sampling="around the clock",
                   mode="fast", seed=0, n_jobs=1, gene_sets=False, verbose=False)
    full = r.dataset
    short = full.rebuild(drop_genes=["PER1", "PER2", "NR1D1"])
    labels = keep.BD_hbcc
    targets = full.compartments

    def one(b):
        import warnings as w
        w.filterwarnings("ignore")
        rng = np.random.default_rng([565, 6, b])
        pair = [x.resample(np.random.default_rng([565, 6, b])) for x in (full, short)]
        names = pd.Series(pair[0].data.donor).drop_duplicates()
        drawn = pd.Series(names.str.split("#").str[0].map(labels).to_numpy(), index=names.to_numpy()).dropna()
        try:
            f, s = (x.contrast(drawn, levels=("control", "case"), targets=targets, n_perm=0, n_boot=0, host_prior="arm").table
                    for x in pair)
        except Exception:
            return None
        return {g: (f.d_star[sel].mean(), s.d_star[sel].mean()) for g, sel in
                (("all", f.index.isin(targets)), ("neurons", f.index.isin(NEURONS)))}

    from joblib import Parallel, delayed
    draws = [x for x in Parallel(n_jobs=a.jobs)(delayed(one)(b) for b in range(200)) if x]
    rows = []
    for g in ("all", "neurons"):
        arr = np.array([x[g] for x in draws])
        diff = arr[:, 0] - arr[:, 1]
        rows.append(dict(classes=g, replicates=len(arr), d_star_14=float(arr[:, 0].mean()), d_star_core=float(arr[:, 1].mean()),
                         diff_14_minus_core=float(diff.mean()), diff_lo=float(np.percentile(diff, 2.5)), diff_hi=float(np.percentile(diff, 97.5))))
    save("c6_paired", rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("check", choices=("ref", "c1", "c2", "c3", "c4", "c4b", "c4c", "c4d", "c4e", "c5", "c6"))
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--mode", default="fast")
    ap.add_argument("--splits", type=int, default=60)
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    globals()[a.check](a)


if __name__ == "__main__":
    main()
