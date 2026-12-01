"""A455 (registered 2026-12-01 in `paper/docs/registered_experiments.md`): is the lower coupling of obese donors' metabolic organs
(A450 rematched A164 obesity design, d* -0.122) a loss of drive, more own noise, or a phase offset?

Per tissue (case minus control, `Dataset.contrast` on one host as A164): dz = log z2 ratio (the shared rhythm at a common host
spread), dpsi = log psi ratio, doff = offset_diff_h. Per cohort module (eligible metabolic organs) and companion-organ means,
Delta = module - companion organs; pooled over cohorts by inverse bootstrap variance (A164 `pool`). Resamples: A164 matched-set
bootstraps (cases jointly over tissues, host refitted), the same draws for every readout, tissue and gene set.

  --stage power   (a) reproduction of the A450 rematched d* (no ratio written); (b) bootstrap draws, centred on their own mean
                  (14 genes; observed values neither printed nor written); companion pseudo-clock sets (100 per cohort);
                  (c, d) branch power under the registered truths, margins, decidability; (f) timing of one gene drop
                  -> output/a455/power/{power,margins,companions,truths,timing}.csv
  --stage check   (g) score code path on scrambled clock genes (5 bootstraps, 3 companion sets, 3 drops); prints no observed value
  --stage score   the one scoring run (needs a decidable branch in power/power.csv): observed readouts, 500 bootstraps (same
                  seeds as the power stage), H455 branches, core loop and its gene-drop null
                  -> output/a455/score/{tissues,pooled,tests,drops,paired}.csv
Controlled access (GTEx phenotypes): matched sets stay in memory; aggregates only.

    python a455.py --stage power|check|score [--jobs 6]
"""
from __future__ import annotations

import argparse
import itertools
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import rin_balance as RB  # noqa: E402

A = RB.A164  # compute_a164
B = RB.ML.B  # compute_a208 (pseudo_sets)
cs, gtex = A.cs, RB.gtex
from clocksync.config import limit_threads  # noqa: E402

OUT = RB.OUT / "a455"
REM = RB.OUT / "a450" / "raw" / "a164"
CAL = float(pd.read_csv(RB.OUT / "a450" / "calipers.csv").query("design == 'A164' and contrast == 'obese'").caliper.iloc[0])
WF = cs.gtex()
TRIO = ("PER1", "PER2", "NR1D1")
READ = ("d_star", "log_z2_ratio", "log_psi_ratio", "offset_diff_h")  # per tissue; the three readouts are columns 1-3
RX = {"z": 1, "psi": 2, "off": 3}
N_BOOT, N_COMP, D_SIZE, OFF_TRUTH, K_MARGIN, Z90, POWER = 500, 100, 0.122, 1.0, 2.93, 1.645, 0.8
MAX_DROP_H = 4.0


def say(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- design -------------------------------------------------------------------------------------------------------------------

def setup(scramble: bool = False) -> dict:
    """Per cohort: clock pseudobulk, anchors, the A450 rematched obesity plan (tissue -> matched sets). Matching is blind to clock
    data (A164 `plan_of` with the A450 RIN caliper)."""
    rin = RB.rin_table().to_dict()
    ph = A.K.protected()
    st = {}
    for c, h in A.COH.items():
        pb, don = A.K.cohort(h)
        pb = pb[pb.compartment.isin(set(A.S.TISSUES) | set(A.TISS))].reset_index(drop=True)
        q = don[["hardy", "male", "ischaemic_h"]].join(ph[["age", "bmi", "t2d", "steroid"]]).dropna(subset=["age", "ischaemic_h"])
        td = {t: set(pb.donor[pb.compartment == t]) for t in A.TISS}
        plan, _, _ = A.plan_of(q, td, "obese", 10, rin, CAL)
        if scramble:  # each clock gene's values permuted across donors within compartment (code check only)
            rng = np.random.default_rng([455, len(c)])
            for g in WF.genes:
                for _, i in pb.groupby("compartment").groups.items():
                    pb.loc[i, g] = rng.permutation(pb.loc[i, g].to_numpy())
        st[c] = dict(pb=pb, anchors=[a for a in A.S.TISSUES if a in set(pb.compartment)], plan=plan, hardy=h)
        say(f"{c}: tissues {list(plan)}; sets {[len(v) for v in plan.values()]}")
    return st


def roles(plan) -> tuple[np.ndarray, np.ndarray]:
    t = list(plan)
    return np.array([x in A.MET for x in t]), np.array([x in A.COMP for x in t])


def read(ds, lab, t) -> tuple:
    """(d*, log z2 ratio, log psi ratio, offset h) of tissue t, plus the control arm's (S0, psi)."""
    try:
        r = ds.contrast(lab, targets=[t], n_perm=0, n_boot=0, blocks="none").table.loc[t]
        return tuple(float(r.get(k, np.nan)) for k in READ), (float(r.get("S0_control", np.nan)), float(r.get("psi_control", np.nan)))
    except Exception:  # noqa: BLE001
        return (np.nan,) * 4, (np.nan, np.nan)


def point(pb, anchors, plan, waveform=None, drop=None) -> np.ndarray:
    """(tissues, 4) readouts of one gene set on the matched sets."""
    limit_threads(1)
    ds = cs.Dataset(pb, anchors=anchors, waveform=waveform or "human", drop_genes=list(drop) if drop else None)
    return np.array([read(ds, A.labels(plan[t]), t)[0] for t in plan])


def boot_chunk(pb, anchors, plan, seeds, core: bool):
    """A164 `boot_chunk` with every readout: (replicates, gene sets (14[, core]), tissues, 4)."""
    limit_threads(1)
    cases = sorted({s[0] for v in plan.values() for s in v})
    by_case = {t: {s[0]: s for s in plan[t]} for t in plan}
    out = []
    for sd in seeds:
        draw = np.random.default_rng(sd).choice(len(cases), len(cases))
        sets, mp = {t: [] for t in plan}, set()
        for j, i in enumerate(draw):
            for t in plan:
                s = by_case[t].get(cases[i])
                if s is not None:
                    sets[t].append((s, j))
                    mp.update((d, f"{d}@{j}") for d in s)
        m = pd.DataFrame(sorted(mp), columns=["orig", "copy"])
        rep = pb.merge(m, left_on="donor", right_on="orig")
        rep["donor"] = rep["copy"]
        rep = rep.drop(columns=["orig", "copy"]).reset_index(drop=True)
        anc = [a for a in anchors if a in set(rep.compartment)]
        dss = [cs.Dataset(rep, anchors=anc)] + ([cs.Dataset(rep, anchors=anc, drop_genes=list(TRIO))] if core else [])
        out.append([[read(ds, pd.concat([A.labels([s], copy=j) for s, j in sets[t]]), t)[0] if sets[t] else (np.nan,) * 4
                     for t in plan] for ds in dss])
    return np.array(out, float)


def boots(st, n, jobs, core: bool) -> dict:
    """{cohort: (n, gene sets, tissues, 4)}; seeds seed_of('A455', cohort) + i, as registered."""
    res = {}
    for c, s in st.items():
        seed0 = A.seed_of("A455", c)
        seeds = [seed0 + i for i in range(n)]
        size = max(1, int(np.ceil(n / (jobs * 4))))
        ch = [seeds[i:i + size] for i in range(0, n, size)]
        t0, parts = time.time(), []
        for k, r in enumerate(Parallel(n_jobs=jobs, return_as="generator")(
                delayed(boot_chunk)(s["pb"], s["anchors"], s["plan"], x, core) for x in ch), 1):
            parts.append(r)
            say(f"bootstrap {c}: chunk {k}/{len(ch)} ({time.time() - t0:.0f} s)")
        res[c] = np.concatenate(parts)
    return res


# ---- companions and drops -------------------------------------------------------------------------------------------------------

def companion_task(c, i, pbw, anchors, plan, w):
    cols = ["donor", "compartment", "depth"] + list(w.genes)
    try:
        return c, i, point(pbw[cols], anchors, plan, waveform=w)
    except Exception:  # noqa: BLE001  counted below
        return c, i, None


def companions(st, n, jobs) -> dict:
    """{cohort: (n, tissues, 4)} of expression-matched pseudo-clock sets (A208 `pseudo_sets`, seed as A164 / A235's helper)."""
    tasks, pbs = [], {}
    for c, s in st.items():
        ws = B.pseudo_sets(s["hardy"], n, A.seed_of("A455pseudo", c))
        genes = sorted({g for w in ws for g in w.genes})
        pbw, _ = gtex.load(tissues=list(set(s["pb"].compartment)), hardy=s["hardy"], genes=genes, depth="library_size",
                           require_tod=False)
        pbs[c] = pbw[pbw.donor.isin(set(s["pb"].donor))].reset_index(drop=True)
        tasks += [(c, i, w) for i, w in enumerate(ws)]
    out = {c: np.full((n, len(st[c]["plan"]), 4), np.nan) for c in st}
    t0, fail = time.time(), 0
    for k, (c, i, r) in enumerate(Parallel(n_jobs=jobs, return_as="generator")(
            delayed(companion_task)(c, i, pbs[c], st[c]["anchors"], st[c]["plan"], w) for c, i, w in tasks), 1):
        if r is None:
            fail += 1
        else:
            out[c][i] = r
        if k % 20 == 0 or k == len(tasks):
            say(f"companions {k}/{len(tasks)} ({time.time() - t0:.0f} s; failed {fail})")
    return out


def drop_task(st, drop):
    return drop, {c: point(s["pb"], s["anchors"], s["plan"], drop=drop) for c, s in st.items()}


def drops_of(st, todo, jobs) -> dict:
    out, t0 = {}, time.time()
    for k, (d, r) in enumerate(Parallel(n_jobs=jobs, return_as="generator")(delayed(drop_task)(st, d) for d in todo), 1):
        out[d] = r
        if k % 20 == 0 or k == len(todo):
            say(f"drops {k}/{len(todo)} ({time.time() - t0:.0f} s)")
    return out


# ---- statistics ---------------------------------------------------------------------------------------------------------------

def summaries(arr, met, comp) -> np.ndarray:
    """(..., tissues, 4) -> (..., 3 statistics [module, companion organs, Delta], 4 readouts)."""
    m = np.nanmean(arr[..., met, :], axis=-2)
    k = np.nanmean(arr[..., comp, :], axis=-2)
    return np.stack([m, k, m - k], axis=-2)


def weights(bsum: dict) -> dict:
    """{(statistic, readout): {cohort: weight}} from the bootstrap SDs (A164 `pool`)."""
    w = {}
    for j, i in itertools.product(range(3), range(4)):
        se = {c: float(np.nanstd(b[:, j, i], ddof=1)) for c, b in bsum.items()}
        _, _, w[j, i] = A.pool({c: 0.0 for c in se}, se)
    return w


def pooled(x: dict, w: dict) -> np.ndarray:
    """(..., 3, 4) per cohort -> pooled (..., 3, 4) with fixed weights."""
    some = next(iter(x.values()))
    out = np.full(some.shape, np.nan)
    for j, i in itertools.product(range(3), range(4)):
        out[..., j, i] = sum(w[j, i][c] * x[c][..., j, i] for c in w[j, i])
    return out


def logit(p):
    return np.log(p / (1 - p))


def branches(est_d, se_d, est_m, comp, m_z, m_psi):
    """H455 branches (arrays over replicates): est_d / se_d Delta (readouts z, psi, off), est_m module, comp: dict of the
    companion-set criteria. Interval = estimate +- 1.645 SE (power) or given as (lo, hi) arrays (score)."""
    lo = {r: est_d[r] - Z90 * se_d[r] for r in RX} if se_d is not None else {r: est_d[r][0] for r in RX}
    hi = {r: est_d[r] + Z90 * se_d[r] for r in RX} if se_d is not None else {r: est_d[r][1] for r in RX}
    drive = (hi["z"] < 0) & (est_m["z"] < comp["z_q05"]) & (lo["psi"] > -m_psi) & (hi["psi"] < m_psi)
    noise = (lo["psi"] > 0) & (est_m["psi"] > comp["psi_q95"]) & (lo["z"] > -m_z) & (hi["z"] < m_z)
    offset = ((lo["off"] > 0) | (hi["off"] < 0)) & (np.abs(est_m["off"]) > comp["off_abs_q95"])
    neither = (lo["z"] > -m_z) & (hi["z"] < m_z) & (lo["psi"] > -m_psi) & (hi["psi"] < m_psi)
    return dict(drive=drive, own_noise=noise, offset=offset, neither_beyond_margin=neither)


def comp_criteria(G) -> dict:
    """Companion criteria from pooled set values G (sets, 3, 4): module dz q05, dpsi q95, |doff| q95, and their medians."""
    m = G[:, 0, :]
    return dict(z_q05=np.nanquantile(m[:, 1], .05), psi_q95=np.nanquantile(m[:, 2], .95),
                off_abs_q95=np.nanquantile(np.abs(m[:, 3]), .95), z_med=np.nanmedian(m[:, 1]), psi_med=np.nanmedian(m[:, 2]),
                off_med=np.nanmedian(m[:, 3]), n_sets=int(np.isfinite(m[:, 1]).sum()))


# ---- stages -------------------------------------------------------------------------------------------------------------------

def stage_power(args):
    out = OUT / ("power_smoke" if args.n_boot or args.n_comp else "power")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    st = setup()
    # (a) reproduction of the A450 rematched d* and the control arm's coupling at the common spread (no ratio kept)
    ref = pd.read_csv(REM / "a164_tissues.csv").query("design == 'obese'").set_index(["cohort", "tissue"]).d_star
    cstar, worst = {}, 0.0
    for c, s in st.items():
        ds = cs.Dataset(s["pb"], anchors=s["anchors"])
        cstar[c] = {}
        for t in s["plan"]:
            r, (s0, psi) = read(ds, A.labels(s["plan"][t]), t)
            worst = max(worst, abs(r[0] - ref[(c, t)]))
            cstar[c][t] = s0 / (s0 + 2 * psi)
    say(f"(a) reproduction of A450 rematched d*: max |difference| {worst:.2e} over {sum(len(s['plan']) for s in st.values())} tissues")
    assert worst < 1e-9, "A450 d* not reproduced"
    # (b) bootstrap noise (14 genes), centred; timing
    tb = time.time()
    bt = boots(st, args.n_boot or N_BOOT, args.jobs, core=False)
    t_boot = time.time() - tb
    roles_ = {c: roles(s["plan"]) for c, s in st.items()}
    bsum = {c: summaries(bt[c][:, 0], *roles_[c]) for c in st}
    noise = {c: b - np.nanmean(b, axis=0) for c, b in bsum.items()}
    w = weights(bsum)
    pn = pooled(noise, w)  # (n, 3, 4) centred pooled draws
    se = {(j, i): float(np.nanstd(pn[:, j, i], ddof=1)) for j, i in itertools.product(range(3), range(4))}
    m_z = float(np.ceil(K_MARGIN * se[2, 1] * 100) / 100)
    m_psi = float(np.ceil(K_MARGIN * se[2, 2] * 100) / 100)
    # companions
    tc = time.time()
    G = companions(st, args.n_comp or N_COMP, args.jobs)
    t_comp = time.time() - tc
    Gp = pooled({c: summaries(G[c], *roles_[c]) for c in st}, w)
    crit = comp_criteria(Gp)
    pd.DataFrame([crit]).to_csv(out / "companions.csv", index=False)
    np.save(out / "companions_pooled.npy", Gp)
    # (c) truths
    tr, trows = {}, []
    for c, s in st.items():
        met, comp = roles_[c]
        dz = np.zeros(len(s["plan"]))
        for k, t in enumerate(s["plan"]):
            if met[k]:
                cc = cstar[c][t]
                dz[k] = logit(max(cc - D_SIZE, 0.01)) - logit(cc)
                trows.append(dict(cohort=c, tissue=t, cstar_control=cc, dz_drive=dz[k], dpsi_noise=-dz[k]))
        z0 = np.zeros((len(s["plan"]), 4))
        tD, tN, tO = z0.copy(), z0.copy(), z0.copy()
        tD[:, 1], tN[:, 2], tO[met, 3] = dz, -dz, OFF_TRUTH
        tO2 = z0.copy()
        tO2[met, 3] = 2 * OFF_TRUTH
        tr[c] = dict(zero=z0, D=tD, N=tN, O=tO, O2=tO2)
    pd.DataFrame(trows).to_csv(out / "truths.csv", index=False)
    rows = []
    for name in ("zero", "D", "N", "O", "O2"):
        T = pooled({c: summaries(tr[c][name], *roles_[c]) for c in st}, w)  # (3, 4)
        est_d = {r: T[2, i] + pn[:, 2, i] for r, i in RX.items()}
        base = {"z": crit["z_med"], "psi": crit["psi_med"], "off": crit["off_med"]}
        est_m = {r: base[r] + T[0, i] + pn[:, 0, i] for r, i in RX.items()}
        b = branches(est_d, {r: se[2, i] for r, i in RX.items()}, est_m, crit, m_z, m_psi)
        rows.append(dict(truth=name, truth_Delta_z=T[2, 1], truth_Delta_psi=T[2, 2], truth_Delta_off=T[2, 3],
                         **{f"rate_{k}": float(np.mean(v)) for k, v in b.items()}))
    P = pd.DataFrame(rows).set_index("truth")
    size_psi_N, size_z_D = abs(P.truth_Delta_psi["N"]), abs(P.truth_Delta_z["D"])
    dec = pd.DataFrame([
        dict(branch="drive", power=P.rate_drive["D"], other_margin=m_psi, alternative_size=size_psi_N,
             decidable=bool(P.rate_drive["D"] >= POWER and m_psi < size_psi_N), type1=P.rate_drive["zero"]),
        dict(branch="own_noise", power=P.rate_own_noise["N"], other_margin=m_z, alternative_size=size_z_D,
             decidable=bool(P.rate_own_noise["N"] >= POWER and m_z < size_z_D), type1=P.rate_own_noise["zero"]),
        dict(branch="offset", power=P.rate_offset["O"], other_margin=np.nan, alternative_size=OFF_TRUTH,
             decidable=bool(P.rate_offset["O"] >= POWER), type1=P.rate_offset["zero"])])
    dec["power_offset_2h"] = [np.nan, np.nan, P.rate_offset["O2"]]
    P.reset_index().to_csv(out / "power_truths.csv", index=False)
    dec.to_csv(out / "power.csv", index=False)
    pd.DataFrame([dict(m_z=m_z, m_psi=m_psi, se_Delta_z=se[2, 1], se_Delta_psi=se[2, 2], se_Delta_off=se[2, 3],
                       se_module_z=se[0, 1], se_module_psi=se[0, 2], se_module_off=se[0, 3], n_boot=len(pn),
                       weights_Delta_z=";".join(f"{c}:{x:.3f}" for c, x in w[2, 1].items()),
                       weights_Delta_psi=";".join(f"{c}:{x:.3f}" for c, x in w[2, 2].items()))]).to_csv(out / "margins.csv", index=False)
    np.save(out / "noise_pooled_centred.npy", pn)
    # (f) timing of one drop (value not kept)
    td = time.time()
    drops_of(st, [TRIO[:2] + ("CRY1",)], 1)
    t_drop = time.time() - td
    proj = t_drop * 364 / args.jobs / 3600
    pd.DataFrame([dict(boot_s=t_boot, comp_s=t_comp, one_drop_s=t_drop, drops_364_projected_h=proj,
                       drop_rule="all 364" if proj <= MAX_DROP_H else "100 random + trio")]).to_csv(out / "timing.csv", index=False)
    pd.set_option("display.width", 250)
    say("margins\n" + pd.read_csv(out / "margins.csv").round(4).to_string(index=False))
    say("companions (pooled module, sets)\n" + pd.DataFrame([crit]).round(4).to_string(index=False))
    say("branch rates under each truth\n" + P.round(3).to_string())
    say("decision\n" + dec.round(3).to_string(index=False))
    say(f"timing: bootstrap {t_boot / 60:.1f} min, companions {t_comp / 60:.1f} min, one drop {t_drop:.0f} s; 364 drops ~{proj:.1f} h")
    say(f"done {(time.time() - t0) / 60:.1f} min")


def drop_list(rule: str) -> list:
    alld = list(itertools.combinations(WF.genes, 3))
    trio = tuple(g for g in WF.genes if g in TRIO)
    if rule == "all 364":
        return alld
    rng = np.random.default_rng(336)
    pick = [alld[i] for i in rng.choice(len(alld), 100, replace=False)]
    return pick + ([trio] if trio not in pick else [])


def stage_score(args, check: bool = False):
    out = OUT / ("check" if check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    dec = pd.read_csv(OUT / "power" / "power.csv").set_index("branch")
    if not check and not dec.decidable.any():
        sys.exit("A455: no branch decidable at the rematched n (registered stop); not scored")
    mg = pd.read_csv(OUT / "power" / "margins.csv").iloc[0]
    m_z, m_psi = float(mg.m_z), float(mg.m_psi)
    st = setup(scramble=check)
    roles_ = {c: roles(s["plan"]) for c, s in st.items()}
    n_boot = 5 if check else N_BOOT
    obs14 = {c: point(s["pb"], s["anchors"], s["plan"]) for c, s in st.items()}
    obsc = {c: point(s["pb"], s["anchors"], s["plan"], drop=TRIO) for c, s in st.items()}
    bt = boots(st, n_boot, args.jobs, core=True)
    G = companions(st, 3, args.jobs) if check else None
    Gp = np.load(OUT / "power" / "companions_pooled.npy") if not check else None
    bsum = {g: {c: summaries(bt[c][:, k], *roles_[c]) for c in st} for k, g in enumerate(("14", "core"))}
    w = weights(bsum["14"])  # the 14-gene weights for every pooled value (core, companions, drops)
    if check:
        Gp = pooled({c: summaries(G[c], *roles_[c]) for c in st}, w)
    crit = comp_criteria(Gp)
    rows, trows = [], []
    for g, obs in (("14", obs14), ("core", obsc)):
        O = pooled({c: summaries(obs[c], *roles_[c]) for c in st}, w)
        Bp = pooled(bsum[g], w)
        for j, stat in enumerate(("module", "companion_organs", "Delta")):
            for r, i in RX.items():
                rows.append(dict(genes=g, statistic=stat, readout=r, estimate=O[j, i], lo90=np.nanquantile(Bp[:, j, i], .05),
                                 hi90=np.nanquantile(Bp[:, j, i], .95), boot_se=float(np.nanstd(Bp[:, j, i], ddof=1)),
                                 n_boot=int(np.isfinite(Bp[:, j, i]).sum())))
        for c, s in st.items():
            for k, t in enumerate(s["plan"]):
                b = bt[c][:, 0 if g == "14" else 1, k]
                trows.append(dict(genes=g, cohort=c, tissue=t, role="module" if t in A.MET else "companion", n_sets=len(s["plan"][t]),
                                  **{f"{n}": obs[c][k, x] for x, n in enumerate(READ)},
                                  **{f"{n}_lo90": np.nanquantile(b[:, x], .05) for x, n in enumerate(READ)},
                                  **{f"{n}_hi90": np.nanquantile(b[:, x], .95) for x, n in enumerate(READ)}))
    R = pd.DataFrame(rows)
    pd.DataFrame(trows).to_csv(out / "tissues.csv", index=False)
    R.to_csv(out / "pooled.csv", index=False)
    # H455 (14 genes)
    r14 = R[R.genes == "14"].set_index(["statistic", "readout"])
    est_d = {r: (np.array([r14.lo90["Delta", r]]), np.array([r14.hi90["Delta", r]])) for r in RX}
    est_m = {r: np.array([r14.estimate["module", r]]) for r in RX}
    b = branches(est_d, None, est_m, crit, m_z, m_psi)
    tests = [dict(branch=k, result=bool(v[0]), decidable=bool(dec.decidable.get(k, True)) if k in dec.index else np.nan)
             for k, v in b.items()]
    T = pd.DataFrame(tests)
    T["m_z"], T["m_psi"] = m_z, m_psi
    for k, v in crit.items():
        T[f"companion_{k}"] = v
    T.to_csv(out / "tests.csv", index=False)
    # paired 14 - core on the shared bootstraps (Delta per readout)
    P14, Pc = pooled(bsum["14"], w), pooled(bsum["core"], w)
    prow = []
    for r, i in RX.items():
        dd = P14[:, 2, i] - Pc[:, 2, i]
        prow.append(dict(readout=r, diff_14_minus_core=r14.estimate["Delta", r] - R.query("genes == 'core'").set_index(["statistic", "readout"]).estimate["Delta", r],
                         lo90=np.nanquantile(dd, .05), hi90=np.nanquantile(dd, .95)))
    pd.DataFrame(prow).to_csv(out / "paired.csv", index=False)
    # gene-drop null
    rule = pd.read_csv(OUT / "power" / "timing.csv").drop_rule.iloc[0]
    todo = drop_list(rule)[:3] if check else drop_list(rule)
    dv = drops_of(st, todo, args.jobs)
    drows = []
    for d, res in dv.items():
        Dp = pooled({c: summaries(res[c], *roles_[c]) for c in st}, w)
        drows.append(dict(drop="+".join(d), trio=set(d) == set(TRIO), Delta_z=Dp[2, 1], Delta_psi=Dp[2, 2], Delta_off=Dp[2, 3],
                          module_z=Dp[0, 1], module_psi=Dp[0, 2], module_off=Dp[0, 3]))
    Dd = pd.DataFrame(drows)
    Dd.to_csv(out / "drops.csv", index=False)
    if check:
        say(f"check done: {len(trows)} tissue rows, {len(rows)} pooled rows, {len(Dd)} drops, branches computed "
            f"({', '.join(b)}); companion sets valid {crit['n_sets']}; no value printed ({(time.time() - t0) / 60:.1f} min)")
        return
    pd.set_option("display.width", 250)
    say("pooled\n" + R.round(4).to_string(index=False))
    say("tests\n" + T.round(4).to_string(index=False))
    say("paired 14 - core\n" + pd.read_csv(out / "paired.csv").round(4).to_string(index=False))
    say(f"done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("power", "check", "score"), required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--n-boot", type=int, default=None, help="power stage only (smoke runs)")
    ap.add_argument("--n-comp", type=int, default=None, help="power stage only (smoke runs)")
    args = ap.parse_args()
    args.jobs = min(args.jobs, 6)
    limit_threads(1)
    if args.stage == "power":
        stage_power(args)
    else:
        stage_score(args, check=args.stage == "check")


if __name__ == "__main__":
    main()
