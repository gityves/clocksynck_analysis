"""A524: do cancer cells follow the patient's time less closely than the fibroblasts of the same tumours?

Registered in paper/docs/registered_experiments.md (A524). Per cancer (the A513 compass inputs: purified cancer cells
`tumour:epi_high` with the tumour stroma of the same patients), both arms are read on one host per patient built from
the A513 anchors without the reference (`Dataset.host`), with `clocksync.moments.paired_contrast` (style fit4: coupling
at the common host spread, net of counting noise; within-patient swap null, 2,000 draws, seed 524) on the clock, 200
off-plane planes and 200 responsive sets. Pooled by inverse variance over cancers.

    python a524.py --stage power [--jobs 6]   swap-null SDs and MDE (no estimate written) -> output/a524/power.csv
    python a524.py --stage score [--jobs 6]   contrasts, families, verdicts             -> output/a524/*.csv
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

import clocksync as cs
from clocksync import pairwise
from clocksync.config import limit_threads
from clocksync.moments import off_plane, paired_contrast
from clocksync.waveform import gtex

import a513

OUT = a513.OUT / "a524"
CASE = a513.TARGET
REFS = {"fibroblast": "tumour:fibroblast", "endothelial": "tumour:endothelial"}  # primary, descriptive
SEED, N_SWAP, N_FAM = 524, 2000, 200
MDE_K, MARGIN = 2.49, 0.10
MIN_BOTH = 10


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def units(ref: str):
    """Per cancer: (table, host Series) with `ref` excluded from the host; cancers without a remaining anchor dropped."""
    inp, high = a513.inputs(), a513.split_high()
    wf = gtex()
    out = {}
    for c in inp.cancer[inp.read]:
        t = a513.table(c, high)
        anc = [a for a in a513.anchors_of(t) if a != ref]
        if len(anc) < 2:  # `Dataset.host` needs >= 2 anchors (deviation 1, before scoring)
            log(f"{c}: fewer than 2 anchors besides {ref} ({anc}): not read")
            continue
        ds = cs.Dataset(t, anchors=anc, waveform=wf, mixed_strata=True, name=f"A524_{c}")
        h = ds.host()
        host = pd.Series(h.x.to_numpy() + 1j * h.y.to_numpy(), index=h.index.astype(str))
        both = set(t[t.compartment == CASE].donor) & set(t[t.compartment == ref].donor) & set(host.index)
        if len(both) < MIN_BOTH:
            log(f"{c}: {len(both)} patients with both arms and a host: not read")
            continue
        out[c] = (t, host, anc)
        log(f"{c}: {len(both)} patients, host {anc}")
    return out


def waveforms(t, families: bool) -> dict:
    wf = gtex()
    ws = {"clock": wf}
    if families:
        ws.update({f"off_{i}": w for i, w in enumerate(off_plane(t, wf, N_FAM, np.random.default_rng([SEED, 41])))})
        ws.update({f"responsive_{i}": w for i, w in enumerate(
            pairwise.companions(t, N_FAM, "responsive", np.random.default_rng([SEED, 7]), waveform=wf))})
    return ws


def contrast(t, host, ref, families, jobs) -> pd.DataFrame:
    """paired_contrast over waveform chunks (swap draws depend only on seed and patients: identical in every chunk)."""
    ws = waveforms(t, families)
    names = list(ws)
    chunks = [names[i::jobs] for i in range(jobs)] if jobs > 1 and len(names) > 1 else [names]
    keep = ["donor", "compartment", "stratum", "n_cells", "depth"] + sorted(set().union(*(ws[n].genes for n in names)))
    tt = t[[c for c in keep if c in t.columns]]
    parts = Parallel(n_jobs=min(jobs, len(chunks)))(delayed(paired_contrast)(
        tt, {n: ws[n] for n in ch}, {CASE: ref}, {CASE: host}, n_perm=N_SWAP, seed=SEED, style="fit4")
        for ch in chunks if ch)
    m = pd.concat(parts, ignore_index=True)
    m["family"] = m.source.str.replace(r"_\d+$", "", regex=True)
    return m


def pooled(e: pd.Series, s: pd.Series):
    w = 1 / s ** 2
    E = float((e * w).sum() / w.sum())
    return E, float(E * np.sqrt(w.sum())), float(1 / np.sqrt(w.sum()))


def power(jobs):
    rows = []
    for c, (t, host, anc) in units(REFS["fibroblast"]).items():
        m = contrast(t, host, REFS["fibroblast"], False, 1)
        r = m[(m.axis == "coupling")].iloc[0]
        rows.append(dict(cancer=c, n=int(r.n), host=";".join(anc), null_sd=float(r.sd), mde=MDE_K * float(r.sd)))
    p = pd.DataFrame(rows)
    w = 1 / p.null_sd ** 2
    sd = float(1 / np.sqrt(w.sum()))
    p = pd.concat([p, pd.DataFrame([dict(cancer="pooled", n=int(p.n.sum()), null_sd=sd, mde=MDE_K * sd,
                                         decidable=MDE_K * sd <= MARGIN)])], ignore_index=True)
    OUT.mkdir(parents=True, exist_ok=True)
    p.to_csv(OUT / "power.csv", index=False)
    print(p.to_string(index=False))


def score(jobs):
    if not (OUT / "power.csv").exists():
        raise SystemExit("power note first")
    cls = pd.read_csv(a513.OUT / "classes.csv").set_index("cancer")
    allm = []
    for label, ref in REFS.items():
        fam = label == "fibroblast"
        for c, (t, host, anc) in units(ref).items():
            log(f"{label} {c}: contrasts")
            m = contrast(t, host, ref, fam, jobs)
            allm.append(m.assign(cancer=c, ref_label=label, host=";".join(anc)))
    M = pd.concat(allm, ignore_index=True)
    M.to_csv(OUT / "moments.csv", index=False)

    cp = M[M.axis == "coupling"]
    prim = cp[cp.ref_label == "fibroblast"]
    clock = prim[prim.family == "clock"].set_index("cancer")
    rows = []
    for c, r in clock.iterrows():
        fz = {f: prim[(prim.cancer == c) & (prim.family == f)].z for f in ("off", "responsive")}
        rows.append(dict(cancer=c, n=int(r.n), host=r.host, estimate=r.estimate, sd=r.sd, z=r.z, p=norm.cdf(r.z),
                         q05_z_off=float(np.nanquantile(fz["off"], .05)),
                         q05_z_responsive=float(np.nanquantile(fz["responsive"], .05)),
                         a513_class=cls.loc[c, "class"] if c in cls.index else "",
                         a513_patterned=bool(c in cls.index and cls.loc[c, "q_LR"] < 0.05
                                             and str(cls.loc[c, "beats_gene_sets"]) == "True")))
    pc = pd.DataFrame(rows)
    pc["q"] = multipletests(pc.p, method="fdr_bh")[1]
    pc["beyond_families"] = (pc.z < pc.q05_z_off) & (pc.z < pc.q05_z_responsive)
    pc["partly_detached"] = pc.a513_patterned & (pc.q < 0.05) & pc.beyond_families & (pc.estimate < 0)
    pc.to_csv(OUT / "per_cancer.csv", index=False)

    E, Z, S = pooled(clock.estimate, clock.sd)
    fams = {}
    for f in ("off", "responsive"):
        r = prim[prim.family == f]
        zs = [pooled(g.set_index("cancer").estimate, g.set_index("cancer").sd)[1] for _, g in r.groupby("source")]
        fams[f] = np.array(zs)
    v = dict(cancers=len(clock), patients=int(clock.n.sum()), E=E, se=S, Z=Z, p=norm.cdf(Z),
             q05_Z_off=float(np.quantile(fams["off"], .05)), q05_Z_responsive=float(np.quantile(fams["responsive"], .05)),
             pct_off=float((fams["off"] <= Z).mean()), pct_responsive=float((fams["responsive"] <= Z).mean()))
    v["H524_1"] = Z < -1.645
    v["H524_2"] = v["H524_1"] and Z < v["q05_Z_off"] and Z < v["q05_Z_responsive"]
    v["H524_3_n"] = int(pc.partly_detached.sum())
    v["H524_3_cancers"] = ";".join(pc.cancer[pc.partly_detached])
    pd.DataFrame([v]).to_csv(OUT / "tests.csv", index=False)

    d = cp[(cp.family == "clock")][["ref_label", "cancer", "n", "host", "estimate", "sd", "z"]]
    other = M[(M.family == "clock") & M.axis.isin(["volume", "noise", "offset"])][
        ["ref_label", "cancer", "axis", "estimate", "sd", "z"]]
    dep = []
    for c in clock.index:
        t = a513.table(c, a513.split_high())
        for k in (CASE,) + tuple(REFS.values()):
            x = t[t.compartment == k]
            dep.append(dict(cancer=c, compartment=k, median_depth=float(x.depth.median()),
                            median_cells=float(x.n_cells.median())))
    d.to_csv(OUT / "descriptive_coupling.csv", index=False)
    other.to_csv(OUT / "descriptive_axes.csv", index=False)
    pd.DataFrame(dep).to_csv(OUT / "depth.csv", index=False)
    print(pc.round(4).to_string(index=False))
    print(pd.DataFrame([v]).T.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads()
    OUT.mkdir(parents=True, exist_ok=True)
    power(a.jobs) if a.stage == "power" else score(a.jobs)
