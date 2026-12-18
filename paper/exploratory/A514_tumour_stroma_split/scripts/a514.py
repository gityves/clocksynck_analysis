"""A514: tumour stroma, a lost drive or a noisier clock? Paired moment split of tumour vs adjacent-normal fibroblasts.

Registered in paper/docs/registered_experiments.md (A514). The 34 A387 cohorts, genome-wide tables of `tables.py`
(output/tables/*.parquet, rows = a387.cohort_table), pooled on the genes present in every cohort. Per pair (case vs its
adjacent-normal reference) both arms are read on one clock host per patient built without the reference
(`Dataset.host`), with `clocksync.moments.paired_contrast` (within-patient swap null, 2,000 draws, seed 514), on the
clock, 200 off-plane planes (`moments.off_plane`, seed [514, 41]) and 200 responsive sets (`pairwise.companions`, seed
[514, 7]); compass stage-4 rules (K10 / K11) applied to the paired rows.

    python a514.py --stage power [--jobs 6]   swap-null SDs and MDE (no estimate written)  -> output/power.csv
    python a514.py --stage score [--jobs 6]   paired moments, families, verdicts          -> output/{moments,verdicts,
                                                                                               descriptive}.csv
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
TABLES = OUT / "tables"
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP.parent))
sys.path.insert(0, str(EXP / "A227_tme_compartment_pairing" / "scripts"))
import clocksync as cs  # noqa: E402
from clocksync import pairwise  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.moments import off_plane, paired_contrast  # noqa: E402
from clocksync.waveform import gtex  # noqa: E402

KEYS = ["donor", "compartment", "stratum", "n_cells", "depth"]
PAIRS = {"fibroblast": ("tumour:fibroblast", "adjacent_normal:fibroblast",
                        ["adjacent_normal:endothelial", "adjacent_normal:mural"]),
         "endothelial": ("tumour:endothelial", "adjacent_normal:endothelial",
                         ["adjacent_normal:fibroblast", "adjacent_normal:mural"])}
TRIO = ["PER1", "PER2", "NR1D1"]
SEED, N_SWAP, N_FAM = 514, 2000, 200
MDE_K, EXPECTED = 2.49, 2 * np.log(0.80)  # one-sided 5 %, 80 %; A387 loudness 0.80 as a log z2 change
MARGIN = np.log(1.5)  # compass own-noise margin


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def load() -> pd.DataFrame:
    """All cohorts on the genes present in every cohort (missing genes in a cohort are not zeros)."""
    import pyarrow.parquet as pq
    fs = sorted(TABLES.glob("*.parquet"))
    genes = set.intersection(*(set(pq.read_schema(f).names) - set(KEYS) for f in fs))
    genes = sorted(genes)
    t = pd.concat([pd.read_parquet(f, columns=KEYS + genes) for f in fs], ignore_index=True)
    t["donor"] = t.donor.astype(str)
    log(f"{len(fs)} cohorts, {t.donor.nunique()} patients, {len(t)} rows, {len(genes)} common genes")
    return t


def hosts(t, wf) -> dict:
    """Per case: the clock host of the pair's anchors (the reference excluded), complex state per patient."""
    out = {}
    for case, ref, anc in PAIRS.values():
        ds = cs.Dataset(t, anchors=anc, waveform=wf, mixed_strata=True, name=f"A514_{case}")
        h = ds.host()
        out[case] = pd.Series(h.x.to_numpy() + 1j * h.y.to_numpy(), index=h.index.astype(str))
    return out


def waveforms(t, wf, families=True) -> dict:
    ws = {"clock": wf}
    if families:
        ws.update({f"off_{i}": w for i, w in enumerate(off_plane(t, wf, N_FAM, np.random.default_rng([SEED, 41])))})
        ws.update({f"responsive_{i}": w for i, w in enumerate(
            pairwise.companions(t, N_FAM, "responsive", np.random.default_rng([SEED, 7]), waveform=wf))})
    return ws


def run(t, ws, host, style, jobs, exposure=None, n_perm=N_SWAP, seed=SEED):
    """`paired_contrast` over waveform chunks in parallel (the swap draws depend only on seed and patients: identical
    in every chunk)."""
    pairs = {c: r for c, r, _ in PAIRS.values()}
    names = list(ws)
    chunks = [names[i::jobs] for i in range(jobs)] if jobs > 1 else [names]
    keep = [c for c in t.columns if c in KEYS] + sorted(set().union(*(ws[n].genes for n in names)))
    tt = t[keep]
    parts = Parallel(n_jobs=min(jobs, len(chunks)))(delayed(paired_contrast)(
        tt, {n: ws[n] for n in ch}, pairs, host, n_perm=n_perm, seed=seed, style=style, exposure=exposure)
        for ch in chunks if ch)
    m = pd.concat(parts, ignore_index=True)
    m["family"] = m.source.str.replace(r"_\d+$", "", regex=True)
    return m


def power(t, jobs):
    wf = gtex()
    host = hosts(t, wf)
    rows = []
    for style in ("fit4", "fit"):
        m = run(t, {"clock": wf}, host, style, 1)
        for (case, axis), r in m.groupby(["compartment", "axis"]):
            rows.append(dict(style=style, compartment=case, axis=axis, n=int(r.n.iloc[0]), null_sd=float(r.sd.iloc[0])))
    p = pd.DataFrame(rows)
    vol = p[(p["style"] == "fit4") & (p.axis == "volume")].assign(mde=lambda d: MDE_K * d.null_sd,
                                                                    expected=EXPECTED)
    vol["decidable_H514_1"] = vol.mde <= abs(EXPECTED)
    psi = p[(p["style"] == "fit") & (p.axis == "noise")].assign(half_width=lambda d: 1.645 * d.null_sd)
    psi["decidable_steady"] = psi.half_width < MARGIN / 2
    out = pd.concat([p, vol[["compartment", "mde", "expected", "decidable_H514_1"]].assign(style="fit4", axis="volume"),
                     psi[["compartment", "half_width", "decidable_steady"]].assign(style="fit", axis="noise")])
    out = out.groupby(["style", "compartment", "axis"], as_index=False).first()
    out.to_csv(OUT / "power.csv", index=False)
    print(out.to_string(index=False))


def _q(v, q):
    return float(np.quantile(np.nan_to_num(np.asarray(v, float), nan=0.0), q))


def judge(rows) -> dict:
    """Compass stage-4 rules (K10 volume, K11 own noise) on one case's paired rows (style fit4)."""
    fams = [f for f in ("off", "responsive") if (rows.family == f).any()]
    clock = rows[rows.family == "clock"].set_index("axis")
    v = dict(z_volume=clock.z["volume"], z_shared=clock.z["shared"], est_noise=clock.estimate["noise"],
             z_noise=clock.z["noise"])
    for f in fams:
        r = rows[rows.family == f]
        v[f"q95_absz_volume_{f}"] = _q(np.abs(r[r.axis == "volume"].z), 0.95)
        var = r[r.axis == "variance"].estimate
        v[f"q95_variance_{f}"], v[f"q05_variance_{f}"] = _q(var, 0.95), _q(var, 0.05)
    beats_v = all(abs(v["z_volume"]) > v[f"q95_absz_volume_{f}"] for f in fams) and \
        np.sign(v["z_shared"]) == np.sign(v["z_volume"])
    e = v["est_noise"]
    beats_n = all((e > v[f"q95_variance_{f}"]) if e > 0 else (e < v[f"q05_variance_{f}"]) for f in fams)
    v.update(volume_beats_families=bool(beats_v), noise_beats_families=bool(beats_n))
    return v


def score(t, jobs):
    if not (OUT / "power.csv").exists():
        raise SystemExit("power note first")
    pw = pd.read_csv(OUT / "power.csv")
    wf = gtex()
    host = hosts(t, wf)
    ws = waveforms(t, wf)
    log(f"{len(ws)} waveforms; fit4")
    m4 = run(t, ws, host, "fit4", jobs)
    log("fit (log psi), clock only")
    m1 = run(t, {"clock": wf}, host, "fit", 1)
    pd.concat([m4.assign(style="fit4"), m1.assign(style="fit")]).to_csv(OUT / "moments.csv.gz", index=False)
    rows = []
    for case, ref, _ in PAIRS.values():
        r4 = m4[m4.compartment == case]
        if r4.empty:
            continue
        v = judge(r4)
        lp = m1[(m1.compartment == case) & (m1.axis == "noise")].iloc[0]
        lo, hi = lp.estimate - 1.645 * lp.sd, lp.estimate + 1.645 * lp.sd
        p = pw[(pw.compartment == case)]
        dec1 = bool(p[(p["style"] == "fit4") & (p.axis == "volume")].decidable_H514_1.iloc[0])
        decs = bool(p[(p["style"] == "fit") & (p.axis == "noise")].decidable_steady.iloc[0])
        h1 = ("not decidable" if not dec1 else
              "PASS" if (v["z_volume"] < -1.645 and v["volume_beats_families"]) else "FAIL")
        noisier = v["est_noise"] > 0 and v["noise_beats_families"]
        steady = decs and (-MARGIN < lo) and (hi < MARGIN)
        h2 = "noisier" if noisier else "steady" if steady else "undecided"
        clock = r4[r4.family == "clock"].set_index("axis")
        rows.append(dict(compartment=case, reference=ref, n=int(r4.n.iloc[0]), **v,
                         volume_estimate=clock.estimate["volume"], coupling_estimate=clock.estimate["coupling"],
                         coupling_z=clock.z["coupling"], offset_estimate_h=clock.estimate["offset"] * 12 / np.pi,
                         offset_z=clock.z["offset"], log_psi=lp.estimate, log_psi_lo90=lo, log_psi_hi90=hi,
                         H514_1=h1, H514_2=h2))
    V = pd.DataFrame(rows)
    V.to_csv(OUT / "verdicts.csv", index=False)
    print(V.T.to_string())
    descriptive(t, host, wf, jobs)


def descriptive(t, host, wf, jobs):
    """Core loop (own host on the core waveform), per cancer type (clock only), median depth per arm."""
    rows = []
    core = wf.drop(TRIO)
    mc = run(t, {"clock": core}, hosts(t, core), "fit4", 1)
    rows.append(mc.assign(scope="core loop"))
    import compute_a227 as M
    cancer = {d: M.cancer(d.split("|", 1)[0]) for d in t.donor.unique()}
    for c in sorted(set(cancer.values())):
        sub = t[t.donor.map(cancer) == c]
        try:
            r = run(sub, {"clock": wf}, host, "fit4", 1)
        except ValueError:
            continue
        if len(r):
            rows.append(r.assign(scope=f"cancer:{c}"))
    D = pd.concat(rows, ignore_index=True)
    D.to_csv(OUT / "descriptive.csv", index=False)
    dep = []
    for case, ref, _ in PAIRS.values():
        both = set(t.donor[t.compartment == case]) & set(t.donor[t.compartment == ref])
        for k in (case, ref):
            dep.append(dict(compartment=k, patients=len(both),
                            median_depth=float(t[(t.compartment == k) & t.donor.isin(both)].depth.median())))
    pd.DataFrame(dep).to_csv(OUT / "depth.csv", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads()
    t = load()
    (power if a.stage == "power" else score)(t, a.jobs)


if __name__ == "__main__":
    main()
