"""A481 (registered in paper/docs/registered_experiments.md, "A481"): immune composition and the glucocorticoid program
against the host's internal phase in IBDverse ileum and TAURUS, with fit-free off-plane / responsive specificity.

  primaries   P1 IBDverse T share (condition strata), P2 TAURUS B / plasma share (within patient); Holm over two
  controls    G1 IBDverse, G2 TAURUS: glucocorticoid program in the reference stroma (A359 genes)
  secondary   other shares; IBDverse T per condition; MASLD person radius vs fibrosis (descriptive)
  companions  per readout: clock-plane fit-free r, off-plane and responsive families (200 each), q95

    python a481.py [--jobs 8]          (through paper/common/run.sh)
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "exploratory/A480_time_scout/scripts"))

import scout as S  # noqa: E402  (A480 loaders, host, shares)
from clocksync import deviation  # noqa: E402
from clocksync._core.controls import GC_TARGETS  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.moments import off_plane  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.pairwise import _log_mean, companions  # noqa: E402

GC = ["TSC22D3", "KLF9", "KLF15", "ZBTB16", "FKBP5", "PDK4", "TXNIP", "SGK1", "DDIT4"]  # A359 (NFIL3, BHLHE40 out)
N_PERM, N_SET, SEED = 10_000, 200, 481
FIBROSIS = {"0.0": 0, "1.0": 1, "2.0": 2, "3.0": 3, "4.0": 4, "0": 0, "1": 1, "2": 2, "3": 3, "4": 4, "F0": 0,
            "F0-1": 0.5, "F0-2 (not MASH)": 1, "F2-3": 2.5, "F3": 3, "F4": 4, "Cirrhosis": 4}  # A479 map


def r_stat(y, z):
    return float(abs(np.sum(y * np.conj(z))) / np.sqrt(np.sum(y ** 2) * np.sum(np.abs(z) ** 2)))


def perm_p(y, z, blocks, rng):
    """(k + 1) / (N_PERM + 1), z permuted within blocks."""
    obs = r_stat(y, z)
    blocks = np.asarray(blocks)
    idx = [np.flatnonzero(blocks == b) for b in np.unique(blocks)]
    zz = np.abs(np.sum(y ** 2)) ** 0.5 * np.sum(np.abs(z) ** 2) ** 0.5
    k = 0
    for _ in range(N_PERM):
        zp = z.copy()
        for i in idx:
            zp[i] = z[rng.permutation(i)]
        k += abs(np.sum(y * np.conj(zp))) / zz >= obs
    peak = float(np.mod(np.angle(np.sum(y * np.conj(z))), 2 * np.pi) * S.HOURS)
    return obs, (k + 1) / (N_PERM + 1), peak


def centre(v, blocks):
    return pd.Series(S.centred(np.asarray(v), np.asarray(blocks)), index=getattr(v, "index", None))


def gc_score(pb, anchors, stratum):
    """Per unit: mean over its anchors of the mean within-(compartment, stratum) z of log2 CPM of the GC genes."""
    t = pb[pb.compartment.isin(anchors)]
    g = [x for x in GC if x in t.columns]
    L = np.log2(t[g].div(t.depth, axis=0) * 1e6 + 1)
    key = t.compartment.astype(str) + "|" + t.donor.astype(str).map(stratum).astype(str)
    Z = L.groupby(key.to_numpy()).transform(lambda c: (c - c.mean()) / (c.std() if c.std() > 0 else np.nan))
    s = Z.mean(1, skipna=True)
    return s.groupby(t.donor.astype(str).to_numpy()).mean()


def plane_state(pb, anchors, wf):
    """Fit-free anchor state of a plane per unit: `deviation.states` (centred within compartment x stratum), mean over
    the unit's anchors (registered)."""
    limit_threads(1)
    warnings.filterwarnings("ignore")
    t = pb[pb.compartment.isin(anchors)]
    s = deviation.states(t[["donor", "compartment", "stratum", "depth"] + list(wf.genes)], wf)
    return s.groupby(level="donor").mean()


def families(pb, wf, gc_control, rng):
    out = {"off": off_plane(pb[["donor", "compartment", "stratum", "depth"] + list(wf.genes)], wf, N_SET, rng)}
    if gc_control:  # responsive_broad without the glucocorticoid targets (the program must not be its own companion)
        lm = _log_mean(pb, wf)
        lm = lm[~lm.index.isin(set(GC_TARGETS) | set(GC))]
        out["responsive"] = pseudo_waveforms(lm, N_SET, rng, wf, "responsive_broad")
    else:
        out["responsive"] = companions(pb, N_SET, "responsive", rng, wf)
    return out


def cohort(name, wf, jobs):
    co = S.load(*S.COHORTS[name], wf)
    zf = S.host_z(co["pb"], co["anchors"], wf, co["genes"])
    co["z"] = pd.Series(S.centred(zf.to_numpy(), co["stratum"].reindex(zf.index)), index=zf.index)
    full, _ = S.data.load(S.COHORTS[name][0])
    full["donor"] = full.donor.astype(str)
    co["full"] = full
    co["shares"] = S.shares(co)
    co["gc"] = gc_score(full, co["anchors"], co["stratum"].rename(index=str))
    rng = np.random.default_rng([SEED, sum(map(ord, name))])
    co["fam"] = {False: families(full, wf, False, rng), True: families(full, wf, True, rng)}
    states = {}
    for gcc in (False, True):
        ws = [("clock", wf)] + [(f"{f}_{i}", w) for f, l in co["fam"][gcc].items() for i, w in enumerate(l)]
        genes = sorted({g for _, w in ws for g in w.genes})
        sub = full.loc[full.compartment.isin(co["anchors"]), ["donor", "compartment", "stratum", "depth"] + genes]
        res = Parallel(n_jobs=jobs)(delayed(plane_state)(sub, co["anchors"], w) for _, w in ws)
        states[gcc] = dict(zip([k for k, _ in ws], res))
    co["states"] = states
    S.log(name, "host, shares, GC score and", sum(len(v) for v in states.values()), "plane states ready")
    return co


def taurus_units(co, series):
    """Biopsy series (site-centred) -> endoscopy mean -> patients with >= 2 endoscopies, centred within patient."""
    d = co["donors"].copy()
    d.index = d.index.astype(str)
    st = co["stratum"].rename(index=str)
    s = series.dropna()
    s = pd.Series(S.centred(s.to_numpy(), st.reindex(s.index).to_numpy()), index=s.index)
    e = (d.patient.astype(str) + "@" + d.timepoint.astype(str)).reindex(s.index)
    m = s.groupby(e).mean()
    pat = pd.Series(m.index.str.split("@").str[0], index=m.index)
    keep = pat.map(pat.value_counts()) >= 2
    m, pat = m[keep], pat[keep]
    return pd.Series(S.centred(m.to_numpy(), pat.to_numpy()), index=m.index), pat


def read(co, y_raw, name, readout, gc_control, rows, comp_rows, rng):
    """One readout: primary-style test on the host, then the fit-free companion comparison."""
    if name == "taurus":
        y, pat = taurus_units(co, y_raw)
        z, _ = taurus_units(co, co["z"])
        idx = y.index.intersection(z.index)
        y, z, blocks = y[idx], z[idx], pat[idx]
        planes = {k: taurus_units(co, v)[0].reindex(idx) for k, v in co["states"][gc_control].items()}
    else:
        d = co["donors"].copy()
        d.index = d.index.astype(str)
        cond = d.ibd_crohn_inflamed.map({"control": "healthy", "case": "inflamed"}).fillna("uninflamed")
        idx = y_raw.dropna().index.intersection(co["z"].index)
        blocks = cond.reindex(idx)
        y = centre(y_raw[idx], blocks)
        z = co["z"][idx]
        planes = {k: pd.Series(S.centred(v.reindex(idx).to_numpy(), blocks.to_numpy()), index=idx)
                  for k, v in co["states"][gc_control].items()}
    yv, zv = y.to_numpy(float), z.to_numpy()
    r, p, peak = perm_p(yv, zv, blocks.to_numpy(), rng)
    pr = {k: r_stat(yv, v.to_numpy()) for k, v in planes.items() if v.notna().all()}
    fam = pd.Series(pr)
    q = {f: float(np.quantile(fam[fam.index.str.startswith(f + "_")], 0.95)) for f in ("off", "responsive")}
    specific = pr["clock"] > max(q.values())
    rows.append(dict(cohort=name, readout=readout, units=len(yv), r=r, p=p, implied_peak_h=peak,
                     clock_plane_r=pr["clock"], off_q95=q["off"], responsive_q95=q["responsive"],
                     clock_specific=bool(specific)))
    comp_rows += [dict(cohort=name, readout=readout, plane=k, r=v) for k, v in pr.items()]
    S.log(name, readout, f"r {r:.3f} p {p:.4f} clock-plane {pr['clock']:.3f} q95 off {q['off']:.3f} "
                         f"responsive {q['responsive']:.3f}")


def masld_radius(wf, rng):
    """D: person host radius against fibrosis stage, within study; off-plane radius companion."""
    co = S.load(*S.COHORTS["masld_liver"], wf)
    d = co["donors"].copy()
    d.index = d.index.astype(str)
    zf = S.host_z(co["pb"], co["anchors"], wf, co["genes"])
    st = co["stratum"].rename(index=str).reindex(zf.index)
    z = pd.Series(S.centred(zf.to_numpy(), st.to_numpy()), index=zf.index)
    d = d[~d.living_donor.fillna(False).astype(bool)]  # A479: living-donor controls excluded from the fibrosis route
    fib = d.fibrosis.astype(str).map(FIBROSIS).reindex(z.index)
    ok = fib.notna()
    lr = pd.Series(S.centred(np.log(np.abs(z[ok])).to_numpy(), st[ok].to_numpy()), index=z[ok].index)
    f = pd.Series(S.centred(fib[ok].to_numpy(float), st[ok].to_numpy()), index=lr.index)
    slope = float(np.sum(lr * f) / np.sum(f ** 2))
    null = []
    blocks = st[ok].to_numpy()
    idx = [np.flatnonzero(blocks == b) for b in np.unique(blocks)]
    for _ in range(N_PERM):
        fp = f.to_numpy().copy()
        for i in idx:
            fp[i] = fp[rng.permutation(i)]
        null.append(np.sum(lr.to_numpy() * fp) / np.sum(fp ** 2))
    p = (np.sum(np.abs(null) >= abs(slope)) + 1) / (N_PERM + 1)
    full, _ = S.data.load(S.COHORTS["masld_liver"][0])
    full["donor"] = full.donor.astype(str)
    offs = []
    for w in off_plane(full[["donor", "compartment", "stratum", "depth"] + list(wf.genes)], wf, N_SET, rng):
        s = plane_state(full, co["anchors"], w).reindex(lr.index)
        lo = pd.Series(S.centred(np.log(np.abs(s)).to_numpy(), st[ok].to_numpy()), index=lr.index)
        offs.append(float(np.sum(lo * f) / np.sum(f ** 2)))
    return dict(cohort="masld_liver", readout="person host log radius per fibrosis stage", units=int(ok.sum()),
                slope=slope, p=float(p), off_plane_abs_q95=float(np.quantile(np.abs(offs), 0.95)),
                beyond_off_plane=bool(abs(slope) > np.quantile(np.abs(offs), 0.95)))


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    out, run = np.empty_like(p), 0.0
    for k, j in enumerate(o):
        run = max(run, min(1.0, (len(p) - k) * p[j]))
        out[j] = run
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    wf = S.cs.gtex()
    rows, comp = [], []
    rng = np.random.default_rng(SEED)
    ibd = cohort("ibdverse_ileum", wf, args.jobs)
    read(ibd, ibd["shares"]["ileum:T"], "ibdverse_ileum", "P1 T share", False, rows, comp, rng)
    read(ibd, ibd["gc"], "ibdverse_ileum", "G1 glucocorticoid program", True, rows, comp, rng)
    d = ibd["donors"].copy()
    d.index = d.index.astype(str)
    healthy = d.index[d.healthy.astype(bool)]
    read(ibd, ibd["gc"].reindex(healthy), "ibdverse_ileum", "G1 glucocorticoid program (healthy)", True, rows, comp, rng)
    for c in ("ileum:myeloid", "ileum:plasma", "ileum:B"):
        read(ibd, ibd["shares"][c], "ibdverse_ileum", f"E {c.split(':')[1]} share", False, rows, comp, rng)
    for cond in ("control", "case"):
        ids = d.index[d.ibd_crohn_inflamed == cond]
        read(ibd, ibd["shares"]["ileum:T"].reindex(ids), "ibdverse_ileum", f"E T share ({'healthy' if cond == 'control' else 'inflamed'})",
             False, rows, comp, rng)
    ids = d.index[d.ibd_crohn_uninflamed == "case"]
    read(ibd, ibd["shares"]["ileum:T"].reindex(ids), "ibdverse_ileum", "E T share (uninflamed)", False, rows, comp, rng)
    del ibd
    tau = cohort("taurus", wf, args.jobs)
    read(tau, tau["shares"]["gut:B_plasma"], "taurus", "P2 B / plasma share", False, rows, comp, rng)
    read(tau, tau["gc"], "taurus", "G2 glucocorticoid program", True, rows, comp, rng)
    for c in ("gut:T", "gut:myeloid"):
        read(tau, tau["shares"][c], "taurus", f"E {c.split(':')[1]} share", False, rows, comp, rng)
    del tau
    T = pd.DataFrame(rows)
    prim = T.readout.str.startswith("P")
    T.loc[prim, "p_holm"] = holm(T.loc[prim, "p"])
    T["verdict"] = ""
    for i, x in T.iterrows():
        sig = (x.p_holm if x.readout.startswith("P") else x.p) < 0.05
        T.loc[i, "verdict"] = ("rhythm, clock-specific" if sig and x.clock_specific else
                               "follows a shared non-clock axis: not called" if sig else "not detected")
    for gate, prims in (("G1 glucocorticoid program", ["P1 T share"]), ("G2 glucocorticoid program", ["P2 B / plasma share"])):
        g = T[T.readout == gate].iloc[0]
        ok = g.p < 0.05 and g.clock_specific
        for pr in prims:
            j = T.index[T.readout == pr][0]
            if T.loc[j, "verdict"] == "not detected":
                T.loc[j, "verdict"] = ("no composition rhythm of about 2-fold" if ok else "not interpretable (control failed)")
    T.to_csv(OUT / "primaries_controls_secondary.csv", index=False)
    pd.DataFrame(comp).to_csv(OUT / "companions.csv", index=False)
    M = pd.DataFrame([masld_radius(wf, rng)])
    M.to_csv(OUT / "masld_radius.csv", index=False)
    pd.set_option("display.width", 250)
    S.log("\n" + T.round(4).to_string(index=False))
    S.log("\n" + M.round(4).to_string(index=False))
    S.log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
