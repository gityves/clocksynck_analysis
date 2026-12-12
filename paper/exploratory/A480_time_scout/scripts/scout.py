"""A480 (BLIND scout; registered in paper/docs/registered_experiments.md, "A480"): can a local single-cell cohort time
its donors precisely enough to read a composition or program rhythm, and is its host amplitude free of the phase?

No association between a share, a program or an amplitude and the host phase or a group is computed: shares enter
only after a within-stratum permutation (S1), programs are simulated.

  R1  20 gene-half splits per cohort: split-half complex correlation of the stratum-centred half hosts, Spearman-Brown
      reliability of the full host, phase error SD (h) (A402c R1)                           -> output/r1.csv
  R2  TAURUS: phase disagreement of biopsies taken at one endoscopy (same hour)            -> output/r2.csv
  R3  host amplitude: split-half reliability of the per-donor radius, share of its variance explained by phase
      harmonics, host anisotropy, phase spread                                              -> output/r3.csv
  S1  power of the A402b statistic for a rhythm added to the permuted log2 share of each immune compartment, and to a
      Gaussian program score, at the observed phase and with the R1 error                  -> output/s1.csv

    python scout.py [--jobs 8]          (through paper/common/run.sh)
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
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))

import clocksync as cs  # noqa: E402
from clocksync import anchors as A  # noqa: E402
from clocksync import deviation  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import data  # noqa: E402

COHORTS = {"ibdverse_ileum": ("ibd_ileum_genome", "ileum"), "taurus": ("taurus_genome", "gut"),
           "kpmp_kidney": ("kidney_sc_genome", "kidney"), "masld_liver": ("masld_pooled_genome", "liver"),
           "seaad_mtg": ("seaad_mtg", "brain")}
META = ["donor", "compartment", "stratum", "n_cells", "depth"]
IMMUNE = ("B", "T", "plasma", "B_plasma", "myeloid", "macrophage", "neutrophil", "lymphocyte", "microglia")
N_SPLIT, N_REP, N_PERM = 20, 200, 1000
FOLDS = (2 ** 0.5, 2.0, 2 ** 1.5)  # peak-to-trough; log2 amplitude = log2(fold) / 2
SD_AMPS = (0.1, 0.2, 0.3, 0.5)
HOURS = 12 / np.pi


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def centred(v, stratum):
    v = pd.Series(v)
    return (v - v.groupby(np.asarray(stratum)).transform("mean")).to_numpy()


def load(name, tissue, wf):
    pb, donors = data.load(name)
    genes = [g for g in wf.genes if g in pb.columns]
    pb = pb[META + genes].copy()
    anc, rule, _ = A.resolve(sorted(pb.compartment.unique()), tissue=tissue)
    return dict(pb=pb, donors=donors, genes=genes, anchors=list(anc), rule=rule,
                stratum=pb.groupby("donor").stratum.first())


def host_z(pb, anchors, wf, genes):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    try:
        h = cs.Dataset(pb[META + list(genes)], anchors=anchors, waveform=wf.subset(list(genes)), mixed_strata=True).host()
        return pd.Series((h.x + 1j * h.y).to_numpy(), index=h.index.astype(str))
    except Exception:  # noqa: BLE001  (a half that cannot be fitted gives no value for this split)
        return pd.Series(dtype=complex)


def phase_sd_h(rel):
    return HOURS * np.sqrt((1 - rel) / (2 * rel))


def r1_r3(cohorts, wf, jobs):
    tasks = [(c, None, "full", co["genes"]) for c, co in cohorts.items()]
    for c, co in cohorts.items():
        w = wf.subset(co["genes"])
        for j, (ga, gb) in enumerate(deviation.split_genes(w, N_SPLIT, np.random.default_rng([480, sum(map(ord, c))]))):
            tasks += [(c, j, "A", list(ga)), (c, j, "B", list(gb))]
    res = Parallel(n_jobs=jobs)(delayed(host_z)(cohorts[c]["pb"], cohorts[c]["anchors"], wf, g) for c, _, _, g in tasks)
    got = {(c, j, s): r for (c, j, s, _), r in zip(tasks, res)}
    splits, r3 = [], []
    for c, co in cohorts.items():
        st = co["stratum"]
        full = got[(c, None, "full")]
        co["z"] = pd.Series(centred(full.to_numpy(), st.reindex(full.index)), index=full.index)
        for j in range(N_SPLIT):
            a, b = got[(c, j, "A")], got[(c, j, "B")]
            ids = a.index.intersection(b.index)
            if len(ids) < 10:
                continue
            s = st.reindex(ids)
            za, zb = centred(a.reindex(ids).to_numpy(), s), centred(b.reindex(ids).to_numpy(), s)
            rho = float(abs(np.sum(za * np.conj(zb))) / np.sqrt(np.sum(abs(za) ** 2) * np.sum(abs(zb) ** 2)))
            rr = float(spearmanr(abs(za), abs(zb)).statistic)
            splits.append(dict(cohort=c, split=j, donors=len(ids), rho_half=rho, radius_rho_half=rr))
        z = co["z"].to_numpy()
        ph, lr = np.angle(z), np.log(np.abs(z) + 1e-12)
        X = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph), np.cos(2 * ph), np.sin(2 * ph)])
        resid = lr - X @ np.linalg.lstsq(X, lr, rcond=None)[0]
        ev = np.linalg.eigvalsh(np.cov(np.column_stack([z.real, z.imag]).T))
        raw = full.to_numpy()
        R = abs(np.mean(np.exp(1j * np.angle(raw))))
        r3.append(dict(cohort=c, donors=len(z), anchors=", ".join(a.split(":")[-1] for a in co["anchors"]),
                       anchor_rule=co["rule"], phase_r2_of_log_radius=float(1 - resid.var() / lr.var()),
                       anisotropy=float(ev[0] / ev[1]), raw_phase_circ_sd_h=float(np.sqrt(-2 * np.log(R)) * HOURS),
                       raw_phase_mean_resultant=float(R)))
    S = pd.DataFrame(splits)
    S.to_csv(OUT / "r1_splits.csv", index=False)
    R1 = S.groupby("cohort").agg(donors=("donors", "max"), splits=("split", "size"), rho_half=("rho_half", "median"),
                                 rho_q10=("rho_half", lambda x: x.quantile(.1)),
                                 radius_rho_half=("radius_rho_half", "median")).reset_index()
    R1["rel_full"] = 2 * R1.rho_half / (1 + R1.rho_half)
    R1["phase_sd_h"] = phase_sd_h(R1.rel_full)
    R1.to_csv(OUT / "r1.csv", index=False)
    R3 = pd.DataFrame(r3).merge(R1[["cohort", "radius_rho_half"]], on="cohort")
    R3["radius_rel_full"] = 2 * R3.radius_rho_half / (1 + R3.radius_rho_half)
    R3["amplitude_readable"] = (R3.radius_rel_full >= 0.5) & (R3.phase_r2_of_log_radius < 0.1)
    R3.to_csv(OUT / "r3.csv", index=False)
    return R1, R3


def r2(co):
    """TAURUS: biopsies of one endoscopy share the hour; their host phases should agree up to the estimation error."""
    d = co["donors"].copy()
    d.index = d.index.astype(str)
    d["endoscopy"] = d.patient.astype(str) + "@" + d.timepoint.astype(str)
    rows = []
    for lab, z in (("site-centred", co["z"]), ("raw", None)):
        zz = z if z is not None else co["zraw"]
        diffs = []
        for _, g in d.loc[d.index.intersection(zz.index)].groupby("endoscopy"):
            ph = np.angle(zz.reindex(g.index).to_numpy())
            for i in range(len(ph)):
                for k in range(i + 1, len(ph)):
                    diffs.append(np.angle(np.exp(1j * (ph[i] - ph[k]))))
        diffs = np.asarray(diffs)
        R = abs(np.mean(np.exp(1j * diffs)))
        rows.append(dict(host=lab, pairs=len(diffs), endoscopies=int(d.endoscopy.nunique()),
                         median_abs_diff_h=float(np.median(abs(diffs)) * HOURS),
                         phase_sd_h=float(np.sqrt(-2 * np.log(R)) * HOURS / np.sqrt(2))))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "r2.csv", index=False)
    return T


def shares(co):
    n = co["pb"].pivot_table(index="donor", columns="compartment", values="n_cells", aggfunc="sum", fill_value=0)
    n.index = n.index.astype(str)
    tot = n.sum(1)
    keep = [c for c in n.columns if c.split(":")[-1] in IMMUNE]
    return np.log2((n[keep] + 0.5).div(tot + 1, axis=0))


def power(y, z, strat, sd_rad, amp, rng, perms):
    """Fraction of N_REP replicates with permutation p < 0.05: rhythm amp cos(phi_true - phi0) on y (permuted first)."""
    hits = []
    n = len(y)
    for _ in range(N_REP):
        phi0 = rng.uniform(0, 2 * np.pi)
        phit = np.angle(z) + (rng.normal(0, sd_rad, n) if sd_rad > 0 else 0.0)
        v = centred(y[rng.permutation(n)] + amp * np.cos(phit - phi0), strat)
        den = np.sqrt(np.sum(v ** 2) * np.sum(abs(z) ** 2))
        obs = abs(np.sum(v * np.conj(z))) / den
        nul = np.abs((v[perms] * np.conj(z)[None, :]).sum(1)) / den
        hits.append((np.sum(nul >= obs) + 1) / (N_PERM + 1) < 0.05)
    return float(np.mean(hits))


def within_strata_perms(strat, rng):
    strat = np.asarray(strat)
    P = np.tile(np.arange(len(strat)), (N_PERM, 1))
    for s in np.unique(strat):
        i = np.flatnonzero(strat == s)
        for r in range(N_PERM):
            P[r, i] = rng.permutation(i)
    return P


def s1(cohorts, R1):
    rows = []
    for c, co in cohorts.items():
        sd = float(R1.set_index("cohort").phase_sd_h.get(c, np.nan)) / HOURS
        z = co["z"]
        sh = shares(co).reindex(z.index).dropna()
        strat = co["stratum"].reindex(sh.index)
        refs = [("ceiling", 0.0), ("measured error", sd)]
        if c == "taurus":  # biopsies of one endoscopy share the hour: one unit per endoscopy (site-centred means)
            d = co["donors"].copy()
            d.index = d.index.astype(str)
            e = (d.patient.astype(str) + "@" + d.timepoint.astype(str)).reindex(sh.index)
            sh = sh.apply(lambda v: pd.Series(centred(v.to_numpy(), strat), index=v.index)).groupby(e).mean()
            z = z.reindex(e.index).groupby(e).mean()
            strat = pd.Series("all", index=sh.index)
            refs.append(("endoscopy error (R2)", float(co["r2_sd_h"]) / HOURS))
        z = z.reindex(sh.index).to_numpy()
        strat = strat.to_numpy()
        rng = np.random.default_rng([480, 1, sum(map(ord, c))])
        perms = within_strata_perms(strat, rng)
        units = [(col, sh[col].to_numpy(), [(f, np.log2(f) / 2) for f in FOLDS], "fold") for col in sh.columns]
        units.append(("program (Gaussian)", rng.normal(size=len(z)), [(a, a) for a in SD_AMPS], "sd"))
        for col, y, amps, unit in units:
            for ref, s in refs:
                for lab, a in amps:
                    if not np.isfinite(s):
                        continue
                    p = power(y, z, strat, s, a, np.random.default_rng([480, 2, sum(map(ord, c + col + ref)), int(lab * 1000)]),
                              perms)
                    rows.append(dict(cohort=c, readout=col, unit=unit, size=lab, reference=ref, donors=len(z),
                                     share_sd_log2=float(np.std(centred(y, strat))) if unit == "fold" else np.nan,
                                     power=p, reps=N_REP))
            log(c, col, "done")
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "s1.csv", index=False)
    return T


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    wf = cs.gtex()
    cohorts = {}
    for c, (name, tissue) in COHORTS.items():
        cohorts[c] = load(name, tissue, wf)
        log(c, "loaded", cohorts[c]["pb"].donor.nunique(), "units; anchors", cohorts[c]["anchors"], cohorts[c]["rule"])
    R1, R3 = r1_r3(cohorts, wf, args.jobs)
    pd.set_option("display.width", 250)
    log("R1\n" + R1.round(3).to_string(index=False))
    log("R3\n" + R3.round(3).to_string(index=False))
    t = cohorts["taurus"]
    t["zraw"] = host_z(t["pb"], t["anchors"], wf, t["genes"])
    T2 = r2(t)
    t["r2_sd_h"] = float(T2.set_index("host").phase_sd_h["site-centred"])
    log("R2\n" + T2.round(3).to_string(index=False))
    T = s1(cohorts, R1)
    log("S1\n" + T.round(3).to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
