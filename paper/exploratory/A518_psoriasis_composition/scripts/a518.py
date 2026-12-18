"""A518: is the psoriatic delay a shift of the same cells or a mixture shift? Registered in
docs/registered_experiments.md (A518).

A347 psoriasis (9 gated series, 465 pairs), A347 states, weights and swap stream (imported from `a347`).
Route (i): states of both arms regressed per series on a condition intercept plus composition covariates (marker-panel
score PCs, primary; all panel scores, s1); the residual states enter the A347 pooled offset, its swap null and its
gene-set calibration (matched and responsive families, the same adjustment applied to every set's states).
Route (ii): within series, patients split at the median of the lesional-minus-non-lesional infiltrate score (T cell +
myeloid panels); D = pooled offset (high) - pooled offset (low); null: high / low labels permuted within series.

    python a518.py --stage power   swap-null SD of the adjusted offset, label-null SD of D (no observed value) -> power.csv
    python a518.py --stage score   adjusted offsets, families, D                                            -> score/
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
sys.path.insert(0, str(HERE.parents[1] / "A347_inflamed_skin" / "scripts"))
import a347 as A  # noqa: E402
from clocksync import paired as P  # noqa: E402
from clocksync import stats as S  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

PANELS = {
    "psoriatic_kc": ["KRT16", "KRT6A", "KRT17", "S100A7", "DEFB4A", "SERPINB4"],
    "differentiated_kc": ["KRT1", "KRT10", "LOR", "FLG", "LCE2B"],
    "basal_kc": ["KRT5", "KRT14", "KRT15"],
    "t_cell": ["CD3E", "CD3D", "CD2", "CD247"],
    "myeloid": ["CD14", "CD68", "LYZ", "CD163", "C1QA"],
    "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "proliferation": ["MKI67", "TOP2A", "CCNB1", "CDK1"],
}
N_PC, N_LABEL, SEED = 3, 2000, 518
DIS = "psoriasis"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def scores(case: pd.DataFrame, ref: pd.DataFrame, counts: bool) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Panel scores per sample (rows of case, then ref): mean of within-series z-scored log expression of the markers
    present (>= 2 per panel)."""
    x = pd.concat([case, ref], keys=["les", "non"])
    out = {}
    for name, genes in PANELS.items():
        g = [m for m in genes if m in x.columns and x[m].notna().all()]
        if len(g) < 2:
            continue
        v = x[g].to_numpy(float)
        v = np.log2(v / x.depth.to_numpy(float)[:, None] * 1e6 + 1) if counts else v
        z = (v - v.mean(0)) / np.where(v.std(0) > 0, v.std(0), 1)
        out[name] = z.mean(1)
    s = pd.DataFrame(out, index=x.index)
    return s.loc["les"], s.loc["non"]


def covariates(sc_les, sc_non, kind):
    """Composition covariates of both arms (2n rows: lesional then non-lesional)."""
    m = np.vstack([sc_les.to_numpy(float), sc_non.to_numpy(float)])
    if kind == "s1":
        return m
    mc = m - m.mean(0)
    u, s, _ = np.linalg.svd(mc, full_matrices=False)
    return u[:, :N_PC] * s[:N_PC]


def adjust(pr, Z):
    """Residual complex states: (a, b) of n patients regressed jointly on condition intercepts + Z (2n x k)."""
    a, va, b, vb = pr
    n = len(a)
    y = np.r_[a, b]
    X = np.column_stack([np.r_[np.ones(n), np.zeros(n)], np.r_[np.zeros(n), np.ones(n)], Z])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    r = y - Z @ beta[2:]
    ra, rb = r[:n], r[n:]
    return ra - ra.mean(), va, rb - rb.mean(), vb


def load():
    b = A.builder()
    data = A.pairs_all(DIS, b)
    comp = {k: scores(*v) for k, v in data.items()}
    return b, data, comp


def infiltrate(comp):
    out = {}
    for k, (les, non) in comp.items():
        cols = [c for c in ("t_cell", "myeloid") if c in les.columns]
        out[k] = (les[cols].mean(1) - non[cols].mean(1)).to_numpy(float)
    return out


def label_draws(sizes, n):
    """Series -> (n + 1, persons) bool 'high' labels: row 0 the median split of the observed scores is set later."""
    rng = np.random.default_rng([SEED, 2])
    return {k: np.array([rng.permutation(m) < m // 2 for _ in range(n)]) for k, m in sizes.items()}


def pooled(pairs, w, idx=None):
    z = 0
    for k, (a, va, b, vb) in pairs.items():
        i = slice(None) if idx is None else idx[k]
        z = z + w[k] * A.ccorr_draws(a[i], va[i], b[i], vb[i], np.zeros((1, int(np.size(a[i]))), bool))[0]
    return float(np.angle(z) * P.HOURS)


def dose(pr, w, hi_obs, draws):
    """D = offset(high) - offset(low) observed, and under the label draws."""
    def one(hi):
        return A.wrap(pooled(pr, w, hi) - pooled(pr, w, {k: ~v for k, v in hi.items()}))
    obs = one(hi_obs)
    n = len(next(iter(draws.values())))
    null = np.array([one({k: draws[k][j] for k in pr}) for j in range(n)])
    return obs, null


def power():
    t0 = time.time()
    _, data, comp = load()
    sizes = {k: len(v[0]) for k, v in data.items()}
    F = A.swap_matrix(0, sizes, A.N_SWAP)
    _, w14 = A.gated(DIS)
    draws = label_draws(sizes, N_LABEL)
    rows = []
    for ro, wf in A.READOUTS.items():
        pr = {k: A.complex_pairs(*data[k], wf) for k in data}
        w = {k: w14[k] for k in data}  # power stage: the stored A53 weights (as A347's power stage)
        for kind in ("primary", "s1"):
            pa = {k: adjust(pr[k], covariates(*comp[k], kind)) for k in data}
            null = A.offsets(pa, w, F)
            rows.append(dict(readout=ro, test="H518.1 adjusted offset", covariates=kind, null_sd_h=A.sd0(null)))
        # label null of D: only the permuted labels (the observed split is not formed here)
        null = np.array([A.wrap(pooled(pr, w, {k: draws[k][j] for k in pr}) -
                                pooled(pr, w, {k: ~draws[k][j] for k in pr})) for j in range(N_LABEL)])
        rows.append(dict(readout=ro, test="H518.2 dose D", covariates="", null_sd_h=A.sd0(null)))
    p = pd.DataFrame(rows)
    p["mde_h"] = 2.49 * p.null_sd_h
    p["decidable"] = np.where(p.test.str.startswith("H518.1"), p.mde_h <= 0.479, p.mde_h <= 0.958)
    OUT.mkdir(parents=True, exist_ok=True)
    p.to_csv(OUT / "power.csv", index=False)
    print(p.round(3).to_string(index=False), f"\nruntime {time.time() - t0:.0f} s")


def score():
    if not (OUT / "power.csv").exists():
        raise SystemExit("power note first")
    t0 = time.time()
    b, data, comp = load()
    out = OUT / "score"
    out.mkdir(parents=True, exist_ok=True)
    means = b.gene_means()
    sizes = {k: len(v[0]) for k, v in data.items()}
    Ffull = A.swap_matrix(0, sizes, A.N_SWAP)
    Fcal = {k: np.vstack([np.zeros((1, sizes[k]), bool), Ffull[k][:A.N_CAL]]) for k in data}
    Fid = {k: np.zeros((1, sizes[k]), bool) for k in data}
    inf = infiltrate(comp)
    hi_obs = {k: v > np.median(v) for k, v in inf.items()}
    draws = label_draws(sizes, N_LABEL)
    rows, drows, srows = [], [], []
    for k, (les, non) in comp.items():
        srows.append(dict(series=k, n_pairs=len(les), panels=";".join(les.columns),
                          **{f"d_{c}": float((les[c] - non[c]).mean()) for c in les.columns}))
    pd.DataFrame(srows).to_csv(out / "panels.csv", index=False)
    for ro, wf in A.READOUTS.items():
        w = A.weights_of(data, wf, 0, ro, 1000)  # A347's score-stage weights (same seeds)
        pr = {k: A.complex_pairs(*data[k], wf) for k in data}
        for kind in ("none", "primary", "s1"):
            Zs = {k: covariates(*comp[k], kind) for k in data} if kind != "none" else None
            pa = pr if kind == "none" else {k: adjust(pr[k], Zs[k]) for k in data}
            o = A.offsets(pa, w, Fid)[0]
            null = A.offsets(pa, w, Ffull)
            p = S.perm_p(null, o, "less", tie=0.0)
            row = dict(readout=ro, covariates=kind, offset_h=o, p_delay=p, null_sd_h=A.sd0(null))
            if kind != "none":
                clock = A.offsets(pa, w, Fcal)
                sc = A.wsd(clock[1:])
                for f, fam in enumerate(A.FAMILIES[:2]):
                    crng = np.random.default_rng([347, 0, f])
                    per = {k: P.pseudo_waveforms(means[f"{k}|{DIS}"], A.N_SETS, crng, A.WF14, fam) for k in data}
                    M = np.empty((A.N_SETS, A.N_CAL + 1))
                    for j in range(A.N_SETS):
                        wfj = {k: (A.C.restrict(per[k][j], base=A.WF14) if ro == "core" else per[k][j]) for k in data}
                        M[j] = A.offsets({k: adjust(A.complex_pairs(*data[k], wfj[k]), Zs[k]) for k in data}, w, Fcal)
                    sj = np.array([A.wsd(m[1:]) for m in M])
                    tau2 = max(0.0, float(M[:, 0].var(ddof=1) - np.mean(sj ** 2)))
                    row[f"q_{fam}"] = float(norm.cdf((clock[0] - M[:, 0].mean()) / np.sqrt(tau2 + sc ** 2)))
                    row[f"sets_mean_{fam}_h"] = float(M[:, 0].mean())
            rows.append(row)
            log(ro, kind, f"{o:+.3f} h", f"{time.time() - t0:.0f} s")
        D, null = dose(pr, w, hi_obs, draws)
        drows.append(dict(readout=ro, D_h=D, p_D_less=float((1 + np.sum(null <= D)) / (1 + len(null))),
                          null_sd_h=A.sd0(null), offset_high_h=pooled(pr, w, hi_obs),
                          offset_low_h=pooled(pr, w, {k: ~v for k, v in hi_obs.items()})))
    R = pd.DataFrame(rows)
    R.to_csv(out / "adjusted.csv", index=False)
    Dd = pd.DataFrame(drows)
    Dd.to_csv(out / "dose.csv", index=False)
    pw = pd.read_csv(OUT / "power.csv")
    core = R[R.readout == "core"].set_index("covariates")
    un, pr_ = core.loc["none"], core.loc["primary"]
    dec1 = bool(pw[(pw.readout == "core") & (pw.covariates == "primary")].decidable.iloc[0])
    h1 = bool(pr_.p_delay < 0.05 and pr_.offset_h <= 0.5 * un.offset_h)
    spec = bool(pr_.q_matched < 0.05 and pr_.q_responsive < 0.05)
    dc = Dd.set_index("readout").loc["core"]
    dec2 = bool(pw[(pw.readout == "core") & (pw.test == "H518.2 dose D")].decidable.iloc[0])
    v = pd.DataFrame([dict(H518_1=("PASS" if h1 else "FAIL") + ("" if dec1 else " (not powered)"),
                           H518_1_clock_specific=spec, H518_2=("PASS" if dc.p_D_less < 0.05 else
                                                               "FAIL" + ("" if dec2 else " (not powered)")))])
    v.to_csv(out / "verdicts.csv", index=False)
    print(R.round(4).to_string(index=False), "\n", Dd.round(4).to_string(index=False), "\n", v.to_string(index=False),
          f"\nruntime {time.time() - t0:.0f} s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    a = ap.parse_args()
    limit_threads()
    power() if a.stage == "power" else score()


if __name__ == "__main__":
    main()
