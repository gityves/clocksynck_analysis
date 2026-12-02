"""A456 (registered 2026-12-02): is the brain-death rearrangement of the organ order (A317) a clock change, or a shared
non-clock displacement ("line") of the clock state that masks an unchanged order?

Stage `line` (implemented here; no group label, no pair phase):
  line score  out-of-plane residual e = y_c - X_c beta of every donor x tissue row (14 genes, GTEx waveform, the A109
              tissue projector), centred within tissue over all donors of the tissue; donor residual = mean over the
              donor's tissues (>= 4); s = score on the first principal component of the Hardy 0 donor residuals (both
              cohorts); fast deaths scored on the same component; displacement u = s - median s over fast deaths.
  V1  share of the excess anisotropy of the Hardy 0 host states (A317 tissues, posterior means) removed by regressing
      them on s: 1 - (l_max - l_min)_resid / (l_max - l_min)_raw >= 0.5.
  V2  fast deaths: R^2 of s on cos / sin of the hour of death below the 95th percentile of 1000 hour permutations.
  V3  descriptive: partial R^2 of s in Hardy 0 donors on log ventilation time, ischaemic time, median RIN, age, sex,
      documented sepsis, long-term steroids and cohort. Deviation: the registered cause-of-death category (DTHCAT) is
      empty in this phenotype table (as DTHCLS, DTHTYP) and is left out.
  Stop: V1 or V2 fails -> H456 not scored.
Stages `power`, `check`, `score`: not yet implemented (after stage `line` passes).
Aggregates only (GTEx controlled access): per-donor scores stay in memory.

    python score_a456.py --stage line
Outputs (`../output/`): line_validity.csv, line_covariates.csv, line_loadings.csv.
"""
import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(EXP / "A109_coupling_nulls" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import _helpers as H  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gtex  # noqa: E402
from common.paths import GTEX_PHENOTYPES  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_PERM, MIN_TISSUES = 456, 1000, 4
W = 2 * np.pi / 24


def residuals(T) -> tuple[np.ndarray, np.ndarray]:
    """Donor mean out-of-plane residual (donors x 14) and the number of tissues per donor."""
    wf = H.WF
    G = len(wf.genes)
    Pc = np.eye(G) - 1.0 / G
    Xc = Pc @ wf.X
    acc, cnt = np.zeros((len(T.donors), G)), np.zeros(len(T.donors))
    for t in H.BODY:
        x = T.rows[t]
        L = H.P.projector(x[list(wf.genes)], wf, counts=True)
        y = H.P.log_expr(x[list(wf.genes)], x.depth.to_numpy(float)).to_numpy(float)
        yc = y @ Pc
        e = yc - (yc @ L.T) @ Xc.T
        e -= e.mean(0)
        r = T.R[t]
        m = r >= 0
        acc[m] += e[r[m]]
        cnt[m] += 1
    return acc / np.maximum(cnt, 1)[:, None], cnt


def host_states(T, donors) -> pd.DataFrame:
    rows = []
    for t in H.BODY:
        x, r = T.rows[t], T.R[t]
        m = np.flatnonzero(r[donors] >= 0)
        d = x.iloc[r[donors][m]].copy()
        d.insert(0, "compartment", t)
        d.insert(0, "donor", T.donors[donors][m])
        rows.append(d)
    pb = pd.concat(rows, ignore_index=True)
    ds = cs.Dataset(pb, anchors=list(H.BODY), name="hardy0")
    return ds.fit(n_boot=0, gate=False, targets=[H.BODY[0]]).host


def excess(f) -> float:
    w = np.linalg.eigvalsh(np.cov((f - f.mean(0)).T))
    return float(w[1] - w[0]), float(w[0] / w[1])


def r2(D, y) -> float:
    b = np.linalg.lstsq(D, y, rcond=None)[0]
    return float(1 - ((y - D @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum())


def median_rin(donors) -> pd.Series:
    f = GTEX_PHENOTYPES / "phs000424.v8.pht002743.v8.p2.c1.GTEx_Sample_Attributes.GRU.txt"
    d = pd.read_csv(f, sep="\t", comment="#", usecols=["SAMPID", "SMTSD", "SMRIN"], low_memory=False)
    d = d[d.SMTSD.isin(H.BODY)].dropna(subset=["SMRIN"])
    d["donor"] = d.SAMPID.str.split("-").str[:2].str.join("-")
    return d.groupby("donor").SMRIN.median().reindex(donors)


def stage_line():
    t0 = time.time()
    T = H.Tissues(0, 0)
    print(f"tissues loaded ({time.time() - t0:.0f}s): {len(T.donors)} donors", flush=True)
    E, n_t = residuals(T)
    h0 = np.flatnonzero((T.group == "vent") & (n_t >= MIN_TISSUES))
    fast = np.flatnonzero((T.group == "fast") & (n_t >= MIN_TISSUES))
    mu = E[h0].mean(0)
    _, sv, Vt = np.linalg.svd(E[h0] - mu, full_matrices=False)
    v = Vt[0] * np.sign(Vt[0][np.argmax(np.abs(Vt[0]))])
    share_pc1 = float(sv[0] ** 2 / (sv ** 2).sum())
    s_h0, s_fast = (E[h0] - mu) @ v, (E[fast] - mu) @ v
    u_h0 = s_h0 - np.median(s_fast)
    pd.DataFrame(dict(gene=list(H.WF.genes), loading=v)).to_csv(OUT / "line_loadings.csv", index=False)

    # V1: the score is the line
    host = host_states(T, h0)
    ids = pd.Index(T.donors[h0])
    keep = ids.isin(host.index)
    f = host.loc[ids[keep], ["x", "y"]].to_numpy(float)
    s = s_h0[keep] - s_h0[keep].mean()
    fc = f - f.mean(0)
    fr = fc - np.outer(s, np.linalg.lstsq(s[:, None], fc, rcond=None)[0][0])
    ex_raw, ratio_raw = excess(fc)
    ex_res, ratio_res = excess(fr)
    v1 = 1 - ex_res / ex_raw
    r2_host = 1 - (fr ** 2).sum() / (fc ** 2).sum()

    # V2: the score is not clock (fast deaths)
    tt = W * T.tod[fast]
    D = np.c_[np.ones(len(fast)), np.cos(tt), np.sin(tt)]
    rng = np.random.default_rng(SEED)
    v2 = r2(D, s_fast)
    null = np.array([r2(D[rng.permutation(len(fast))], s_fast) for _ in range(N_PERM)])
    q95 = float(np.quantile(null, 0.95))

    val = pd.DataFrame([dict(
        n_hardy0=len(h0), n_fast=len(fast), n_hardy0_host=int(keep.sum()), pc1_share=share_pc1,
        host_minor_major_raw=ratio_raw, host_minor_major_resid=ratio_res, V1_excess_removed=v1, V1_pass=v1 >= 0.5,
        host_r2_on_s=r2_host, V2_r2_fast=v2, V2_perm_q95=q95, V2_pass=v2 < q95,
        u_fast_sd=float(np.std(s_fast)), u_hardy0_sd=float(np.std(s_h0)), u_hardy0_median=float(np.median(u_h0)))])
    val.to_csv(OUT / "line_validity.csv", index=False)
    print(val.T.round(3).to_string(header=False), flush=True)

    # V3: what the line is (descriptive)
    ph = gtex.phenotypes(["COHORT", "SEX", "AGE", "TRISCHD", "DTHVNTD", "DTHVNTDU", "MHSEPSIS", "MHSTRDLT"])
    ph = ph.reindex(T.donors[h0])
    vent_h = np.where(ph.DTHVNTDU.astype(str).str.lower().str.startswith("hour"), ph.DTHVNTD, np.nan)
    cov = pd.DataFrame(dict(
        log_vent_h=np.log1p(pd.to_numeric(vent_h, errors="coerce")), ischaemic_min=pd.to_numeric(ph.TRISCHD, errors="coerce"),
        rin=median_rin(T.donors[h0]).to_numpy(), age=pd.to_numeric(ph.AGE, errors="coerce"),
        sex=(ph.SEX.astype(str) == "2").astype(float), sepsis=pd.to_numeric(ph.MHSEPSIS, errors="coerce"),
        steroids=pd.to_numeric(ph.MHSTRDLT, errors="coerce"),
        organ_donor=(ph.COHORT.astype(str) == "Organ Donor (OPO)").astype(float)), index=ph.index)
    for c in ("sepsis", "steroids"):
        cov.loc[~cov[c].isin([0, 1]), c] = np.nan
    cc = cov.assign(s=s_h0).dropna()
    Dfull = np.c_[np.ones(len(cc)), (cc.drop(columns="s") - cc.drop(columns="s").mean()).to_numpy(float)]
    full = r2(Dfull, cc.s.to_numpy())
    rows = [dict(covariate="all", n=len(cc), r2=full, partial_r2=np.nan, univariate_r2=np.nan)]
    for j, c in enumerate(cov.columns):
        red = r2(np.delete(Dfull, j + 1, axis=1), cc.s.to_numpy())
        uni = r2(np.c_[np.ones(len(cc)), cc[c].to_numpy(float)], cc.s.to_numpy())
        rows.append(dict(covariate=c, n=len(cc), r2=np.nan, partial_r2=full - red, univariate_r2=uni,
                         sign=float(np.sign(np.corrcoef(cc[c], cc.s)[0, 1]))))
    cv = pd.DataFrame(rows)
    cv.to_csv(OUT / "line_covariates.csv", index=False)
    print(cv.round(3).to_string(index=False))
    print(f"done ({time.time() - t0:.0f}s)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["line", "power", "check", "score"], required=True)
    a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    if a.stage != "line":
        raise SystemExit("only stage 'line' is implemented; the next stages wait for its verdict (V1, V2)")
    stage_line()


if __name__ == "__main__":
    main()
