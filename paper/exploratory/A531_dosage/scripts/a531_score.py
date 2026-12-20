"""A531 scoring (registered in paper/docs/registered_experiments.md, "A531"): does clock-network dosage move cell lines along the
clock-shaped axis, in the direction set by which arm is changed?

Definitions are those of the power note (`a531_power.py`: same data loading, readout, residualisation, centring, arm-matched companion
dosage sets drawn with the same seed).  Settings: 10,000 permutations of the exposure rows within lineage, 200 companion sets (3 genes
for the activator, 5 for the repressor, each on its clock gene's chromosome arm), seed 531.

Model: R ~ activator + repressor + genome-wide dosage, lineage intercepts (centring within lineage).
  H531.1  activator coefficient > 0, one-sided permutation p < 0.05, above the companion q95.
  H531.2  repressor coefficient < 0, one-sided permutation p < 0.05, below the companion q05.
  H531.3  (descriptive) lines without a lesion: share of the A529 axis score explained by the two dosages, 10-fold cross-validated
          within lineage, beside the companion sets.  Axis score = projection of the amplitude-weighted 14-gene plane state
          (cos, sin of the GTEx acrophases) on the axis at -42 deg, states centred within lineage x library type.
          cv_r2_vs_lineage = 1 - SSE(lineage + dosages) / SSE(lineage only), same folds (lineage means refitted in each training fold).
Lesion-class means are not reported (data note).

--check: the readout rows (all 14 genes jointly, so R and the axis score) are permuted within lineage before anything else.

    python paper/exploratory/A531_dosage/scripts/a531_score.py [--check]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(EXP / "A401_cancer_timekeeping" / "scripts"))
sys.path.insert(0, str(HERE.parents[4]))
import a531_power as P  # noqa: E402
import a441 as A  # noqa: E402

SEED, N_PERM, N_SET, AXIS_DEG, K_FOLD = 531, 10_000, 200, -42.0, 10
log = P.log


def load_data(genes):
    """As P.load_data, with the readout and plane genes (same lines, same order)."""
    ex = pd.read_csv(P.EXPO).set_index("ModelID")
    rows = []
    for f in sorted(P.UNITS.glob("*.parquet")):
        G = pd.read_parquet(f, columns=["donor", "stratum", "depth"] + list(genes))
        rows.append(G[G.donor.isin(ex.index)])
    G = pd.concat(rows)
    G = G.set_index("donor").loc[ex.index.intersection(G.donor)]
    return G, ex.loc[G.index]


def residual_log_fractions(G, ex, genes):
    """Log fractions of `genes` centred within lineage x library type (as P.readout), unstandardised (n, g)."""
    fac = pd.factorize(ex.OncotreeLineage.astype(str) + "|" + G.stratum.astype(str))[0]
    y = np.log((G[list(genes)].to_numpy(float) + 0.5) / G.depth.to_numpy(float)[:, None])
    for k in range(fac.max() + 1):
        y[fac == k] -= y[fac == k].mean(0)
    return y


def readout_and_axis(Y14, genes, w):
    """R (mean z of the five readout genes) and the axis score from residualised 14-gene log fractions."""
    cols = [list(genes).index(g) for g in P.READOUT]
    Z = Y14[:, cols] / Y14[:, cols].std(0)
    R = Z.mean(1)
    amp, psi = np.asarray(w.amp, float), np.asarray(w.psi, float)
    plane = np.column_stack([Y14 @ (amp * np.cos(psi)), Y14 @ (amp * np.sin(psi))])
    th = np.radians(AXIS_DEG)
    return R, plane @ np.array([np.cos(th), np.sin(th)])


def cv_r2(y, X, codes, folds):
    """10-fold CV within lineage: y ~ lineage intercept + X.  Returns 1 - SSE / SSE(lineage-only model)."""
    sse = sse0 = 0.0
    for f in range(K_FOLD):
        te, tr = folds == f, folds != f
        gm_y, gm_x = y[tr].mean(), X[tr].mean(0)
        my, mx = {}, {}
        for c in np.unique(codes[tr]):
            s = tr & (codes == c)
            my[c], mx[c] = y[s].mean(), X[s].mean(0)
        ytr = y[tr] - np.array([my[c] for c in codes[tr]])
        Xtr = X[tr] - np.stack([mx[c] for c in codes[tr]])
        beta = np.linalg.lstsq(Xtr, ytr, rcond=None)[0]
        m0 = np.array([my.get(c, gm_y) for c in codes[te]])
        xm = np.stack([mx.get(c, gm_x) for c in codes[te]])
        pred = m0 + (X[te] - xm) @ beta
        sse += np.sum((y[te] - pred) ** 2); sse0 += np.sum((y[te] - m0) ** 2)
    return 1 - sse / sse0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    out = EXP / "A531_dosage" / "output" / ("score_check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    W = A.BASE
    G, ex = load_data(W.genes)
    n = len(G)
    lin = ex.OncotreeLineage.astype(str).to_numpy()
    codes, groups = P.lineage_groups(lin)
    base = np.argsort(codes, kind="stable")
    Y14 = residual_log_fractions(G, ex, W.genes)
    if args.check:                                           # scramble BEFORE anything else
        Y14 = Y14[P.perm_within(codes, base, np.random.default_rng([SEED, 9]))]
        log("CHECK: readout rows permuted within lineage")
    R, axis = readout_and_axis(Y14, W.genes, W)
    if not args.check:
        assert np.allclose(R, P.readout(*P.load_data())), "readout differs from the power script"
    log(f"lines {n}; lineages {len(groups)}")

    rng = np.random.default_rng([SEED, 0])
    comp, arms = P.companion_dosage(ex, rng)                 # same draw as the power note
    E = ex[["act_dosage", "rep_dosage", "genome_dosage"]].to_numpy(float)
    Xc = P.center(E, groups)
    yc = P.center(R[:, None], groups)[:, 0]
    b = P.pinv_rows(Xc) @ yc
    idx = P.perm_within(codes, base, np.random.default_rng([SEED, 1]), N_PERM)
    bp = P.pinv_rows(Xc[idx]) @ yc                           # (P, 2)
    Dc = np.stack([P.center(np.column_stack([comp["act"][:, c], comp["rep"][:, c], E[:, 2]]), groups) for c in range(N_SET)])
    bc = P.pinv_rows(Dc) @ yc                                # (S, 2)
    # genome-wide coefficient (third column): full fit and permutation of the genome column
    beta_full = np.linalg.lstsq(Xc, yc, rcond=None)[0]
    Pg = np.linalg.solve(np.einsum("sni,snj->sij", Xc[idx], Xc[idx]), np.swapaxes(Xc[idx], 1, 2))[:, 2, :] @ yc
    p_act = (1 + np.sum(bp[:, 0] >= b[0])) / (1 + N_PERM)
    p_rep = (1 + np.sum(bp[:, 1] <= b[1])) / (1 + N_PERM)
    p_gen = (1 + np.sum(np.abs(Pg) >= abs(beta_full[2]))) / (1 + N_PERM)
    q95, q05 = np.quantile(bc[:, 0], .95), np.quantile(bc[:, 1], .05)
    h1 = bool(b[0] > 0 and p_act < .05 and b[0] > q95)
    h2 = bool(b[1] < 0 and p_rep < .05 and b[1] < q05)
    sdR = float(R.std())
    log(f"act {b[0]:.4f} p {p_act:.4f} q95 {q95:.4f} -> {h1}; rep {b[1]:.4f} p {p_rep:.4f} q05 {q05:.4f} -> {h2}; genome {beta_full[2]:.3f}")

    coef = pd.DataFrame([
        dict(term="activator_dosage", coef=b[0], coef_per_SD_dosage_in_SD_R=b[0] * E[:, 0].std() / sdR, perm_p_one_sided=p_act,
             perm_side=">=0", companion_q05=np.quantile(bc[:, 0], .05), companion_q50=np.median(bc[:, 0]), companion_q95=q95,
             companion_frac_ge_real=float(np.mean(bc[:, 0] >= b[0]))),
        dict(term="repressor_dosage", coef=b[1], coef_per_SD_dosage_in_SD_R=b[1] * E[:, 1].std() / sdR, perm_p_one_sided=p_rep,
             perm_side="<=0", companion_q05=q05, companion_q50=np.median(bc[:, 1]), companion_q95=np.quantile(bc[:, 1], .95),
             companion_frac_ge_real=float(np.mean(bc[:, 1] <= b[1]))),
        dict(term="genome_wide_dosage", coef=beta_full[2], coef_per_SD_dosage_in_SD_R=beta_full[2] * E[:, 2].std() / sdR,
             perm_p_one_sided=p_gen, perm_side="two-sided |coef|")])
    coef["n_lines"] = n; coef["n_perm"] = N_PERM; coef["SD_R"] = sdR
    coef.to_csv(out / "coefficients.csv", index=False)
    pd.DataFrame(dict(set=range(N_SET), b_act=bc[:, 0], b_rep=bc[:, 1])).to_csv(out / "companions.csv", index=False)
    tests = pd.DataFrame([
        dict(test="H531.1", coef=b[0], perm_p=p_act, companion_threshold=q95, pass_=h1, n_lines=n),
        dict(test="H531.2", coef=b[1], perm_p=p_rep, companion_threshold=q05, pass_=h2, n_lines=n)])
    tests.to_csv(out / "tests.csv", index=False)

    # H531.3: lines without a lesion
    nl = ~(ex.act_loss.astype(bool) | ex.rep_loss.astype(bool)).to_numpy()
    folds = np.empty(n, int)
    rf = np.random.default_rng([SEED, 3])
    for g in groups:
        folds[g] = rf.permutation(len(g)) % K_FOLD
    s = np.flatnonzero(nl)
    Xd = E[s][:, :2]
    r_real = cv_r2(axis[s], Xd, codes[s], folds[s])
    r_comp = np.array([cv_r2(axis[s], np.column_stack([comp["act"][s, c], comp["rep"][s, c]]), codes[s], folds[s]) for c in range(N_SET)])
    # axis score residualised to lineage means, for the share in terms of total variance
    ctr = P.center(axis[s, None], P.lineage_groups(lin[s])[1])[:, 0]
    h3 = pd.DataFrame([dict(n_lines_no_lesion=len(s), n_lesion_excluded=int((~nl).sum()), axis_deg=AXIS_DEG, axis_score_SD_within_lineage=float(ctr.std()),
                            cv_r2_real=r_real, companion_q05=np.quantile(r_comp, .05), companion_q50=np.median(r_comp),
                            companion_q95=np.quantile(r_comp, .95), frac_companions_ge_real=float(np.mean(r_comp >= r_real)))])
    h3.to_csv(out / "h531_3.csv", index=False)
    pd.DataFrame(dict(set=range(N_SET), cv_r2=r_comp)).to_csv(out / "h531_3_companions.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("tests\n" + tests.to_string(index=False) + "\ncoefficients\n" + coef.round(4).to_string(index=False) + "\nH531.3\n" + h3.T.to_string())
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
