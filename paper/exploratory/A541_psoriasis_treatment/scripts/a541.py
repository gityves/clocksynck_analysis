"""A541 (registered in `paper/docs/registered_experiments.md`): does the psoriatic delay resolve with clinical clearance,
on the core loop and beyond gene-set companions?

GSE117468 (`skin_lesional/processed_treatment`), patients with lesional and uninvolved biopsies at baseline and week 12.
Per visit: lesional against uninvolved complex states on one projector (A347 `complex_pairs`), offset o = arg ccorr
[h] (< 0: lesion late). Change C = wrap(o_baseline - o_week12) (< 0: the delay shrinks). Responders: PASI improvement
>= 75 % (A57 rule), all arms pooled. D = C(responders) - C(non-responders).

  --stage power   label-permutation SD of D (core, 14 genes), MDE_80 = 2.49 SD; group sizes. No observed value.
  --stage score   H541.1 (D, one-sided label p, companion q05), H541.2 (week-12 responder offset, bootstrap), the
                  registered sensitivities (post-only, composition, 14-minus-core, tertiles, treated vs placebo).
  --smoke         score code path with the responder labels and the visit labels shuffled (no real value).

Seeds: labels [541, 1]; bootstrap [541, 2]; companions [541, 10 + family]; composition-adjusted labels share [541, 1];
arm permutations [541, 3, series]; 14-minus-core bootstrap [541, 4].

    python a541.py --stage power
    python a541.py --stage score --go
Outputs (`../output/`): power/power.csv; score/*.csv (smoke: smoke/).
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A347_inflamed_skin/scripts"))
sys.path.insert(0, str(PAPER / "exploratory/A518_psoriasis_composition/scripts"))
sys.path.insert(0, str(PAPER / "results/figure_5/scripts/psoriasis"))
import a347 as A  # noqa: E402
import a518 as B  # noqa: E402
import _shared as H  # noqa: E402
from clocksync import paired as P  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
import a336_common as C  # noqa: E402
import bulk_tables as T  # noqa: E402

OUT = HERE.parents[1] / "output"
N_PERM, N_BOOT, N_SETS, N_ARM = 10000, 2000, 200, 2000
FAMILIES = ["matched", "responsive"]
WF14 = A.WF14
READOUTS = A.READOUTS
NONGENE = set(T.META) | {"pasi", "series", "cohort", "unit", "condition"}


# ---- data ------------------------------------------------------------------------------------------------------

def load(file, arm=None):
    """{(visit, status): rows aligned on patient} (all genes), counts flag, PASI improvement, arm labels."""
    t, counts = H.visits(file, None, all_genes=True)
    lb, lp = t[("baseline", "lesional")], t[("post", "lesional")]
    imp = (1 - lp.pasi.astype(float).to_numpy() / lb.pasi.astype(float).to_numpy()) if "pasi" in lb else None
    placebo = lb.arm.astype(str).str.contains("placebo", case=False).to_numpy()
    t = {k: v.drop(columns=[c for c in ("pasi",) if c in v.columns]) for k, v in t.items()}
    return t, counts, imp, placebo


def means_of(t, counts):
    """Mean log expression of the baseline uninvolved samples (companion matching), every non-gene column excluded."""
    return T.mean_log_expression(t[("baseline", "nonlesional")], sorted(NONGENE), counts)


def visit_pairs(t, counts, wf):
    """(baseline, post) complex pairs (a, va, b, vb), lesional a against uninvolved b."""
    out = []
    for v in ("baseline", "post"):
        case, ref = t[(v, "lesional")], t[(v, "nonlesional")]
        case, ref = case.dropna(axis=1, how="all"), ref.dropna(axis=1, how="all")
        out.append(A.complex_pairs(case, ref, counts, wf))
    return tuple(out)


# ---- statistics --------------------------------------------------------------------------------------------------

def ccorr_masked(p, M):
    """`stats.ccorr` of (a, b) over the patients selected by each row of the bool mask M (draws x patients); the states
    are recentred within the subset, as `ccorr_draws`."""
    a, va, b, vb = p
    M = M.astype(float)
    k = M.sum(1)
    ma, mb = (M @ a) / k, (M @ b) / k
    saa = M @ (abs(a) ** 2) - k * abs(ma) ** 2
    sbb = M @ (abs(b) ** 2) - k * abs(mb) ** 2
    sab = M @ (a * np.conj(b)) - k * ma * np.conj(mb)
    ea = saa / (k - 1) - (M @ va) / k
    eb = sbb / (k - 1) - (M @ vb) / k
    return sab / (k - 1) / np.sqrt(np.maximum(ea, 1e-12) * np.maximum(eb, 1e-12))


def off(p, M):
    return np.angle(ccorr_masked(p, M)) * P.HOURS


def change(pb, pp, M):
    return A.wrap(off(pb, M) - off(pp, M))


def D_stat(pb, pp, G):
    """D per row of the responder mask G (draws x patients)."""
    return A.wrap(change(pb, pp, G) - change(pb, pp, ~G))


def label_draws(g, n, seed=(541, 1)):
    rng = np.random.default_rng(list(seed))
    return np.array([rng.permutation(g) for _ in range(n)])


def all_mask(n):
    return np.ones((1, n), bool)


# ---- power -------------------------------------------------------------------------------------------------------

def power():
    t0 = time.time()
    t, counts, imp, placebo = load("GSE117468.parquet")
    g = imp >= 0.75
    L = label_draws(g, N_PERM)
    rows = []
    for ro, wf in READOUTS.items():
        pb, pp = visit_pairs(t, counts, wf)
        null = D_stat(pb, pp, L)
        sd = A.sd0(null)
        rows.append(dict(readout=ro, n_patients=len(g), n_responders=int(g.sum()), n_nonresponders=int((~g).sum()),
                         n_placebo=int(placebo.sum()), n_placebo_responders=int((g & placebo).sum()), n_perm=N_PERM,
                         null_sd_h=sd, mde_h=2.49 * sd, decidable=bool(2.49 * sd <= 1.0)))
    d = pd.DataFrame(rows)
    (OUT / "power").mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "power/power.csv", index=False)
    print(d.round(3).to_string(index=False), f"\nruntime {time.time() - t0:.0f} s")


# ---- score -------------------------------------------------------------------------------------------------------

def companions(t, counts, means, g, ro, n_sets, smoke):
    out = {}
    for f, fam in enumerate(FAMILIES):
        rng = np.random.default_rng([541, 10 + f])
        sets = P.pseudo_waveforms(means, n_sets, rng, WF14, fam)
        vals = []
        for w in sets:
            w = C.restrict(w, base=WF14) if ro == "core" else w
            pb, pp = visit_pairs(t, counts, w)
            vals.append(D_stat(pb, pp, g[None, :])[0])
        out[fam] = np.asarray(vals)
    return out


def composition_pairs(t, counts, wf):
    """A518 route (i) per visit: states regressed on panel-score PCs (both arms), residual complex pairs."""
    out = []
    for v in ("baseline", "post"):
        case, ref = t[(v, "lesional")], t[(v, "nonlesional")]
        p = A.complex_pairs(case.dropna(axis=1, how="all"), ref.dropna(axis=1, how="all"), counts, wf)
        sl, sn = B.scores(case, ref, counts)
        out.append(B.adjust(p, B.covariates(sl, sn, "pc")))
    return tuple(out)


def arm_contrast(file, ro, wf, sidx):
    t, counts, _, placebo = load(file)
    pb, pp = visit_pairs(t, counts, wf)
    G = placebo[None, :]
    obs = A.wrap(change(pb, pp, ~G) - change(pb, pp, G))[0]
    Lp = label_draws(placebo, N_ARM, (541, 3, sidx))
    null = A.wrap(change(pb, pp, ~Lp) - change(pb, pp, Lp))
    return dict(series=file.replace(".parquet", ""), readout=ro, n_treated=int((~placebo).sum()),
                n_placebo=int(placebo.sum()), change_treated_h=float(change(pb, pp, ~G)[0]),
                change_placebo_h=float(change(pb, pp, G)[0]), treated_minus_placebo_h=float(obs),
                p_lower=float((1 + np.sum(null <= obs)) / (1 + N_ARM)), n_perm=N_ARM)


def score(smoke=False):
    t0 = time.time()
    n_perm, n_boot, n_sets = (500, 100, 10) if smoke else (N_PERM, N_BOOT, N_SETS)
    out = OUT / ("smoke" if smoke else "score")
    out.mkdir(parents=True, exist_ok=True)
    t, counts, imp, placebo = load("GSE117468.parquet")
    if smoke:  # shuffle responders and swap the visits of random patients: no real value is read
        rng = np.random.default_rng(0)
        imp = rng.permutation(imp)
        f = rng.random(len(imp)) < 0.5
        for s in ("lesional", "nonlesional"):
            a, b = t[("baseline", s)].copy(), t[("post", s)].copy()
            a.iloc[f], b.iloc[f] = t[("post", s)].iloc[f].to_numpy(), t[("baseline", s)].iloc[f].to_numpy()
            t[("baseline", s)], t[("post", s)] = a, b
    g = imp >= 0.75
    n = len(g)
    means = means_of(t, counts)
    L = label_draws(g, n_perm)
    G = g[None, :]
    main_rows, comp_rows, sens = [], [], []
    boots = {}
    brng_idx = np.random.default_rng([541, 4]).integers(0, n, (n_boot, n))
    for ro, wf in READOUTS.items():
        pb, pp = visit_pairs(t, counts, wf)
        D = float(D_stat(pb, pp, G)[0])
        null = D_stat(pb, pp, L)
        p = float((1 + np.sum(null <= D)) / (1 + n_perm))
        comp = companions(t, counts, means, g, ro, n_sets, smoke)
        q05 = {f: float(np.quantile(v, 0.05)) for f, v in comp.items()}
        for f, v in comp.items():
            comp_rows.append(dict(readout=ro, family=f, n_sets=len(v), D_clock_h=D, sets_q05_h=q05[f],
                                  sets_median_h=float(np.median(v)), share_sets_below_clock=float(np.mean(v <= D))))
        # H541.2: week-12 offset of responders, patient bootstrap within responders
        rr = np.flatnonzero(g)
        brng = np.random.default_rng([541, 2, int(ro == "core")])
        Mb = np.zeros((n_boot, n))
        for j in range(n_boot):
            np.add.at(Mb[j], brng.choice(rr, rr.size), 1)
        # bootstrap with multiplicities: weighted subset means
        ob = boot_offset_weighted(pp, Mb)
        o_post = float(off(pp, G)[0])
        lo, hi = np.quantile(o_post + A.wrap(ob - o_post), [0.05, 0.95])
        h2 = "resolved" if lo > -0.479 else ("persists" if hi < 0 else "undecided")
        # shared-bootstrap D for the 14-minus-core difference
        Wb = np.zeros((n_boot, n))
        for j in range(n_boot):
            np.add.at(Wb[j], brng_idx[j], 1)
        boots[ro] = D_boot_weighted(pb, pp, Wb, g)
        main_rows.append(dict(readout=ro, n=n, n_responders=int(g.sum()), n_nonresponders=int((~g).sum()),
                              o_baseline_resp_h=float(off(pb, G)[0]), o_week12_resp_h=o_post,
                              o_baseline_nonresp_h=float(off(pb, ~G)[0]), o_week12_nonresp_h=float(off(pp, ~G)[0]),
                              C_resp_h=float(change(pb, pp, G)[0]), C_nonresp_h=float(change(pb, pp, ~G)[0]), D_h=D,
                              p_lower=p, n_perm=n_perm, null_sd_h=A.sd0(null), q05_matched=q05["matched"],
                              q05_responsive=q05["responsive"],
                              H541_1=bool(D < 0 and p < 0.05 and D < q05["matched"] and D < q05["responsive"]),
                              o_week12_resp_lo90=float(lo), o_week12_resp_hi90=float(hi), H541_2=h2))
        # sensitivities
        post_obs = A.wrap(off(pp, G) - off(pp, ~G))[0]
        post_null = A.wrap(off(pp, L) - off(pp, ~L))
        # responders resolved: their week-12 offset is closer to 0 (higher) than the non-responders' -> upper tail
        sens.append(dict(sensitivity="post_only", readout=ro, estimate_h=float(post_obs),
                         p_upper=float((1 + np.sum(post_null >= post_obs)) / (1 + n_perm))))
        cb, cp = composition_pairs(t, counts, wf)
        Dc = float(D_stat(cb, cp, G)[0])
        Dc_null = D_stat(cb, cp, L)
        sens.append(dict(sensitivity="composition_adjusted", readout=ro, estimate_h=Dc,
                         p_lower=float((1 + np.sum(Dc_null <= Dc)) / (1 + n_perm))))
        tert = np.quantile(imp, [1 / 3, 2 / 3])
        for i, m in enumerate([imp <= tert[0], (imp > tert[0]) & (imp <= tert[1]), imp > tert[1]]):
            sens.append(dict(sensitivity=f"tertile_{i + 1}_change", readout=ro, n=int(m.sum()),
                             pasi_improvement_median=float(np.median(imp[m])),
                             estimate_h=float(change(pb, pp, m[None, :])[0])))
        print(ro, "done", f"{time.time() - t0:.0f} s", flush=True)
    dd = A.wrap(boots["14"] - boots["core"])
    d_obs = A.wrap(main_rows[0]["D_h"] - main_rows[1]["D_h"])
    lo, hi = np.quantile(d_obs + A.wrap(dd - d_obs), [0.05, 0.95])
    sens.append(dict(sensitivity="D_14_minus_core", readout="paired", estimate_h=float(d_obs), lo90=float(lo),
                     hi90=float(hi), reading="removed genes" if (lo > 0 or hi < 0) else
                     "not decided: precision or the removed genes"))
    arms = []
    if not smoke:
        for ro, wf in READOUTS.items():
            for sidx, f in enumerate(["GSE117468.parquet", "GSE201827.parquet", "GSE201827_w52.parquet"]):
                arms.append(arm_contrast(f, ro, wf, sidx))
    pd.DataFrame(main_rows).to_csv(out / "main.csv", index=False)
    pd.DataFrame(comp_rows).to_csv(out / "companions.csv", index=False)
    pd.DataFrame(sens).to_csv(out / "sensitivities.csv", index=False)
    if arms:
        pd.DataFrame(arms).to_csv(out / "treated_vs_placebo.csv", index=False)
    for x in (main_rows, comp_rows, sens, arms):
        print(pd.DataFrame(x).round(3).to_string(index=False))
    print(f"runtime {time.time() - t0:.0f} s")


def boot_offset_weighted(p, W):
    """Offsets [h] with patient multiplicities W (draws x patients), states recentred with the same weights."""
    return np.angle(ccorr_weighted(p, W)) * P.HOURS


def ccorr_weighted(p, W):
    a, va, b, vb = p
    k = W.sum(1)
    ma, mb = (W @ a) / k, (W @ b) / k
    saa = W @ (abs(a) ** 2) - k * abs(ma) ** 2
    sbb = W @ (abs(b) ** 2) - k * abs(mb) ** 2
    sab = W @ (a * np.conj(b)) - k * ma * np.conj(mb)
    ea = saa / (k - 1) - (W @ va) / k
    eb = sbb / (k - 1) - (W @ vb) / k
    return sab / (k - 1) / np.sqrt(np.maximum(ea, 1e-12) * np.maximum(eb, 1e-12))


def D_boot_weighted(pb, pp, W, g):
    Wr, Wn = W * g[None, :], W * (~g)[None, :]

    def ch(Wx):
        return A.wrap(np.angle(ccorr_weighted(pb, Wx)) * P.HOURS - np.angle(ccorr_weighted(pp, Wx)) * P.HOURS)
    return A.wrap(ch(Wr) - ch(Wn))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--go", action="store_true", help="real-label scoring: only after the dated power note")
    a = ap.parse_args()
    if a.stage == "score" and not (a.smoke or a.go):
        sys.exit("score on the real labels needs --go; use --smoke to test the code path")
    limit_threads(4)
    power() if a.stage == "power" else score(a.smoke)


if __name__ == "__main__":
    main()
