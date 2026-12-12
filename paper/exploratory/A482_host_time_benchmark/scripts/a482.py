"""A482 (registered in paper/docs/registered_experiments.md, "A482"): how much of a known time-of-death dependence does
the untimed body host recover in GTEx, over the whole day and within hospital hours (08-18 h)?

Split-half benchmark: training half selects the genes that follow recorded time of death (and maps host phase to clock
hours); the test half measures, per gene, the cosinor on recorded time and on the mapped host time.

Controlled access: times of death, exact age and ischaemic time stay in memory; only aggregates are written
(per tissue, per program, pooled).

    python a482.py [--jobs 8] [--boot 200] [--perm 1000]     (through paper/common/run.sh)
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, t as tdist

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
ROOT = HERE.parents[2]
for p in (ROOT, ROOT / "exploratory/A208_sex_coupling/scripts", ROOT / "exploratory/A234_internal_time_age/scripts",
          ROOT / "exploratory/A245_trafficking_gtex/scripts"):
    sys.path.insert(0, str(p))

import clocksync as cs  # noqa: E402
from clocksync import stats as CS  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gtex  # noqa: E402

import compute_a234 as H  # noqa: E402
import compute_a245 as B  # noqa: E402

W = 2 * np.pi / 24
SEED, MIN_DONORS, MAX_TRUTH = 482, 60, 200
PROGRAMS = {"glucocorticoid": ["TSC22D3", "KLF9", "KLF15", "ZBTB16", "FKBP5", "PDK4", "TXNIP", "SGK1", "DDIT4"],
            "T_cell": B.TCELL, "neutrophil": ["FCGR3B", "CSF3R", "CXCR2", "CMTM2"],
            "myeloid": ["CD14", "CD68", "CSF1R", "LYZ"]}


def say(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def raw_hosts(hardy, tissues):
    """Donor frame and {tissue: unoriented host phase (h)}; key '' = full body host (A245 `hosts` without orientation)."""
    pb, donors = gtex.load(tissues=list(H.BODY), hardy=hardy, genes="clock")
    n = pb.groupby("donor").compartment.nunique()
    keep = n.index[n >= B.MIN_HOST]
    pb, donors = pb[pb.donor.isin(keep)].reset_index(drop=True), donors.loc[sorted(keep)].copy()
    donors["age_exact"] = gtex.phenotypes(["AGE"]).AGE.reindex(donors.index).astype(float)
    out = {}
    for t in [""] + [t for t in tissues if t in H.BODY]:
        p = pb[pb.compartment != t]
        out[t] = cs.Dataset(p, anchors=[a for a in H.BODY if a in set(p.compartment)]).host().phase_h.reindex(donors.index)
    return donors, out


def clock_map(ph, tod, train):
    """Orientation and offset fitted on the training donors only; returns mapped hours for every donor."""
    a, b = W * ph.loc[train].to_numpy(), W * tod.loc[train].to_numpy()
    s = 1.0 if CS.fisher_lee(a, b) >= 0 else -1.0
    off = np.angle(np.mean(np.exp(1j * (b - s * a))))
    return pd.Series(((s * W * ph.to_numpy() + off) / W) % 24, index=ph.index), s, float(off / W % 24)


def basis(C):
    """Orthonormal basis of the covariate columns (rank-revealing, tolerant of empty strata in subsets)."""
    U, sv, _ = np.linalg.svd(C, full_matrices=False)
    return U[:, sv > 1e-8 * sv[0]]


def cosinor(Q, Yr, tm):
    """Complex coefficient (log2 units, peak in its angle) and chi2 (2 df) p per column; tm: (perms x n) hours."""
    c, s = np.cos(W * np.atleast_2d(tm)), np.sin(W * np.atleast_2d(tm))
    c, s = c - (c @ Q) @ Q.T, s - (s @ Q) @ Q.T
    cc, ss, sc = (c * c).sum(1)[:, None], (s * s).sum(1)[:, None], (c * s).sum(1)[:, None]
    det = cc * ss - sc ** 2
    cy, sy = c @ Yr, s @ Yr
    bc, bs = (ss * cy - sc * sy) / det, (cc * sy - sc * cy) / det
    df = Yr.shape[0] - Q.shape[1] - 2
    sig2 = ((Yr ** 2).sum(0)[None, :] - bc * cy - bs * sy) / df
    x2 = bc ** 2 / (sig2 * ss / det) + bs ** 2 / (sig2 * cc / det)
    return bc + 1j * bs, chi2.sf(x2, 2)


def slope(Q, Yr, x):
    """Linear slope on x (perms x n) per column, and its two-sided p."""
    xr = np.atleast_2d(x) - (np.atleast_2d(x) @ Q) @ Q.T
    sxx = (xr ** 2).sum(1)[:, None]
    b = (xr @ Yr) / sxx
    df = Yr.shape[0] - Q.shape[1] - 1
    rss = (Yr ** 2).sum(0)[None, :] - b ** 2 * sxx
    return b, 2 * tdist.sf(np.abs(b / np.sqrt(rss / df / sxx)), df)


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def perms_within(codes, n, rng):
    idx = [np.flatnonzero(codes == c) for c in np.unique(codes)]
    P = np.tile(np.arange(len(codes)), (n, 1))
    for i in idx:
        P[:, i] = i[np.argsort(rng.random((n, len(i))), axis=1)]
    return P


def ratio(bh_, br):
    return np.real(bh_ * np.conj(br)) / np.abs(br) ** 2


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--perm", type=int, default=1000)
    args = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    hardy = gtex.FAST
    L, genes, sm, mean_count = B.load_lcpm(hardy)
    say("GTEx loaded:", L.shape)
    tissues = sorted(sm.tissue.unique())
    donors, hosts = raw_hosts(hardy, tissues)
    codes_all = pd.Series(H.strata(donors, donors.index), index=donors.index)
    rng = np.random.default_rng(SEED)
    train = []
    for c in np.unique(codes_all):
        ids = codes_all.index[codes_all == c].to_numpy()
        train += list(rng.permutation(ids)[: len(ids) // 2])
    train = pd.Index(sorted(train))
    test = donors.index.difference(train)
    tod = donors.tod.astype(float)
    mapped, maps = {}, []
    for k, ph in hosts.items():
        ok = ph.notna()
        mapped[k], s, off = clock_map(ph[ok], tod[ok], train.intersection(ph.index[ok]))
        maps.append(dict(host=k or "body (all)", sign=s, offset_h=off))
    say("hosts mapped on the training half:", len(train), "train,", len(test), "test donors")
    col = {g: i for i, g in enumerate(genes)}
    clockish = {g for g in genes if g in CLOCK_LIKE}
    Ud = {}
    B.MIN_DONORS = MIN_DONORS // 2  # per half; tissues kept below need >= MIN_DONORS in total
    for half, idx in (("train", train), ("test", test)):
        Ud[half], _, _ = B.design(L, genes, sm, donors.loc[idx], None)
    keep_t = [t for t in Ud["test"] if t in Ud["train"] and len(Ud["train"][t]["rows"]) + len(Ud["test"][t]["rows"]) >= MIN_DONORS]
    say(len(keep_t), "tissues with >=", MIN_DONORS, "donors")

    per_tissue, prog_rows, dn_rows, win_rows = [], [], [], []
    ph_rows, ph_win, ref_tr, win_raw = [], [], {}, {}  # POST HOC (A482 addendum): reference = training-half recorded fit
    perm_acc = np.zeros((args.perm, 0))
    obs_ratios, win_data = {}, {}
    prng = np.random.default_rng([SEED, 1])
    for t in keep_t:
        u_tr, u_te = Ud["train"][t], Ud["test"][t]
        hk = t if t in mapped and t in H.BODY else ""
        # ---- truth set on the training half (recorded time only)
        rows_tr = u_tr["rows"]
        mean_l = L[rows_tr].mean(0)
        ok = np.flatnonzero((mean_l >= 1) & ~np.isin(genes, list(clockish)))
        Yr = B.resid(u_tr["Q"], L[np.ix_(rows_tr, ok)].astype(float))
        d_tr = donors.loc[train].index[u_tr["pos"]]
        b_tr, p_tr = cosinor(u_tr["Q"], Yr, tod.loc[d_tr].to_numpy()[None, :])
        btr = pd.Series(b_tr[0], index=ok)
        q = bh(p_tr[0])
        order = np.argsort(q)
        truth = ok[order[: min(MAX_TRUTH, int((q < 0.05).sum()))]]
        cand = ok[q > 0.5]
        used, null = set(), []
        for g in truth:  # expression-matched non-rhythmic genes
            d = np.abs(mean_l[cand] - mean_l[g])
            for j in np.argsort(d):
                if cand[j] not in used:
                    used.add(cand[j])
                    null.append(cand[j])
                    break
        null = np.asarray(null, int)
        # ---- test half
        rows_te = u_te["rows"]
        d_te = donors.loc[test].index[u_te["pos"]]
        tr_, th_ = tod.loc[d_te].to_numpy(), mapped[hk].reindex(d_te).to_numpy()
        okh = np.isfinite(th_)
        Q = basis(u_te["C"][okh])
        rec = {}
        for lab, gi in (("truth", truth), ("null", null)):
            if len(gi) == 0:
                continue
            Yt = L[np.ix_(rows_te[okh], gi)].astype(float)
            Yt = Yt - Q @ (Q.T @ Yt)
            br, pr = cosinor(Q, Yt, tr_[okh][None, :])
            bhh, ph_ = cosinor(Q, Yt, th_[okh][None, :])
            r = ratio(bhh[0], br[0])
            err = np.angle(np.exp(1j * (np.angle(bhh[0]) - np.angle(br[0])))) / W
            rec[lab] = dict(ratio=float(np.median(r)), peak_err_h=float(np.angle(np.mean(np.exp(1j * W * err))) / W),
                            det_rec=float(np.mean(pr[0] < 0.05)), det_host=float(np.mean(ph_[0] < 0.05)), n=len(gi))
            ph_rows.append(dict(tissue=t, genes=lab, n=len(gi), num_host=float(np.sum(np.real(bhh[0] * np.conj(btr.loc[gi].to_numpy())))),
                                num_rec=float(np.sum(np.real(br[0] * np.conj(btr.loc[gi].to_numpy())))),
                                ref=float(np.sum(np.abs(btr.loc[gi].to_numpy()) ** 2))))
            if lab == "truth":
                ref_tr[t] = btr.loc[gi].to_numpy()
                obs_ratios[t] = (Yt, Q, br[0], th_[okh], codes_all.loc[d_te[okh]].to_numpy(),
                                 dict(Y=L[np.ix_(rows_te[okh], gi)].astype(float), C=u_te["C"][okh], tr=tr_[okh],
                                      donors=np.asarray(d_te[okh])))
        per_tissue.append(dict(tissue=t, donors_train=len(rows_tr), donors_test=int(okh.sum()), host=hk or "body (all)",
                               truth_genes=len(truth), q05_genes=int((q < 0.05).sum()),
                               **{f"{lab}_{k}": v for lab, d in rec.items() for k, v in d.items()}))
        # ---- programs (test half): cosinor on both axes, day / night
        for name, gl in PROGRAMS.items():
            gi = [col[g] for g in gl if g in col]
            y = L[np.ix_(rows_te[okh], gi)].astype(float).mean(1)
            y = y - Q @ (Q.T @ y)
            br, pr = cosinor(Q, y[:, None], tr_[okh][None, :])
            bhh, ph_ = cosinor(Q, y[:, None], th_[okh][None, :])
            prog_rows.append(dict(tissue=t, program=name, amp_rec=float(abs(br[0, 0])), peak_rec_h=float(np.angle(br[0, 0]) / W % 24),
                                  p_rec=float(pr[0, 0]), amp_host=float(abs(bhh[0, 0])), peak_host_h=float(np.angle(bhh[0, 0]) / W % 24),
                                  p_host=float(ph_[0, 0]), ratio=float(ratio(bhh[0, 0], br[0, 0]))))
            for ax, tm in (("recorded", tr_[okh]), ("host", th_[okh])):
                night = (tm >= 22) | (tm < 6)
                day = (tm >= 10) & (tm < 18)
                if night.sum() >= 5 and day.sum() >= 5:
                    dn_rows.append(dict(tissue=t, program=name, axis=ax, n_night=int(night.sum()), n_day=int(day.sum()),
                                        night_minus_day=float(y[night].mean() - y[day].mean())))
        # ---- hospital hours (08-18 on recorded time), linear slopes
        w = okh & (tr_ >= 8) & (tr_ < 18)
        if w.sum() >= 20 and len(truth):
            Qw = basis(u_te["C"][w])
            Yw = L[np.ix_(rows_te[w], truth)].astype(float)
            Yw = Yw - Qw @ (Qw.T @ Yw)
            # host time unwrapped around the window centre so a slope is defined
            hw = ((th_[w] - 13 + 12) % 24) - 12 + 13
            sr, pr = slope(Qw, Yw, tr_[w][None, :])
            sh, psh = slope(Qw, Yw, hw[None, :])
            sel = pr[0] < 0.05
            # POST HOC reference: training-half slope on recorded time within 08-18 for the same genes
            d_trw = donors.loc[train].index[u_tr["pos"]]
            trt = tod.loc[d_trw].to_numpy()
            wt = (trt >= 8) & (trt < 18)
            if wt.sum() >= 20:
                Qt = basis(u_tr["C"][wt])
                Yt_ = L[np.ix_(rows_tr[wt], truth)].astype(float)
                Yt_ = Yt_ - Qt @ (Qt.T @ Yt_)
                s_ref, p_ref = slope(Qt, Yt_, trt[wt][None, :])
                win_raw[t] = dict(Y=L[np.ix_(rows_te[w], truth)].astype(float), C=u_te["C"][w], tr=tr_[w], hw=hw,
                                  donors=np.asarray(d_te[w]), ref=s_ref[0])
                ph_win.append(dict(tissue=t, genes=len(truth), num_host=float(np.sum(sh[0] * s_ref[0])),
                                   num_rec=float(np.sum(sr[0] * s_ref[0])), ref=float(np.sum(s_ref[0] ** 2)),
                                   donors_train_window=int(wt.sum()), donors_test_window=int(w.sum())))
            win_rows.append(dict(tissue=t, donors_window=int(w.sum()), genes_sig_rec=int(sel.sum()),
                                 ratio=float(np.median(sh[0, sel] / sr[0, sel])) if sel.any() else np.nan,
                                 det_host=float(np.mean(psh[0, sel] < 0.05)) if sel.any() else np.nan,
                                 sd_recorded_h=float(np.std(tr_[w])), sd_host_h=float(np.std(hw))))
            if sel.any():
                win_data[t] = (Yw[:, sel], Qw, sr[0, sel], hw, codes_all.loc[d_te[w]].to_numpy())
        say(t, "done")

    T = pd.DataFrame(per_tissue)
    T.to_csv(OUT / "tissues.csv", index=False)
    pd.DataFrame(maps).to_csv(OUT / "host_map.csv", index=False)
    pd.DataFrame(prog_rows).to_csv(OUT / "programs.csv", index=False)
    pd.DataFrame(dn_rows).to_csv(OUT / "day_night.csv", index=False)
    Wn = pd.DataFrame(win_rows)
    Wn.to_csv(OUT / "window.csv", index=False)

    # ---- H482.1 / H482.2: permutation nulls (host times permuted within strata, test half) and bootstraps
    def pooled_full(perm_idx=None, boot=None):
        vals = []
        for t, (Yt, Q, br, th, codes, _) in obs_ratios.items():
            x = th if perm_idx is None else th[perm_idx[t]]
            bhh, _ = cosinor(Q, Yt, x[None, :])
            vals.append(np.median(ratio(bhh[0], br)))
        return float(np.median(vals))

    def pooled_win(perm_idx=None):
        vals = []
        for t, (Yw, Qw, sr, hw, codes) in win_data.items():
            x = hw if perm_idx is None else hw[perm_idx[t]]
            sh, _ = slope(Qw, Yw, x[None, :])
            vals.append(np.median(sh[0] / sr))
        return float(np.median(vals)) if vals else np.nan

    obs1, obs2 = pooled_full(), pooled_win()
    P1 = {t: perms_within(v[4], args.perm, prng) for t, v in obs_ratios.items()}
    P2 = {t: perms_within(v[4], args.perm, prng) for t, v in win_data.items()}
    null1 = np.array([pooled_full({t: P1[t][i] for t in P1}) for i in range(args.perm)])
    null2 = np.array([pooled_win({t: P2[t][i] for t in P2}) for i in range(args.perm)])
    say("permutations done")
    p1 = (np.sum(null1 >= obs1) + 1) / (args.perm + 1)
    p2 = (np.sum(null2 >= obs2) + 1) / (args.perm + 1)
    peak = float(np.angle(np.mean(np.exp(1j * W * T.truth_peak_err_h.dropna().to_numpy()))) / W)
    holm = np.minimum(1, np.maximum.accumulate(np.sort([p1, p2]) * np.array([2, 1])))
    hp = dict(zip(np.argsort([p1, p2]), holm))
    tests = pd.DataFrame([
        dict(test="H482.1 whole day", statistic="pooled recovery ratio", value=obs1, null_median=float(np.median(null1)),
             null_q95=float(np.quantile(null1, .95)), p=p1, p_holm=hp[0], peak_error_h=peak,
             null_genes_ratio=float(T.null_ratio.median()), tissues=len(obs_ratios),
             verdict="PASS" if hp[0] < 0.05 and abs(peak) <= 3 else "FAIL"),
        dict(test="H482.2 hospital hours", statistic="pooled within-window slope ratio", value=obs2,
             null_median=float(np.nanmedian(null2)), null_q95=float(np.nanquantile(null2, .95)), p=p2, p_holm=hp[1],
             tissues=len(win_data), verdict="PASS" if hp[1] < 0.05 else "FAIL")])
    # bootstrap over test-half donors (one draw shared by all tissues; hosts not refitted)
    brng = np.random.default_rng([SEED, 2])
    tdon = np.asarray(sorted(test))
    boots = []
    for _ in range(args.boot):
        cnt = pd.Series(brng.multinomial(len(tdon), np.full(len(tdon), 1 / len(tdon))), index=tdon)
        vals = []
        for t, (_, _, _, th, _, raw) in obs_ratios.items():
            rep_ = np.repeat(np.arange(len(raw["donors"])), cnt.reindex(raw["donors"]).fillna(0).astype(int).to_numpy())
            if len(rep_) < 20:
                continue
            Qb = basis(raw["C"][rep_])
            Yb = raw["Y"][rep_] - Qb @ (Qb.T @ raw["Y"][rep_])
            brb, _ = cosinor(Qb, Yb, raw["tr"][rep_][None, :])
            bhb, _ = cosinor(Qb, Yb, th[rep_][None, :])
            vals.append(np.median(ratio(bhb[0], brb[0])))
        boots.append(float(np.median(vals)))
    tests.loc[0, "boot_lo"], tests.loc[0, "boot_hi"] = np.quantile(boots, [0.025, 0.975])
    tests.to_csv(OUT / "tests.csv", index=False)
    # POST HOC estimator: recovery = sum Re(b_host conj b_train) / sum Re(b_rec conj b_train), pooled over tissues
    PH = pd.DataFrame(ph_rows)
    PW = pd.DataFrame(ph_win)
    PH.to_csv(OUT / "posthoc_tissues.csv", index=False)
    PW.to_csv(OUT / "posthoc_window_tissues.csv", index=False)
    rows = []
    for lab in ("truth", "null"):
        x = PH[PH.genes == lab]
        rows.append(dict(estimator="whole day, cosinor", genes=lab, tissues=len(x), num_host_over_ref=x.num_host.sum() / x.ref.sum(),
                         num_rec_over_ref=x.num_rec.sum() / x.ref.sum(), recovery=x.num_host.sum() / x.num_rec.sum()))
    rows.append(dict(estimator="08-18 h, linear slope", genes="truth", tissues=len(PW), num_host_over_ref=PW.num_host.sum() / PW.ref.sum(),
                     num_rec_over_ref=PW.num_rec.sum() / PW.ref.sum(), recovery=PW.num_host.sum() / PW.num_rec.sum()))
    # donor bootstrap of the post hoc recoveries (test-half donors, one draw shared by all tissues)
    brng2 = np.random.default_rng([SEED, 3])
    bw, bf = [], []
    for _ in range(args.boot):
        cnt = pd.Series(brng2.multinomial(len(tdon), np.full(len(tdon), 1 / len(tdon))), index=tdon)
        nh = nr = 0.0
        for t, (_, _, _, th, _, raw) in obs_ratios.items():
            rep_ = np.repeat(np.arange(len(raw["donors"])), cnt.reindex(raw["donors"]).fillna(0).astype(int).to_numpy())
            if len(rep_) < 20:
                continue
            Qb = basis(raw["C"][rep_])
            Yb = raw["Y"][rep_] - Qb @ (Qb.T @ raw["Y"][rep_])
            brb, _ = cosinor(Qb, Yb, raw["tr"][rep_][None, :])
            bhb, _ = cosinor(Qb, Yb, th[rep_][None, :])
            nh += np.sum(np.real(bhb[0] * np.conj(ref_tr[t])))
            nr += np.sum(np.real(brb[0] * np.conj(ref_tr[t])))
        bf.append(nh / nr)
        nh = nr = 0.0
        for t, raw in win_raw.items():
            rep_ = np.repeat(np.arange(len(raw["donors"])), cnt.reindex(raw["donors"]).fillna(0).astype(int).to_numpy())
            if len(rep_) < 10:
                continue
            Qb = basis(raw["C"][rep_])
            Yb = raw["Y"][rep_] - Qb @ (Qb.T @ raw["Y"][rep_])
            srb, _ = slope(Qb, Yb, raw["tr"][rep_][None, :])
            shb, _ = slope(Qb, Yb, raw["hw"][rep_][None, :])
            nh += np.sum(shb[0] * raw["ref"])
            nr += np.sum(srb[0] * raw["ref"])
        bw.append(nh / nr)
    R = pd.DataFrame(rows)
    R.loc[R.estimator.str.startswith("whole") & (R.genes == "truth"), ["boot_lo", "boot_hi"]] = np.quantile(bf, [0.025, 0.975])
    R.loc[R.estimator.str.startswith("08-18"), ["boot_lo", "boot_hi"]] = np.quantile(bw, [0.025, 0.975])
    rows = R
    pd.DataFrame(rows).to_csv(OUT / "posthoc.csv", index=False)
    say("POST HOC\n" + pd.DataFrame(rows).round(3).to_string(index=False))
    pd.set_option("display.width", 250)
    say("\n" + tests.round(4).to_string(index=False))
    say("\n" + T.round(3).to_string(index=False))
    say("\n" + Wn.round(3).to_string(index=False))
    say(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
