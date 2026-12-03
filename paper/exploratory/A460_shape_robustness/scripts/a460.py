"""A460: can a compartment-specific waveform shape (wrong relative amplitudes) produce the psoriatic delay or the cancer-cell
deficit? Stage 1: does the untimed general map recover the timed GTEx ellipses (A459)?

    a460.py --stage gtex
    a460.py --stage psoriasis   stage 2: A347 lesions re-read with alternative relative amplitudes; tipping point

General map: a target's clock-plane state on the host, beta = mu + a h + b conj(h) (complex least squares); r_hat = b / a is
its shape relative to the host, arg a an offset robust to that shape. Host: `Dataset.host` on every other tissue.
Outputs (aggregates only): output/gtex/{tissues,tests}.csv.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from common import cli, gtex  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402

W = 2 * np.pi / 24
OUT = HERE.parent / "output"
A459 = ROOT / "paper/exploratory/A459_waveform_ellipse/output/timed/tissues.csv"
TRUTH = ROOT / "paper/results/figure_1/output/method/gtex_benchmark_40/truth_model.csv"
N_PERM = 2000


def general_map(beta: np.ndarray, h: np.ndarray, S: np.ndarray) -> dict:
    """beta, h complex (n,), S (n, 3) posterior covariance (xx, xy, yy) of h. Conformal and general fits, rho_hat."""
    bc, hc = beta - beta.mean(), h - h.mean()
    z = (np.conj(hc) @ bc) / (np.conj(hc) @ hc)
    D = np.column_stack([hc, np.conj(hc)])
    (a, b), *_ = np.linalg.lstsq(D, bc, rcond=None)
    v = (np.abs(bc) ** 2).mean()
    m2 = (hc ** 2).mean() - (S[:, 0] - S[:, 2] + 2j * S[:, 1]).mean()
    m1 = (np.abs(hc) ** 2).mean() - (S[:, 0] + S[:, 2]).mean()
    return dict(n=len(h), z=z, a=a, b=b, r_hat=b / a, share_conformal=(np.abs(z * hc) ** 2).mean() / v,
                share_general=(np.abs(D @ np.array([a, b])) ** 2).mean() / v, rho_hat=np.conj(m2) / m1,
                rho_raw=np.conj((hc ** 2).mean()) / (np.abs(hc) ** 2).mean())


def complex_corr(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.abs(np.vdot(x, y)) / np.sqrt(np.vdot(x, x).real * np.vdot(y, y).real))


def circ_centred(err_h: pd.Series) -> pd.Series:
    """Offset errors (h) minus their circular mean (the host frame is arbitrary), wrapped to [-12, 12)."""
    m = np.angle(np.exp(1j * W * err_h).mean()) / W
    return (err_h - m + 12) % 24 - 12


def fit_design(pb: pd.DataFrame, tod: pd.Series, design: str) -> pd.DataFrame:
    keep = tod.index if design == "full" else tod.index[np.asarray(in_window(tod % 24), bool)]
    t = pb[pb.donor.isin(keep)]
    comps = sorted(t.compartment.unique())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = cs.Dataset(t, anchors=comps, waveform=cs.gtex())
        d = ds.data
        beta = pd.DataFrame({"donor": np.asarray(d.resection), "compartment": np.asarray(d.compartment),
                             "b": d.beta[:, 0] + 1j * d.beta[:, 1]})
        rows = []
        for k in comps:
            H = ds.host(anchors=[c for c in comps if c != k])
            bk = beta[beta.compartment == k].set_index("donor").b
            common = bk.index.intersection(H.index)
            r = general_map(bk.loc[common].to_numpy(), (H.x + 1j * H.y).loc[common].to_numpy(),
                            H.loc[common, ["xx", "xy", "yy"]].to_numpy())
            rows.append(dict(tissue=k, design=design, **r))
            print(design, k, r["n"], round(abs(r["r_hat"]), 3), flush=True)
    return pd.DataFrame(rows).set_index("tissue")


def gtex_stage():
    (OUT / "gtex").mkdir(parents=True, exist_ok=True)
    timed = pd.read_csv(A459, index_col=0)
    truth = pd.read_csv(TRUTH, index_col=0)
    r_t = timed.ratio_abs * np.exp(1j * W * timed.ratio_arg_h)
    pb, donors = gtex.load(tissues=list(timed.index), genes="clock", depth="sum")
    tod = donors.tod.astype(float)
    rng = np.random.default_rng(460)
    tests, frames = [], []
    for design in ("window", "full"):
        F = fit_design(pb, tod, design)
        k = F.index.intersection(r_t.index)
        rt, rh = r_t.loc[k].to_numpy(complex), F.loc[k, "r_hat"].to_numpy(complex)
        rt_c, rh_c = rt - rt.mean(), rh - rh.mean()
        cc = complex_corr(rt_c, rh_c)
        null = np.array([complex_corr(rt_c, rng.permutation(rh_c)) for _ in range(N_PERM)])
        q95 = float(np.quantile(null, 0.95))
        # V460.2: offsets against truth_model, centred over tissues
        tr = truth.offset_h.reindex(k)
        e_gen = circ_centred(pd.Series(np.angle(F.loc[k, "a"].to_numpy(complex)) / W, index=k) - tr)
        e_con = circ_centred(pd.Series(np.angle(F.loc[k, "z"].to_numpy(complex)) / W, index=k) - tr)
        ell = timed.loc[k, "q_F"] < 0.05
        rho_t = timed.loc[k, f"rho_{design}_abs"]
        tests.append(dict(design=design, n_tissues=len(k), complex_corr=cc, null_q95=q95,
                          p_perm=float((1 + (null >= cc).sum()) / (N_PERM + 1)),
                          V460_1=bool(cc >= 0.5 and cc > q95) if design == "window" else np.nan,
                          slope=complex(np.vdot(rt_c, rh_c) / np.vdot(rt_c, rt_c)),
                          off_err_general_elliptic=e_gen[ell].abs().median(), off_err_conformal_elliptic=e_con[ell].abs().median(),
                          off_err_general_other=e_gen[~ell].abs().median(), off_err_conformal_other=e_con[~ell].abs().median(),
                          rho_hat_vs_timed_r=float(np.corrcoef(np.abs(F.loc[k, "rho_hat"].to_numpy(complex)), rho_t)[0, 1]),
                          median_rho_hat=float(np.median(np.abs(F.loc[k, "rho_hat"].to_numpy(complex)))),
                          median_rho_timed=float(rho_t.median())))
        out = F.loc[k].copy()
        out["r_timed"] = rt
        out["off_err_general_h"], out["off_err_conformal_h"] = e_gen, e_con
        out["elliptic_A459"] = ell
        for c in ("z", "a", "b", "r_hat", "rho_hat", "rho_raw", "r_timed"):
            v = out.pop(c).to_numpy(complex)
            out[c + "_abs"], out[c + "_arg_h"] = np.abs(v), np.angle(v) / W
        frames.append(out)
    pd.concat(frames).to_csv(OUT / "gtex" / "tissues.csv")
    T = pd.DataFrame(tests)
    T.to_csv(OUT / "gtex" / "tests.csv", index=False)
    pd.set_option("display.width", 250)
    print(T.round(3).to_string(index=False))
    show = pd.concat(frames)
    print(show[["design", "n", "r_timed_abs", "r_hat_abs", "share_conformal", "share_general", "off_err_general_h",
                "off_err_conformal_h", "elliptic_A459"]].round(3).to_string())


# ---- stage 2: psoriasis (A347 series) ------------------------------------------------------------------------------

N_SWAP2 = 2000


def normalised(wf, amp, psi, name):
    """Waveform with loadings amp e^{i psi} divided by their least-squares complex scale on `wf` (shape only)."""
    from clocksync.waveform import Waveform

    u, v = wf.amp * np.exp(1j * wf.psi), np.asarray(amp) * np.exp(1j * np.asarray(psi))
    v = v / (np.vdot(u, v) / np.vdot(u, u))
    return Waveform(tuple(wf.genes), np.abs(v), np.angle(v), None, None, name)


def ellipticity(wf, alt) -> float:
    """|w| / |z| of the 2 x 2 map of `alt`'s loadings on `wf`'s clock plane (unweighted least squares)."""
    M = np.linalg.lstsq(wf.X, alt.X, rcond=None)[0]
    z = complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1]) / 2
    w = complex(M[0, 0] - M[1, 1], M[1, 0] + M[0, 1]) / 2
    return abs(w) / abs(z)


def alternatives(base):
    """{name: (S_amp waveform, S_full waveform or None)} on `base`'s genes."""
    import json

    from clocksync.waveform import GTEX_NPZ

    z = np.load(GTEX_NPZ, allow_pickle=False)
    keys = [v["key"] for v in json.loads(str(z["index"])).values() if v["key"] != "global"]
    out = {}
    for k in keys:
        t = cs.gtex(k).subset(list(base.genes))
        out[k] = (normalised(base, t.amp, base.psi, k), normalised(base, t.amp, t.psi, k))
    m = pd.read_csv(ROOT / "paper/exploratory/A400_mouse_person/output/c_waveforms.csv").set_index("gene")
    amp = base.amp * np.exp(m.log_rel_amp_mouse_minus_gtex.reindex(list(base.genes)).to_numpy())
    out["mouse (A400c)"] = (normalised(base, amp, base.psi, "mouse"), None)
    return out


def diff_pairs(case, ref, counts, wf_case, wf_ref):
    """Centred complex states, lesions read with `wf_case`, non-lesional skin with `wf_ref` (A347 projector rule)."""
    from clocksync import paired as P

    g = list(wf_ref.genes)
    pooled = pd.concat([case[g], ref[g]])
    dc, dr = (case.depth.to_numpy(float), ref.depth.to_numpy(float)) if counts else (None, None)
    ba, va = P.states(case, P.projector(pooled, wf_case, counts), wf_case, depth=dc)
    bb, vb = P.states(ref, P.projector(pooled, wf_ref, counts), wf_ref, depth=dr)
    ba, bb = ba - ba.mean(0), bb - bb.mean(0)
    return ba[:, 0] + 1j * ba[:, 1], va, bb[:, 0] + 1j * bb[:, 1], vb


def psoriasis_stage():
    sys.path[:0] = [str(ROOT / "paper/exploratory/A347_inflamed_skin/scripts"), str(ROOT / "paper/exploratory/A336_two_readouts/scripts")]
    import a336_common as C
    import a347 as A
    from clocksync import stats as ST

    out = OUT / "psoriasis"
    out.mkdir(parents=True, exist_ok=True)
    b = A.builder()
    wf14 = cs.gtex()
    readouts = {"core": C.core(wf14), "14": wf14}
    observed = {"core": -0.958, "14": -1.507}
    timed = pd.read_csv(A459, index_col=0)
    rows, tip_rows = [], []
    for d, dis in enumerate(A.DISEASES):
        data = A.pairs_all(dis, b)
        sizes = {k: len(v[0]) for k, v in data.items()}
        rng = np.random.default_rng([460, 2, d])
        F = {k: rng.random((N_SWAP2, m)) < 0.5 for k, m in sizes.items()}
        Fid = {k: np.zeros((1, m), bool) for k, m in sizes.items()}
        for ro, base in readouts.items():
            w = A.weights_of(data, base, d, ro, 1000)  # A347's weights (same seeds)

            def score(pr):
                o = A.offsets(pr, w, Fid)[0]
                return o, ST.perm_p(A.offsets(pr, w, F), o, "less", tie=0.0)

            o, p = score({k: diff_pairs(*data[k], base, base) for k in data})
            rows.append(dict(disease=dis, readout=ro, alternative="global (A347)", set="reference", e_alt=0.0, offset_h=o, p_delay=p))
            for name, (wa, wfull) in alternatives(base).items():
                e = ellipticity(base, wa)
                o, p = score({k: diff_pairs(*data[k], wa, base) for k in data})
                rows.append(dict(disease=dis, readout=ro, alternative=name, set="S_amp", e_alt=e, offset_h=o, p_delay=p))
                if dis == "psoriasis":
                    o, p = score({k: diff_pairs(*data[k], wa, wa) for k in data})
                    rows.append(dict(disease=dis, readout=ro, alternative=name, set="shared_amp", e_alt=e, offset_h=o, p_delay=p))
                    if wfull is not None:
                        o, p = score({k: diff_pairs(*data[k], wfull, base) for k in data})
                        rows.append(dict(disease=dis, readout=ro, alternative=name, set="S_full", e_alt=ellipticity(base, wfull),
                                         offset_h=o, p_delay=p))
            print(dis, ro, "stress done", flush=True)
            if dis != "psoriasis":
                continue
            # check 3: synthetic lesions beta* = beta_nl + r conj(beta_nl), worst orientation
            nl = {k: diff_pairs(*data[k], base, base)[2:] for k in data}
            mags, angs = np.round(np.arange(0, 1.0001, 0.01), 2), np.arange(72) * 2 * np.pi / 72
            worst = []
            for m in mags:
                offs = []
                for a in angs:
                    r = m * np.exp(1j * a)
                    zsum = 0
                    for k, (bn, vn) in nl.items():
                        bs = bn + r * np.conj(bn)
                        zsum += w[k] * A.ccorr_draws(bs, vn * (1 + m ** 2), bn, vn, np.zeros((1, len(bn)), bool))[0]
                    offs.append(np.angle(zsum) * 24 / (2 * np.pi))
                offs = np.array(offs)
                worst.append(dict(readout=ro, r_abs=m, worst_offset_h=offs.min(), worst_arg_h=angs[offs.argmin()] / W,
                                  mean_abs_offset_h=np.abs(offs).mean()))
            Wt = pd.DataFrame(worst)
            hit = Wt[Wt.worst_offset_h <= observed[ro]]
            r_star = float(hit.r_abs.min()) if len(hit) else np.nan
            S_amp = pd.DataFrame([r for r in rows if r["disease"] == dis and r["readout"] == ro and r["set"] == "S_amp"])
            rho_nl = np.average([abs(np.conj((bn ** 2).mean()) / (np.abs(bn) ** 2 - vn).mean()) for bn, vn in nl.values()],
                                weights=[sizes[k] for k in nl])
            tip_rows.append(dict(readout=ro, observed_h=observed[ro], r_star_data=r_star, rho_nl_data=rho_nl,
                                 r_star_rho078=np.sin(abs(observed[ro]) * W) / 0.78, r_star_rho1=np.sin(abs(observed[ro]) * W),
                                 share_gtex_ec_ge_rstar=float((timed.e_c >= r_star).mean()) if np.isfinite(r_star) else 0.0,
                                 share_gtex_ec_ge_rstar078=float((timed.e_c >= np.sin(abs(observed[ro]) * W) / 0.78).mean()),
                                 share_alt_e_ge_rstar=float((S_amp.e_alt >= r_star).mean()) if np.isfinite(r_star) else 0.0))
            Wt.to_csv(out / f"tipping_{ro}.csv", index=False)
    R = pd.DataFrame(rows)
    R.to_csv(out / "stress.csv", index=False)
    T = pd.DataFrame(tip_rows)
    T.to_csv(out / "tipping.csv", index=False)
    verdict = []
    for (dis, ro), g in R[R.set == "S_amp"].groupby(["disease", "readout"]):
        ok = (g.p_delay < 0.05) & (g.offset_h <= observed[ro] / 2)
        verdict.append(dict(disease=dis, readout=ro, n_alt=len(g), share_pass=ok.mean(),
                            verdict=("ROBUST" if ok.mean() >= 0.9 else "FRAGILE") if dis == "psoriasis" else "descriptive",
                            failing=";".join(g.alternative[~ok]), median_offset_h=g.offset_h.median(), min_delay_h=g.offset_h.max(),
                            median_e_alt=g.e_alt.median(), max_e_alt=g.e_alt.max()))
    V = pd.DataFrame(verdict)
    V.to_csv(out / "verdict.csv", index=False)
    pd.set_option("display.width", 250)
    print(R[R.alternative == "global (A347)"].round(3).to_string(index=False))
    print(V.round(3).to_string(index=False))
    print(T.round(3).to_string(index=False))
    for s in ("S_full", "shared_amp"):
        g = R[R.set == s].groupby("readout")
        print(s, g.offset_h.agg(["median", "min", "max"]).round(3).to_dict("index"), g.p_delay.apply(lambda p: (p < 0.05).mean()).round(3).to_dict())


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--stage", choices=("gtex", "psoriasis"), required=True)
    args = ap.parse_args()
    cli.setup(args)
    gtex_stage() if args.stage == "gtex" else psoriasis_stage()


if __name__ == "__main__":
    main()
