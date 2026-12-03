"""A460: can a compartment-specific waveform shape (wrong relative amplitudes) produce the psoriatic delay or the cancer-cell
deficit? Stage 1: does the untimed general map recover the timed GTEx ellipses (A459)?

    a460.py --stage gtex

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


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--stage", choices=("gtex",), required=True)
    args = ap.parse_args()
    cli.setup(args)
    gtex_stage()


if __name__ == "__main__":
    main()
