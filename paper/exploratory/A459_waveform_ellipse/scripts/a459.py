"""A459 part 1: ellipticity of GTEx tissue clock states under the fixed waveform, and the hospital-hours bias it predicts.

    a459.py --stage timed [--n-boot 500]

Per tissue (the 40 tissues of `gtex_benchmark_40`, fast deaths), the clock-plane state beta (global GTEx waveform) is
regressed on the time of death: beta = mu + z e^{iWt} + w e^{-iWt}. e = |w| / |z| (noise-corrected e_c), F-test of w = 0.
A conformal fit on a host sampled at centred values h returns z + w rho, rho = conj(mean h^2) / mean |h|^2: the predicted
08-18 h bias is compared with clocksync's per-tissue error against `truth_model` in the cached benchmark runs.
Outputs (aggregates only): output/timed/{tissues,bias,tests}.csv.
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
from scipy import stats  # noqa: E402

import clocksync as cs  # noqa: E402
from common import cli, gtex  # noqa: E402
from common.benchmark import evaluate as ev  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402

W = 2 * np.pi / 24
REF = "Muscle - Skeletal"
BENCH = ROOT / "paper/results/figure_1/output/method/gtex_benchmark_40"
OUT = HERE.parent / "output" / "timed"
N_PERM = 10_000


def states(table: pd.DataFrame, wf) -> pd.DataFrame:
    """Clock-plane states (donor, compartment, bx, by) of every pseudobulk, read with waveform `wf`."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = cs.Dataset(table, anchors=sorted(table.compartment.unique()), waveform=wf).data
    return pd.DataFrame({"donor": np.asarray(d.resection), "compartment": np.asarray(d.compartment),
                         "bx": d.beta[:, 0], "by": d.beta[:, 1]})


def ellipse(b: np.ndarray, t: np.ndarray) -> dict:
    """Conformal z and anti-conformal w of beta (n x 2) on hours t, noise-corrected ellipticity and the F-test of w = 0."""
    n = len(t)
    x = t * W
    D = np.column_stack([np.ones(n), np.cos(x), np.sin(x)])
    B, *_ = np.linalg.lstsq(D, b, rcond=None)
    (cx, cy), (sx, sy) = B[1], B[2]
    z, w = complex(cx + sy, cy - sx) / 2, complex(cx - sy, cy + sx) / 2
    res = b - D @ B
    rss_u = float((res ** 2).sum())
    s2 = (res ** 2).sum(0) / (n - 3)  # per coordinate
    Di = np.linalg.inv(D.T @ D)
    tr_w = (s2[0] * Di[1, 1] + s2[1] * Di[2, 2] + s2[1] * Di[1, 1] + s2[0] * Di[2, 2]) / 4
    # conformal model on the stacked coordinates: x = mx + zr cos - zi sin, y = my + zr sin + zi cos
    Dc = np.block([[np.ones((n, 1)), np.zeros((n, 1)), np.cos(x)[:, None], -np.sin(x)[:, None]],
                   [np.zeros((n, 1)), np.ones((n, 1)), np.sin(x)[:, None], np.cos(x)[:, None]]])
    y = np.r_[b[:, 0], b[:, 1]]
    rss_c = float(((y - Dc @ np.linalg.lstsq(Dc, y, rcond=None)[0]) ** 2).sum())
    F = ((rss_c - rss_u) / 2) / (rss_u / (2 * n - 6))
    return dict(n=n, z=z, w=w, e=abs(w) / abs(z), e_c=np.sqrt(max(0.0, abs(w) ** 2 - tr_w)) / abs(z), F=F,
                p_F=float(stats.f.sf(F, 2, 2 * n - 6)))


def rho(hours: np.ndarray) -> complex:
    h = np.exp(1j * W * np.asarray(hours, float))
    h = h - h.mean()
    return complex(np.conj((h ** 2).mean()) / (np.abs(h) ** 2).mean())


def observed_bias(n: int, design: str, truth: pd.DataFrame) -> pd.DataFrame:
    """Mean over draws of clocksync's centred estimate minus centred `truth_model`, per tissue."""
    rows = []
    for f in sorted((BENCH / "runs").glob(f"clocksync_n{n}_{design}_*.pkl")):
        e = pd.concat(pd.read_pickle(f)["tissues"])
        k = e.index.intersection(truth.index)
        tc = ev.centred(truth, k)
        rows.append(pd.DataFrame({"offset": ev.wrap(e.loc[k, "offset_h"] - tc.offset_h), "log2_amp": e.loc[k, "log2_amp"] - tc.log2_amp}))
    return pd.concat(rows).groupby(level=0).mean()


def perm_r(pred_fn, ratio: np.ndarray, rh: np.ndarray, obs: np.ndarray, rng) -> tuple[float, float]:
    r0 = np.corrcoef(pred_fn(ratio, rh), obs)[0, 1]
    null = np.array([np.corrcoef(pred_fn(rng.permutation(ratio), rh), obs)[0, 1] for _ in range(N_PERM)])
    return float(r0), float((1 + (null >= r0).sum()) / (N_PERM + 1))


def centre(v):
    return v - v.mean()


def pred_offset(ratio, rh):
    return centre(np.angle(1 + rh * ratio) / W)


def pred_amp(ratio, rh):
    return centre(np.log2(np.abs(1 + rh * ratio)))


def timed(n_boot: int):
    OUT.mkdir(parents=True, exist_ok=True)
    tissues = list(pd.read_csv(BENCH / "truth_model.csv", index_col=0).index)
    pb, donors = gtex.load(tissues=tissues, genes="clock", depth="sum")
    tod = donors.tod
    st = states(pb, cs.gtex())
    rng = np.random.default_rng(459)
    rows = []
    for k, g in st.groupby("compartment"):
        t = tod.reindex(g.donor).to_numpy(float)
        b = g[["bx", "by"]].to_numpy()
        r = ellipse(b, t)
        boot = []
        for _ in range(n_boot):
            i = rng.integers(0, len(t), len(t))
            boot.append(ellipse(b[i], t[i])["e_c"])
        win = np.asarray(in_window(pd.Series(t % 24)), bool)
        row = dict(tissue=k, **r, e_c_lo=np.quantile(boot, 0.05), e_c_hi=np.quantile(boot, 0.95),
                   rho_window=rho(t[win]), rho_full=rho(t), n_window=int(win.sum()))
        try:  # tissue's own GTEx waveform: sanity floor (fitted on the same deaths)
            other = REF if k != REF else tissues[0]  # Dataset needs two compartments; the projection is per pseudobulk
            own = states(pb[pb.compartment.isin([k, other])], cs.gtex(k))
            own = own[own.compartment == k]
            row["e_c_own"] = ellipse(own[["bx", "by"]].to_numpy(), tod.reindex(own.donor).to_numpy(float))["e_c"]
        except KeyError:
            row["e_c_own"] = np.nan
        rows.append(row)
        print(k, round(r["e_c"], 3), flush=True)
    T = pd.DataFrame(rows).set_index("tissue")
    T["q_F"] = stats.false_discovery_control(T.p_F)
    T["ratio"] = T.w / T.z
    out = T.copy()
    for c in ("z", "w", "ratio", "rho_window", "rho_full"):
        out[c + "_abs"], out[c + "_arg_h"] = np.abs(out[c].astype(complex)), np.angle(out[c].astype(complex)) / W
        out = out.drop(columns=c)
    out.to_csv(OUT / "tissues.csv")

    truth = pd.read_csv(BENCH / "truth_model.csv", index_col=0)
    tests, bias = [], []
    for n in (80, 40):
        for design, rcol in (("window", "rho_window"), ("full", "rho_full")):
            ob = observed_bias(n, design, truth)
            k = [t for t in ob.index if t in T.index and t != REF]
            ratio, rh = T.loc[k, "ratio"].to_numpy(complex), T.loc[k, rcol].to_numpy(complex)
            po, pa = pred_offset(ratio, rh), pred_amp(ratio, rh)
            oo, oa = centre(ob.loc[k, "offset"].to_numpy()), centre(ob.loc[k, "log2_amp"].to_numpy())
            r_o, p_o = perm_r(pred_offset, ratio, rh, oo, rng)
            r_a, p_a = perm_r(pred_amp, ratio, rh, oa, rng)
            tests.append(dict(n=n, design=design, n_tissues=len(k), r_offset=r_o, p_offset=p_o, r_amp=r_a, p_amp=p_a,
                              r2_offset=r_o ** 2, r2_amp=r_a ** 2, sd_obs_offset_h=oo.std(), sd_pred_offset_h=po.std(),
                              sd_obs_log2amp=oa.std(), sd_pred_log2amp=pa.std()))
            bias.append(pd.DataFrame({"pred_offset_h": po, "obs_offset_h": oo, "pred_log2_amp": pa, "obs_log2_amp": oa},
                                     index=pd.Index(k, name="tissue")).assign(n=n, design=design))
    pd.concat(bias).to_csv(OUT / "bias.csv")
    tests = pd.DataFrame(tests)
    tests.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250)
    print(out[["n", "e", "e_c", "e_c_lo", "e_c_hi", "e_c_own", "q_F", "rho_window_abs"]].sort_values("e_c").round(3).to_string())
    print("median e_c", round(T.e_c.median(), 3), "q<0.05:", int((T.q_F < 0.05).sum()), "of", len(T),
          "median e_c own waveform", round(T.e_c_own.median(), 3))
    print(tests.round(3).to_string(index=False))


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--stage", choices=("timed",), required=True)
    ap.add_argument("--n-boot", type=int, default=500)
    args = ap.parse_args()
    cli.setup(args)
    timed(args.n_boot)


if __name__ == "__main__":
    main()
