"""POST HOC over A581, A592, A598 and A602 (2026-12-24, question of the user): when an organ's clock is moved, do its outputs go with it? Hours the
outputs move per hour the clock moves, grouped by what moved the clock.

Both shifts carry error, and in disease they are about an hour: a plain slope is then too small. Slope through 0 with the error of both removed,
over the arms i of a group (x: hours the clock moves, y: hours the outputs move, + ahead; var_i, cov_i: resampled animals, clock and outputs jointly)

    slope = sum w_i (x_i y_i - cov_i) / sum w_i (x_i^2 - var_i),      w_i = 1 / (var_i(y - x) + 0.5^2)

1: outputs go with their clock; 0: they stay at their usual hour. Two intervals, both the slopes whose estimating sum is not told from 0: `lo, hi` from
the measured errors and the scatter left between arms; `study_lo, study_hi` from the sums per study (t, studies - 1 degrees of freedom), which has no
bounds when one study holds most of the shifts. Outputs learned in other mice (`a598.layers`); an arm is read when its clock and outputs are seen (signal 3 x noise).
Checked on simulated arms with the measured errors and slopes of 0, 0.5 and 1.

    python hour_for_hour.py [--jobs 6]      # ../output/hour_for_hour{,_cases,_check}.csv
"""
import argparse
import warnings

import a602 as D  # sets the paths
import mouse as MM
import numpy as np
import pandas as pd
from conflict_programmes import SERIES
from joblib import Parallel, delayed
from no_feeding_rhythm import amplitudes
from scipy import stats
from series import MOUSE
from series598 import ARMS as ARMS_598
from series598 import SCALE as SCALE_598

S, T, OUT = D.S, D.T, D.OUT
SCATTER = .5                                                                          # hours, as in posthoc.py
DISEASE, ALONE, LIGHT = "disease, light and food untouched", "the only clock of the body", "light cycle shifted"
MEAL_ORGAN, MEAL_REST = "food by day, liver and colon", "food by day, heart, lung, kidney"


def case_row(group, study, organ, what, layer, est, boot):
    """est, boot: complex (clock, outputs) of the arm over its control."""
    x = float(T.hours_of(est[0]))
    dx = np.angle(boot[0] / est[0]) * D.H
    dl = np.angle(boot[1] / boot[0] / (est[1] / est[0])) * D.H                          # outputs against the clock: no wrap at 12 h
    y, dy = x + float(T.hours_of(est[1] / est[0])), dx + dl
    q = lambda e, d: (e + np.quantile(d, .025), e + np.quantile(d, .975))              # noqa: E731
    return dict(group=group, study=study, organ=organ, what=what, layer=layer, clock_moves_h=x, clock_lo=q(x, dx)[0], clock_hi=q(x, dx)[1], outputs_move_h=y, outputs_lo=q(y, dy)[0], outputs_hi=q(y, dy)[1],
                clock_kept=abs(est[0]), outputs_kept=abs(est[1]), var_x=np.var(dx), var_y=np.var(dy), cov=np.cov(dx, dy)[0, 1])


def from_arms(R, group, study, organ, what, case, control):
    r, w, rows = R[case], R[control], []
    if min(S.snr(r, "clock"), S.snr(w, "clock")) < S.MIN_SNR:
        return rows
    for v in S.LAYERS:
        if v in r["est"] and min(S.snr(r, v), S.snr(w, v)) >= S.MIN_SNR and (1 + np.sum(np.abs(w["matched"][v]) >= abs(w["est"][v]))) / (1 + S.N_SETS) < .05:
            rows.append(case_row(group, study, organ, what, v, [r["est"][k] / w["est"][k] for k in ("clock", v)], [r["boot"][k] / w["boot"][k] for k in ("clock", v)]))
    return rows


def meals(P):
    """The inverted meals of A581 (loaded by `mouse.py`), same outputs."""
    own, shared = P
    rows = []
    for source, tissue, organ, case, control in SERIES:
        X, d = MM.load(source, tissue)
        if source == "manella":
            k = (d.genotype == "AlbCre").to_numpy()
            X, d = X.rows(k), d[k]
        R = amplitudes(X, d, [case, control], own[organ], shared)
        n = {a: np.abs(R[a][0]) / np.sqrt(np.mean(np.abs(R[a][1] - R[a][0]) ** 2, 0) / 2) for a in (case, control)}
        group = MEAL_ORGAN if organ == "Liver" else MEAL_REST if tissue in ("heart", "kidney", "Lung") else "food by day, fat"
        for j, v in ((1, "shared"), (2, "own")):
            if min(n[a][i] for a in (case, control) for i in (0, j)) >= S.MIN_SNR:
                rows.append(case_row(group, source, tissue, "food by day against night or free", v, [R[case][0][i] / R[control][0][i] for i in (0, j)], [R[case][1][:, i] / R[control][1][:, i] for i in (0, j)]))
    return rows


def slope(g):
    """Error-corrected slope through 0 and its interval over studies. g: x, y, vx, vy, c, study (codes)."""
    x, y, vx, vy, c, s = g
    w = 1 / (vx + vy - 2 * c + SCATTER**2)
    a, b = w * (x * y - c), w * (x * x - vx)
    M = np.eye(s.max() + 1)[s].T                                                       # sums per study
    A, B, n = M @ a, M @ b, s.max() + 1
    est = A.sum() / B.sum()
    if n < 3:
        return est, np.nan, np.nan
    q = stats.t.ppf(.975, n - 1) ** 2
    q = n * q / (n - 1 + q)                                                            # t test on the study sums A - k B, written with their raw squares
    p2, p1, p0 = B.sum() ** 2 - q * (B @ B), -2 * (A.sum() * B.sum() - q * (A @ B)), A.sum() ** 2 - q * (A @ A)       # (sum A - k sum B)^2 <= q sum (A - k B)^2
    d = p1**2 - 4 * p2 * p0
    if p2 <= 0 or d < 0:
        return est, -np.inf, np.inf
    return est, (-p1 - np.sqrt(d)) / (2 * p2), (-p1 + np.sqrt(d)) / (2 * p2)


def from_errors(g):
    """Interval of the slope from the measured errors, plus the scatter of the arms around the line (moments)."""
    x, y, vx, vy, c, _ = g
    w = 1 / (vx + vy - 2 * c + SCATTER**2)
    A, B = np.sum(w * (x * y - c)), np.sum(w * (x * x - vx))
    k = A / B
    t2 = max(np.sum(w * ((y - k * x) ** 2 - (vy + k * k * vx - 2 * k * c))) / w.sum(), 0)
    m = np.maximum(x * x - vx, 0) + vx                                                 # true shift squared + error
    V0, V1, V2 = np.sum(w**2 * (m * (vy + t2) + c**2)), -2 * np.sum(w**2 * c * (m + vx)), np.sum(w**2 * vx * (m + vx))
    z = stats.chi2.ppf(.95, 1)                                                         # (A - k B)^2 <= z (V0 + V1 k + V2 k^2)
    p2, p1, p0 = B * B - z * V2, -2 * A * B - z * V1, A * A - z * V0
    d = p1**2 - 4 * p2 * p0
    if p2 <= 0 or d < 0:
        return -np.inf, np.inf, np.sqrt(t2)
    return (-p1 - np.sqrt(d)) / (2 * p2), (-p1 + np.sqrt(d)) / (2 * p2), np.sqrt(t2)


def columns(g):
    return g.clock_moves_h.to_numpy(), g.outputs_move_h.to_numpy(), g.var_x.to_numpy(), g.var_y.to_numpy(), g["cov"].to_numpy(), pd.factorize(g.study)[0]


def check(g, rng, n=4000):
    """Simulated arms: true clock shifts of the measured spread, outputs move `k` hours per hour, measured errors."""
    x, _, vx, vy, c, s = columns(g)
    size = np.sqrt(max(np.mean(x**2 - vx), .05))
    L = np.array([np.linalg.cholesky(np.array([[a, d], [d, b]]) + 1e-9 * np.eye(2)) for a, b, d in zip(vx, vy, c)])
    rows = []
    for k in (0, .5, 1):
        E, F, plain = [], [], []
        for _ in range(n):
            u = rng.normal(0, size, len(x))
            e = np.einsum("ijk,ik->ij", L, rng.normal(size=(len(x), 2)))
            X, Y = u + e[:, 0], k * u + rng.normal(0, SCATTER, len(x)) + e[:, 1]
            E.append(slope((X, Y, vx, vy, c, s)))
            F.append(from_errors((X, Y, vx, vy, c, s))[:2])
            plain.append(np.sum(X * Y) / np.sum(X * X))
        E, F = np.array(E), np.array(F)
        rows.append(dict(true_slope=k, arms=len(x), spread_of_true_shifts_h=size, median_estimate=np.median(E[:, 0]), plain_slope=np.median(plain), covered=np.mean((F[:, 0] <= k) & (F[:, 1] >= k)),
                         excludes_0=np.mean((F[:, 0] > 0) | (F[:, 1] < 0)), excludes_1=np.mean((F[:, 0] > 1) | (F[:, 1] < 1)), covered_study=np.mean((E[:, 1] <= k) & (E[:, 2] >= k))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    P = S.layers()
    L = [dict(group=DISEASE if c["role"] == "disease" else MEAL_ORGAN, study=c["study"], organ=c["tissue"], bundle=c["bundle"], what=c["name"], case=c["case"], control=c["control"], scale=None)
         for c in MOUSE if c["role"] == "disease" or "day-fed" in c["name"]]
    L += [dict(group=ALONE, study=c["study"], organ=c["organ"], bundle=c["bundle"], what=c["case"], case=c["case"], control=c["control"], scale=SCALE_598.get(c["bundle"])) for c in ARMS_598 if c["kind"] == "clock here only"]
    L += [dict(group=LIGHT if c["pool"] else MEAL_ORGAN, study=c["study"], organ=c["organ"], bundle=c["bundle"], what=c["disturbance"], case=c["case"], control=c["control"], scale=D.SCALE.get(c["bundle"]))
          for c in D.ARMS if (c["pool"] and "constant light" not in c["disturbance"] and "work" not in c["disturbance"]) or c["role"] == "food by day"]
    B = sorted({(c["bundle"], c["organ"] or "", c["scale"] or "") for c in L})
    need = {b: sorted({c[k] for c in L if (c["bundle"], c["organ"] or "", c["scale"] or "") == b for k in ("case", "control")}) for b in B}
    R = dict(zip(B, Parallel(a.jobs)(delayed(S.arms_of)(b[0], b[1] or None, P, need[b], 700 + i, b[2] or None) for i, b in enumerate(B))))
    print(len(B), "bundles read", flush=True)
    rows = [r for c in L for r in from_arms(R[c["bundle"], c["organ"] or "", c["scale"] or ""], c["group"], c["study"], c["organ"], c["what"], c["case"], c["control"])] + meals(P)
    K = pd.DataFrame(rows)
    K.to_csv(OUT / "hour_for_hour_cases.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200, "display.max_colwidth", 58)
    print(K.drop(columns=["var_x", "var_y", "cov"]).sort_values(["group", "layer", "clock_moves_h"]).round(2).to_string(index=False))
    out, sim, rng = [], [], np.random.default_rng([602, 7])
    for (group, v), g in K.groupby(["group", "layer"]):
        x, y, vx, *_ = columns(g)
        e, slo, shi = slope(columns(g))
        lo, hi, scatter = from_errors(columns(g))
        big = g.drop(g.clock_moves_h.abs().idxmax())
        out.append(dict(group=group, layer=v, arms=len(g), studies=g.study.nunique(), largest_clock_move_h=np.abs(x).max(), median_clock_move_h=np.median(np.abs(x)), slope=e, lo=lo, hi=hi, scatter_h=scatter, study_lo=slo, study_hi=shi, plain_slope=np.sum(x * y) / np.sum(x * x),
                        without_largest=slope(columns(big))[0] if len(big) > 1 else np.nan, without_largest_lo=from_errors(columns(big))[0] if len(big) > 1 else np.nan, without_largest_hi=from_errors(columns(big))[1] if len(big) > 1 else np.nan))
        if group in (DISEASE, LIGHT, ALONE):
            sim += [dict(group=group, layer=v, **r) for r in check(g, rng)]
    Q, C = pd.DataFrame(out), pd.DataFrame(sim)
    Q.to_csv(OUT / "hour_for_hour.csv", index=False)
    C.to_csv(OUT / "hour_for_hour_check.csv", index=False)
    print(Q.round(2).to_string(index=False))
    print(C.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
