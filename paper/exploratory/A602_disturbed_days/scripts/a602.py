"""A602 (registered in paper/docs/registered_experiments.md): rodents whose day was disturbed (shifted light cycles, work at rest time, constant light): does the
misalignment sit between an organ's clock and its outputs, or between the organ and the day?

Reading of A592 / A598 (`a598.arms_of`): daily amplitude of the clock, of the outputs shared between organs and of the organ's own outputs, learned in other mice.
Disturbed / undisturbed arm of the same study: clock kept and moved; kappa = outputs kept / clock kept; hours by which outputs leave their clock (+: ahead).

    python a602.py [--jobs 8]      # ../output/{arms,pooled,tests}.csv
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A598_clock_in_one_organ/scripts")]
import a598 as S  # noqa: E402  (sets the other paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from scipy import stats  # noqa: E402
from series602 import ARMS, MORE_598, SCALE  # noqa: E402

import timed as T  # noqa: E402

OUT = HERE.parents[1] / "output"
H = 12 / np.pi


def about(b, e):
    """Resampled angles around the estimate, in hours."""
    return float(T.hours_of(e)) + np.angle(b / e) * H


def one(r, w, c):
    """Every reading of one arm against its undisturbed arm."""
    ck, bc = r["est"]["clock"] / w["est"]["clock"], r["boot"]["clock"] / w["boot"]["clock"]
    q = lambda v: tuple(np.quantile(v, [.025, .975]))                                  # noqa: E731
    two = lambda v, x: 2 * min((1 + np.sum(v <= x)) / (1 + len(v)), (1 + np.sum(v >= x)) / (1 + len(v)))          # noqa: E731
    sh = about(bc, ck)
    o = {x: c[x] for x in ("study", "organ", "disturbance", "role", "case", "control", "pool")} | dict(n_case=r["n"], n_control=w["n"], hours=r["hours"], snr_case=S.snr(r, "clock"), snr_control=S.snr(w, "clock"), clock_kept=abs(ck), clock_lo=q(abs(bc))[0], clock_hi=q(abs(bc))[1],
                                                                                          clock_moves_h=float(T.hours_of(ck)), moves_lo=q(sh)[0], moves_hi=q(sh)[1], p_kept=two(abs(bc), 1), p_moves=two(sh, 0))
    o["readable"] = min(o["snr_case"], o["snr_control"]) >= S.MIN_SNR
    draws = {}
    for v in S.LAYERS:
        if v in r["est"] and S.snr(w, v) >= S.MIN_SNR:
            k, b = r["est"][v] / w["est"][v] / ck, r["boot"][v] / w["boot"][v] / bc
            d = about(b, k)
            seen = S.snr(r, v) >= S.MIN_SNR                                            # an hour needs outputs that are seen in the disturbed arm
            o |= {f"{v}_kappa": abs(k), f"{v}_lo": q(abs(b))[0], f"{v}_hi": q(abs(b))[1], f"{v}_se": float(np.std(np.log(abs(b)))), f"{v}_leaves_h": float(T.hours_of(k)), f"{v}_leaves_lo": q(d)[0], f"{v}_leaves_hi": q(d)[1], f"{v}_leaves_se": float(np.std(d)), f"{v}_seen": seen,
                  f"{v}_kept": abs(k * ck), f"{v}_moves_h": float(T.hours_of(k * ck))}
    return o


def pooled(Q):
    rows = []
    for v in S.LAYERS:
        if f"{v}_kappa" not in Q:
            continue
        g = Q[Q.readable & Q.pool & Q[f"{v}_kappa"].notna()]
        for what, e, se, sel in (("outputs / clock", np.log(g[f"{v}_kappa"]), g[f"{v}_se"], slice(None)), ("hours outputs leave the clock", g[f"{v}_leaves_h"], g[f"{v}_leaves_se"], g[f"{v}_seen"].astype(bool))):
            t = pd.DataFrame(dict(study=g.study, organ=g.organ, e=e, se=se))[sel].groupby(["study", "organ"], dropna=False).mean()
            if len(t):
                p = S.pool(t.e, t.se)
                f = np.exp if what == "outputs / clock" else (lambda x: x)
                rows.append(dict(layer=v, what=what, studies=len(t), arms=int(len(g[sel]) if not isinstance(sel, slice) else len(g)), estimate=f(p["estimate"]), lo=f(p["lo"]), hi=f(p["hi"])))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    P = S.layers()
    more = [S.row(S.arms_of(c["bundle"], c["organ"], P, [c["case"], c["control"]], 650 + i), c) for i, c in enumerate(MORE_598)]
    pd.DataFrame(more).to_csv(OUT / "more_598.csv", index=False)
    B = sorted({c["bundle"] for c in ARMS})
    organ = {c["bundle"]: c["organ"] for c in ARMS}
    need = {b: sorted({c[k] for c in ARMS if c["bundle"] == b for k in ("case", "control")}) for b in B}
    R = dict(zip(B, Parallel(a.jobs)(delayed(S.arms_of)(b, organ[b], P, need[b], 600 + i, SCALE.get(b)) for i, b in enumerate(B))))
    Q = pd.DataFrame([one(R[c["bundle"]][c["case"]], R[c["bundle"]][c["control"]], c) for c in ARMS])
    Q.to_csv(OUT / "arms.csv", index=False)
    M = pooled(Q)
    M.to_csv(OUT / "pooled.csv", index=False)
    g = Q[Q.readable & Q.pool]
    p = np.minimum(1, 2 * np.minimum(g.p_kept, g.p_moves))                             # clock quieter / louder or moved
    changed = int(np.sum(stats.false_discovery_control(p, method="bh") <= .05)), int((np.sort(p) <= .05 / np.arange(len(p), 0, -1)).cumprod().sum())
    get = lambda v, w: M[(M.layer == v) & (M.what == w)].iloc[0] if len(M[(M.layer == v) & (M.what == w)]) else None          # noqa: E731
    t = []
    for v in S.LAYERS:
        x, k = get(v, "hours outputs leave the clock"), get(v, "outputs / clock")
        if x is not None:
            t.append(dict(test="H602.1", layer=v, estimate=x.estimate, lo=x.lo, hi=x.hi, studies=x.studies, passed=bool(x.lo > -2 and x.hi < 2)))
            t.append(dict(test="H602.2", layer=v, estimate=k.estimate, lo=k.lo, hi=k.hi, studies=k.studies, passed=bool(k.lo > .8)))
    t.append(dict(test="H602.3", layer="clock", estimate=changed[1] / max(len(g), 1), studies=g.groupby(["study", "organ"], dropna=False).ngroups, passed=bool(changed[1] >= len(g) / 2), note=f"{changed[1]} of {len(g)} contrasts after Holm"))
    t = pd.DataFrame(t)
    t.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 60, "display.max_rows", 200)
    print(Q[["study", "organ", "role", "case", "n_case", "hours", "snr_control", "snr_case", "clock_kept", "clock_lo", "clock_hi", "clock_moves_h", "moves_lo", "moves_hi", "readable", "pool"]].round(2).to_string(index=False))
    print(Q[["study", "organ", "case"] + [f"{v}_{x}" for v in S.LAYERS for x in ("kappa", "lo", "hi", "leaves_h", "leaves_lo", "leaves_hi", "moves_h") if f"{v}_{x}" in Q]].round(2).to_string(index=False))
    print(M.round(2).to_string(index=False))
    print(t.round(3).to_string(index=False))
    print("three more series read as A598\n", pd.DataFrame(more).round(2).T.to_string())


if __name__ == "__main__":
    main()
