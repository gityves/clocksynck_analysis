"""A598, POST HOC (2026-12-24): does a clock that is alone in the body still drive its organ's outputs? Swing kept by the outputs over the swing kept by
the organ's clock itself (kappa: 1 = the outputs lose only what their clock loses), and hours by which the outputs leave the clock.

    python lone_clock.py [--jobs 8]      # ../output/posthoc_lone_clock.csv
"""
import argparse

import a598 as S  # sets the paths
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from series598 import ARMS, SCALE

import timed as T

KINDS = ("clock here only", "clock here and in one other organ", "clock kept, feeding rhythm removed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    arms = [c for c in ARMS if c["kind"] in KINDS]
    B = sorted({c["bundle"] for c in arms})
    organ = {c["bundle"]: c["organ"] for c in arms}
    P = S.layers()
    R = dict(zip(B, Parallel(a.jobs)(delayed(S.arms_of)(b, organ[b], P, sorted({c[k] for c in arms if c["bundle"] == b for k in ("case", "control")}), i, SCALE.get(b)) for i, b in enumerate(B))))
    rows = []
    for c in arms:
        r, w = R[c["bundle"]][c["case"]], R[c["bundle"]][c["control"]]
        ck, bc = r["est"]["clock"] / w["est"]["clock"], r["boot"]["clock"] / w["boot"]["clock"]
        for v in S.LAYERS:
            if v in r["est"] and S.snr(r, "clock") >= 3:
                k, b = r["est"][v] / w["est"][v] / ck, r["boot"][v] / w["boot"][v] / bc
                d = np.angle(b / k)
                rows.append(dict({x: c[x] for x in ("study", "organ", "kind", "case")}, layer=v, clock_kept=abs(ck), clock_shift_h=float(T.hours_of(ck)), kappa=abs(k), lo=np.quantile(abs(b), .025), hi=np.quantile(abs(b), .975), se_log=np.std(np.log(abs(b))),
                                 leaves_h=float(T.hours_of(k)), leaves_lo=float(T.hours_of(k)) + np.quantile(d, .025) * 12 / np.pi, leaves_hi=float(T.hours_of(k)) + np.quantile(d, .975) * 12 / np.pi))
    Q = pd.DataFrame(rows)
    out = []
    for (kind, v), g in Q.groupby(["kind", "layer"]):
        s = g.groupby(["study", "organ"], dropna=False).apply(lambda d: pd.Series(dict(e=np.log(d.kappa).mean(), se=d.se_log.mean())), include_groups=False)
        p = S.pool(s.e, s.se)
        out.append(dict(kind=kind, layer=v, study="pooled", kappa=np.exp(p["estimate"]), lo=np.exp(p["lo"]), hi=np.exp(p["hi"]), n=p["n"]))
    Q = pd.concat([Q, pd.DataFrame(out)], ignore_index=True)
    Q.to_csv(S.OUT / "posthoc_lone_clock.csv", index=False)
    pd.set_option("display.width", 230)
    print(Q.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
