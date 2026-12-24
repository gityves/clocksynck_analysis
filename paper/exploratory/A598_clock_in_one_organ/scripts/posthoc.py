"""A598, POST HOC (2026-12-24, after the registered tests): (a) size and place of what each arm keeps (modulus, hours), not only the part at the usual
place; (b) the same arms read with the human programmes (GTEx: outputs shared between tissues, the tissue's own), symbols matched, each on the wild
type's own hours; (c) do clock and body add up: kept by a lone clock + kept without the organ's clock.

    python posthoc.py [--jobs 8]      # ../output/posthoc_{arms,sum}.csv
"""
import argparse

import a598 as S  # sets the paths
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from series598 import ARMS, SCALE

import a582 as A
import timed as T
from common import clock_outputs as C

HUMAN = {"Liver": "Liver", "Muscle": "Muscle - Skeletal", "Heart": "Heart - Left Ventricle", "iWAT": "Adipose - Subcutaneous"}


def human_layers():
    P = A.programmes()
    sh = P["shared"]
    own = {m: C.restrict(P["tissue"][h], set(P["tissue"][h].genes) - set(sh.genes)) for m, h in HUMAN.items()}
    return own, sh


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    B = sorted({c["bundle"] for c in ARMS})
    organ = {c["bundle"]: c["organ"] for c in ARMS}
    need = {b: sorted({c[k] for c in ARMS if c["bundle"] == b for k in ("case", "control")}) for b in B}
    rows, K = [], []
    for name, P in (("mouse", S.layers()), ("human", human_layers())):
        R = dict(zip(B, Parallel(a.jobs)(delayed(S.arms_of)(b, organ[b], P, need[b], i, SCALE.get(b)) for i, b in enumerate(B))))
        for c in ARMS:
            r = R[c["bundle"]]
            k = S.row(r, c)
            K.append(dict(genes=name, **k))
            for v in S.LAYERS:
                if v in r[c["case"]]["est"]:
                    q = r[c["case"]]["est"][v] / r[c["control"]]["est"][v]
                    b = r[c["case"]]["boot"][v] / r[c["control"]]["boot"][v]
                    rows.append(dict(genes=name, layer=v, **{x: c[x] for x in ("study", "organ", "kind", "case")}, modulus=abs(q), lo=np.quantile(abs(b), .025), hi=np.quantile(abs(b), .975), shift_h=float(T.hours_of(q)),
                                     snr=S.snr(r[c["case"]], v), at_usual_place=k[f"{v}_kept"], readable=k["readable"]))
    M, K = pd.DataFrame(rows), pd.DataFrame(K)
    M.to_csv(S.OUT / "posthoc_arms.csv", index=False)
    pd.set_option("display.width", 260, "display.max_rows", 300)
    print(M[M.genes == "mouse"].drop(columns="genes").round(2).to_string(index=False))
    out = []
    for g in ("mouse", "human"):
        k = K[(K.genes == g) & K.readable]
        E = {}
        for kind in k.kind.unique():
            for v in S.LAYERS:
                q = k[(k.kind == kind) & k[f"{v}_kept"].notna()].groupby(["study", "organ"], dropna=False).agg(e=(f"{v}_kept", "mean"), se=(f"{v}_se", "mean"))
                if len(q):
                    E[kind, v] = S.pool(q.e, q.se)
                    out.append(dict(genes=g, kind=kind, layer=v, **E[kind, v]))
            q = k[(k.kind == kind) & k.difference.notna()].groupby(["study", "organ"], dropna=False).agg(e=("difference", "mean"), se=("diff_se", "mean"))
            if len(q):
                out.append(dict(genes=g, kind=kind, layer="shared - own", **S.pool(q.e, q.se)))
        for v in S.LAYERS:
            x, y = (E.get((z, v)) for z in ("clock here only", "clock missing here only"))
            if x and y:
                e, se = x["estimate"] + y["estimate"], np.hypot((x["hi"] - x["lo"]) / 3.92, (y["hi"] - y["lo"]) / 3.92)
                out.append(dict(genes=g, kind="lone clock + body without it", layer=v, n=x["n"] + y["n"], estimate=e, lo=e - 1.96 * se, hi=e + 1.96 * se))
    Q = pd.DataFrame(out)
    Q.to_csv(S.OUT / "posthoc_sum.csv", index=False)
    print(Q.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
