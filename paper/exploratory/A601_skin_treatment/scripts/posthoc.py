"""A601, after its results (POST HOC): the link also rises in the arms without an effective drug. Placebo and vehicle alone; drug against placebo inside the
trials that have both; responders against non-responders.

    python posthoc.py [--jobs 10]      # ../output/{placebo,responders}.csv"""
import argparse
import warnings
from multiprocessing import Pool

import a601 as M  # sets the paths
import numpy as np
import pandas as pd

A, K, R, U, OUT = M.A, M.K, M.R, M.U, M.OUT
LES = "skin lesional"


def by_week(w):
    return lambda m: np.isclose(pd.to_numeric(m.week, errors="coerce"), w)


def tp(t):
    return lambda m: (m.timepoint == t).to_numpy()


# bundle, class, visit, drug arm (regular expression), does the drug work in this disease, tissue of the drug arm, tissue of the placebo arm
TRIALS = [
    ("tx_skin_gse117468", "psoriasis", tp("week 12"), "brodalumab|ustekinumab", True), ("tx_skin_gse201827", "psoriasis", tp("week 12"), "secukinumab", True),
    ("c601_gse136757", "psoriasis", by_week(4), "pf-", True), ("c601_gse283313", "psoriasis", by_week(12), "roflumilast", True),
    ("tx_skin_gse130588", "atopic dermatitis", tp("week 4"), "dupilumab", True), ("tx_skin_gse133477", "atopic dermatitis", tp("day 15"), "crisaborole", True),
    ("c601_gse133385", "atopic dermatitis", by_week(29 / 7 + 0), "^40|^80", True), ("tx_skin_gse99802", "atopic dermatitis", tp("week 12"), "fezakinumab", False),
    ("tx_skin_gse140684", "atopic dermatitis", tp("week 16"), "ustekinumab", False), ("c601_gse137430", "atopic dermatitis", by_week(16), "secukinumab", False),
]


def contrast(b, cls, visit, arm, name, extra=None):
    def g(when):
        def f(m):
            k = m.tissue.astype(str).str.startswith(LES) & m.treatment.astype(str).str.contains(arm, case=False, regex=True)
            if extra is not None:
                k &= extra(m)
            return k.to_numpy() & when(m)
        return f
    return K.TX(name, cls, b, dict(case=g(visit), control=g(lambda m: m.timepoint.isin(["baseline", "m0"]).to_numpy())), name, gtex=K.SKIN)


def run(L, jobs):
    out = {}
    for axes, reading in ((10, "cell mix removed"), (0, "as measured")):
        U._T[:] = [("a601", c, p, axes) for c in L for p in ("shared", "tissue")]
        with Pool(jobs) as pl:
            for r in pl.map(U.terms, range(len(U._T)), chunksize=1):
                if r:
                    out[r["name"], r["programme"], reading] = r
    return out


def draws(S):
    w = np.array([1 / (1 / r["n_case"] + 1 / r["n_control"]) / max(r["s"].mean(), 1e-9) for r in S])
    return M.ratio(S, "boot"), w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=10)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    A._P.update(A.programmes())
    L = []
    for b, cls, visit, drug, works in TRIALS:
        if b == "c601_gse133385":
            visit = by_week(R.visit(R.meta(b))[0])
        L += [contrast(b, cls, visit, "placebo|vehicle", f"{b} placebo"), contrast(b, cls, visit, drug, f"{b} drug")]
    resp = [("c601_gse106992", 12), ("c601_gse11903", 12), ("c601_gse69967", 12)]
    for b, w in resp:
        for v in ("responder", "non-responder"):
            L.append(contrast(b, "psoriasis", by_week(w), R.WORKS["psoriasis"], f"{b} {v}", lambda m, v=v: m.response == v))
    T = run(L, a.jobs)
    ok = lambda n, p, rd: T.get((n, p, rd)) if (n, p, rd) in T and min(T[n, p, rd]["rel"]) >= A.MIN_REL else None          # noqa: E731
    rows, rr = [], []
    for reading in ("cell mix removed", "as measured"):
        for prog, what in (("shared", "shared outputs"), ("tissue", "skin's own outputs")):
            for label, f in (("all trials", lambda t: True), ("psoriasis", lambda t: t[1] == "psoriasis"), ("drug works", lambda t: t[4]), ("drug does not work", lambda t: not t[4])):
                P = [(ok(f"{t[0]} placebo", prog, reading), ok(f"{t[0]} drug", prog, reading)) for t in TRIALS if f(t)]
                P = [x for x in P if x[0] and x[1]]
                if not P:
                    continue
                pl, dr = [x[0] for x in P], [x[1] for x in P]
                sp, sd = M.summary(pl), M.summary(dr)
                d = M.ratio(dr, "boot") - M.ratio(pl, "boot")
                rows.append(dict(reading=reading, what=what, trials=len(P), set=label, placebo_patients=sp["patients"], placebo_ratio=sp["ratio"], placebo_lo=sp["lo"], placebo_hi=sp["hi"], placebo_p=sp["p_up"], drug_patients=sd["patients"], drug_ratio=sd["ratio"], drug_lo=sd["lo"], drug_hi=sd["hi"], drug_p=sd["p_up"],
                                 drug_over_placebo=sd["ratio"] / sp["ratio"], over_lo=np.exp(np.quantile(d, .025)), over_hi=np.exp(np.quantile(d, .975))))
            for v in ("responder", "non-responder"):
                S = [x for x in (ok(f"{b} {v}", prog, reading) for b, _ in resp) if x and x["n_case"] >= 4]
                if S:
                    rr.append(dict(reading=reading, what=what, group=v, **M.summary(S)))
    P, Q = pd.DataFrame(rows), pd.DataFrame(rr)
    P.to_csv(OUT / "placebo.csv", index=False)
    Q.to_csv(OUT / "responders.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 40)
    print(P.round(2).to_string(index=False))
    print(Q.round(3).to_string(index=False))
    e = [dict(trial=k[0], reading=k[2], n=r["n_case"], rel_after=r["rel"][0], rel_before=r["rel"][1], ratio=M.summary([r])["ratio"]) for k, r in T.items() if k[1] == "shared"]
    print(pd.DataFrame(e).round(2).sort_values(["reading", "trial"]).to_string(index=False))


if __name__ == "__main__":
    main()
