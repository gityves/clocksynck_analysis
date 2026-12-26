"""A623, beside the replication: two checks on the skin series read before (all values SEEN, descriptive).
1. Do they meet the paper's two pattern conditions as they stand since A577 (A571 used the rule before that)?  ../output/earlier_pattern.csv
2. How far does the weighting of the series move the delay with and without NR1D1?                              ../output/earlier_delay.csv

    python earlier_series.py"""
import a623 as X
import numpy as np
import pandas as pd

M, SERIES = X.M, ("psoriasis", "heldout", "atopic_dermatitis")


def patterns():
    rows = []
    for name in SERIES:
        P = X.Z.prepare(name)
        for i, skin in enumerate(X.SKINS):
            rows.append(dict(series=name, skin=skin, patients=sum(len(v[0]) for v in P["clock"]), **X.pattern(P["clock"], i, np.random.default_rng([X.SEED, 8, i]), 999)))
    return pd.DataFrame(rows)


def delays(n=2000):
    """90 % intervals from resampled patients. A347 weights: those behind the paper's 1.5 h (14 genes); stored for the discovery series only."""
    w = pd.read_csv(M.A.OUT / "score/per_series.csv").query("disease == 'psoriasis' and readout == '14'").set_index("series").weight
    rows = []
    for name in SERIES[:2]:
        data, rng = M.load(name), np.random.default_rng(1)
        picks = {k: rng.integers(0, len(v[0]), (n, len(v[0]))) for k, v in data.items()}
        for genes, wave in X.WAVES.items():
            p = X.states(data, wave)
            z = {k: (M.A.ccorr_one(v), np.array([M.A.ccorr_one(tuple(a[i] for a in v)) for i in picks[k]])) for k, v in p.items()}
            for label, u in (("patients", X.share(p)), *((("A347", (w / w.sum()).to_dict()),) if name == "psoriasis" else ())):
                o, b = (-np.angle(sum(u[k] * z[k][j] for k in p)) * X.Z.HRS for j in (0, 1))
                lo, hi = np.quantile(o + M.wrap(b - o), [.05, .95])
                rows.append(dict(series=name, genes=genes, weights=label, later_h=o, lo90=lo, hi90=hi, series_late=sum(-np.angle(v[0]) > 0 for v in z.values()), n_series=len(z)))
    return pd.DataFrame(rows)


def main():
    X.Z.limit_threads(1)
    for f, t in (("earlier_delay", delays()), ("earlier_pattern", patterns())):
        t.to_csv(X.OUT / f"{f}.csv", index=False)
        print(t.round(3).to_string(index=False), "\n", flush=True)


if __name__ == "__main__":
    main()
