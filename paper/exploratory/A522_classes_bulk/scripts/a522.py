"""A522: do the cancer-cell classes predict bulk pairing at equal purity? Registered in docs/registered_experiments.md
(A522). Reads A513 classes, A138 / A401 bulk pairing, TCGA purity and A401 cancer-cell loudness.

    python a522.py      -> output/{units.csv, tests.csv, signs.csv}
"""
from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
EXP = HERE.parents[1]
A513 = EXP / "A513_cancer_classes/output/classes.csv"
PAIR138 = EXP / "A138_cancer_estimability/output/h138_8/per_cancer.csv"
PAIR401 = EXP / "A401_cancer_timekeeping/output/power/bulk_pairing_added.csv"
PURITY = EXP / "A401_cancer_timekeeping/output/power/purity.csv"
D401 = EXP / "A401_cancer_timekeeping/output/score/d401.csv"
SEED = 522


def partial_rho(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    Z = np.column_stack([np.ones(len(rz)), rz])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return float(np.corrcoef(ex, ey)[0, 1])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cl = pd.read_csv(A513).set_index("cancer")
    p138 = pd.read_csv(PAIR138).set_index("cancer")
    p401 = pd.read_csv(PAIR401).set_index("project")
    pairing = pd.concat([p138.statistic_all_pairs, p401[p401.kind == "added"].statistic])
    D = p138.D
    pur = pd.read_csv(PURITY).set_index("cancer").median_purity
    d = pd.read_csv(D401)
    L = d[d.readout.astype(str) == "14"].set_index("cancer").A_mal
    u = cl[cl.gate.astype(bool)].join(pairing.rename("pairing"), how="inner")
    u = u.assign(purity=pur.reindex(u.index), L=L.reindex(u.index))
    u = u[u.purity.notna()]
    u = u.rename(columns={"coupling": "c_mal", "anchor_median_c": "c_str"})
    n = len(u)
    obs = partial_rho(u.c_mal, u.pairing, u.purity)
    if n <= 10:
        null = np.array([partial_rho(u.c_mal.to_numpy()[list(p)], u.pairing, u.purity)
                         for p in itertools.permutations(range(n))])
    else:
        rng = np.random.default_rng(SEED)
        null = np.array([partial_rho(rng.permutation(u.c_mal.to_numpy()), u.pairing, u.purity) for _ in range(100_000)])
    p = float(np.mean(null >= obs - 1e-12))
    raw = spearmanr(u.c_mal, u.pairing)[0]
    # forward model (descriptive)
    pp, Lw = u.purity, u.L
    P = (pp * Lw * u.c_mal + (1 - pp) * u.c_str) / (pp * Lw + (1 - pp))
    u["P_forward"] = P
    ok = P.notna()
    fwd = spearmanr(P[ok], u.pairing[ok])[0] if ok.sum() >= 4 else np.nan
    signs = []
    for c in ("PRAD", "KIRC", "LIHC", "THCA", "LUAD"):
        if c in u.index and np.isfinite(u.loc[c, "c_str"]):
            pred = np.sign(u.loc[c, "c_str"] - u.loc[c, "c_mal"])
            signs.append(dict(cancer=c, D_low_minus_high=D.get(c, np.nan), c_mal=u.loc[c, "c_mal"], c_str=u.loc[c, "c_str"],
                              predicted_sign=pred, agrees=bool(pred == np.sign(D.get(c, np.nan)))))
        else:
            signs.append(dict(cancer=c, D_low_minus_high=D.get(c, np.nan), c_mal=u.c_mal.get(c, np.nan),
                              c_str=np.nan, predicted_sign=np.nan, agrees=np.nan))
    u[["n", "class", "c_mal", "coupling_hi", "c_str", "pairing", "purity", "L", "P_forward"]].to_csv(OUT / "units.csv")
    pd.DataFrame(signs).to_csv(OUT / "signs.csv", index=False)
    by_class = u.groupby("class").pairing.agg(["count", "mean"]).reset_index()
    by_class.to_csv(OUT / "by_class.csv", index=False)
    t = pd.DataFrame([dict(n_cancers=n, partial_rho=obs, p_exact_one_sided=p, decidable=n >= 8, rho_raw=raw,
                           forward_rho=fwd, forward_n=int(ok.sum()),
                           H522_1=("PASS" if p < 0.05 else "FAIL") if n >= 8 else "descriptive")])
    t.to_csv(OUT / "tests.csv", index=False)
    print(u[["n", "class", "c_mal", "c_str", "pairing", "purity", "L", "P_forward"]].round(3).to_string())
    print(t.round(4).to_string(index=False)); print(pd.DataFrame(signs).round(3).to_string(index=False)); print(by_class)


if __name__ == "__main__":
    main()
