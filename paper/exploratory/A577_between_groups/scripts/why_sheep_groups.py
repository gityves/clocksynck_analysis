"""A577, post hoc diagnostic 2: do groups inside a project (age, sex, breed) break the sheep clocks? The arms test and
LR' with strata = project, project x stage x sex x breed (groups of >= 3; smaller ones dropped), the same rows with
project strata, and the same rows with random groups of the same sizes (20 draws).

    python why_sheep_groups.py      -> output/why_sheep_groups.csv
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np, pandas as pd  # noqa: E402,E401
from joblib import Parallel, delayed  # noqa: E402
from clocksync._core import arms  # noqa: E402
from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATA  # noqa: E402
from why_sheep import KEYS, OUT, WF, fit, G  # noqa: E402
RAW = DATA / "farm_gtex/sheep/raw/SheepGTEx_v0.MetaData.xlsx"


def read(t, others, seed, full=True):
    off = arms.sample_offset(t, WF, others)
    if off is None:
        return dict(label="not read")
    if not full:
        return dict(T=fit(arms._log_fractions(t, G) - off[:, None], arms._strata(t), np.arange(len(G)))[0])
    rng = np.random.default_rng([5772, seed])
    a = arms.arms_test(t, WF, off, 199, rng)
    lr = likelihood_test(t, WF, 499, rng)["p"]
    return dict(T=a["T"], p_rival=a["p_rival"], p_tol=a["p_tolerant"], label="no pattern" if lr >= .05 else a["arms"])


def unit(i, name, t):
    limit_threads(1)
    others = [c for c in t.columns if c not in KEYS + ["group"] and pd.api.types.is_numeric_dtype(t[c])]
    row = dict(organ=name, n=len(t), projects=t.stratum.nunique(), before=read(t, others, i)["label"])
    k = t[t.groupby("group").group.transform("size") >= 3].reset_index(drop=True)
    row |= dict(n_kept=len(k), groups=k.group.nunique())
    if len(k) < 20:
        return row
    row |= {f"project_{a}": b for a, b in read(k, others, i).items()}
    row |= {f"group_{a}": b for a, b in read(k.assign(stratum=k.group), others, i).items()}
    rng, T = np.random.default_rng([5773, i]), []
    for _ in range(20):
        g = k.group.to_numpy().copy()
        for s in k.stratum.unique():
            j = np.flatnonzero(k.stratum == s)
            g[j] = g[rng.permutation(j)]
        T.append(read(k.assign(stratum=g), others, i, False)["T"])
    return row | dict(random_T=np.mean(T), random_q95=np.quantile(T, .95))


if __name__ == "__main__":
    m = pd.read_excel(RAW, sheet_name="Table S1", header=1)
    m = m[m.Filter == "pass"]
    print({c: m[c].nunique() for c in m.columns}, "\n", m.iloc[0].to_dict())
    c = ["Developmental stage (corrected)", "Sex (corrected)", "Breed (corrected)"]
    a = m.groupby("Individual")[c].first().astype(str).agg("|".join, axis=1)
    pb = pd.read_parquet(DATA / "derived/A263/sheep_genomewide.parquet")
    pb.insert(0, "group", pb.stratum + "|" + pb.donor.map(a).fillna("?"))
    print(pb.drop_duplicates(["donor", "group"]).groupby("stratum").group.value_counts().to_string())
    d = pd.DataFrame(Parallel(10)(delayed(unit)(i, k, t.reset_index(drop=True)) for i, (k, t) in enumerate(pb.groupby("compartment"))))
    d.to_csv(OUT / "why_sheep_groups.csv", index=False)
    print(d.round(3).to_string())
    print(pd.crosstab(d.project_label, d.group_label).to_string())
