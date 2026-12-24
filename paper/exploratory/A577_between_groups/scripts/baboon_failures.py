"""A577, post hoc: why do 11 of 63 baboon organs fail LR'? Per organ: LR', the timed gain on the reference (its size, and
p against 999 shuffles of the hours), and the error of the untimed offset against the timed one (one common shift removed).
Second: LR' in the sheep organs at 12 animals (20 random draws from the largest project) against all animals.
Outputs: output/baboon_failures.csv, output/sheep_at_12.csv."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER), str(PAPER / "results/figure_1/scripts/species"), str(PAPER / "results/figure_1/scripts")]
import numpy as np, pandas as pd  # noqa: E402,E401
from joblib import Parallel, delayed  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync._core.pattern import likelihood_test  # noqa: E402
from common import data  # noqa: E402
from common.paths import DATA  # noqa: E402
OUT, WF = HERE.parents[1] / "output", cs.gtex()
G = list(WF.genes)
E = np.asarray(WF.amp) * np.exp(1j * np.asarray(WF.psi))


def gain(y, th):
    """Least-squares complex gain of the reference on centred log fractions, given the hours; share of variance."""
    y = y - y.mean(0)
    y = y - y.mean(1, keepdims=True)
    e = E - E.mean()
    X = np.stack([np.real(np.outer(np.exp(-1j * th), e)).ravel(), np.imag(np.outer(np.exp(-1j * th), e)).ravel()], 1)
    b, *_ = np.linalg.lstsq(X, y.ravel(), rcond=None)
    return np.hypot(*b), ((X @ b) ** 2).sum() / (y ** 2).sum()


def baboon(i, k, t, zt):
    rng = np.random.default_rng([5776, i])
    y = np.log((t[G].to_numpy(float) + .5) / t.depth.to_numpy(float)[:, None])
    th = zt.reindex(t.donor).to_numpy(float) * 2 * np.pi / 24
    g, r2 = gain(y, th)
    null = [gain(y, rng.permutation(th))[0] for _ in range(999)]
    return dict(tissue=k, timed_size=g, timed_share=r2, p_timed=(1 + sum(x >= g for x in null)) / 1000)


def sheep(i, k, t):
    rng = np.random.default_rng([5777, i])
    big = t[t.stratum == t.stratum.value_counts().index[0]]
    if len(big) < 15:
        return dict(organ=k)
    hit = []
    for _ in range(20):
        s = big.iloc[rng.choice(len(big), 12, replace=False)].reset_index(drop=True)
        try:
            hit.append(likelihood_test(s, WF, 199, rng)["p"] < .05)
        except ValueError:
            pass
    return dict(organ=k, n=len(big), passed_at_12=np.mean(hit))


if __name__ == "__main__":
    pb, donors = data.load("baboon")
    zt = donors.zt.astype(float)
    d = pd.DataFrame(Parallel(8)(delayed(baboon)(i, k, t, zt) for i, (k, t) in enumerate(pb.groupby("compartment")))).set_index("tissue")
    a = pd.read_csv(PAPER / "results/figure_1/output/species/a36_tissues.csv").set_index("tissue")
    d = d.join(a[["neural", "offset_h", "coupling", "amplitude", "timed_phase"]]).join(pd.read_csv(OUT / "baboon_lr.csv").set_index("organ")[["p"]].rename(columns=dict(p="p_LR")))
    e = np.exp(1j * (d.offset_h * 2 * np.pi / 24 - d.timed_phase))
    e = e / np.exp(1j * np.angle(e.mean()))
    d["error_h"] = np.abs(np.angle(e)) * 24 / (2 * np.pi)
    d["passes"] = d.p_LR < .05
    d.to_csv(OUT / "baboon_failures.csv")
    print(d[~d.passes].round(3).to_string())
    print(d.groupby(["passes", "neural"])[["timed_size", "timed_share", "coupling", "amplitude", "error_h"]].median().round(2), d.groupby(["passes", "neural"]).size(), d.groupby("passes").p_timed.apply(lambda x: (x < .05).mean()), d.groupby("passes").error_h.describe().round(2), d[["error_h", "timed_size", "timed_share", "p_LR"]].corr("spearman").round(2), sep="\n")
    s = pd.read_parquet(DATA / "derived/A263/sheep_genomewide.parquet", columns=["donor", "compartment", "stratum", "depth", *G])
    s = pd.DataFrame(Parallel(8)(delayed(sheep)(i, k, t) for i, (k, t) in enumerate(s.groupby("compartment"))))
    full = pd.read_csv(OUT / "animals_atlases.csv").query("source=='sheep'").set_index("compartment")
    s["pattern_all"], s["label"] = s.organ.map(full.pattern), s.organ.map(full.label)
    s.to_csv(OUT / "sheep_at_12.csv", index=False)
    print(s.dropna().round(2).to_string()); print(s.dropna().groupby("label").passed_at_12.agg(["mean", "size"]))
