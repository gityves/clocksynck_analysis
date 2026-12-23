"""A577, post hoc diagnostic 3: the mix of cell types in a sample, outlier samples and the size of the clock state.
Strata as the test (project). T of the arms test after regressing the clock genes, within strata, on marker scores of
six cell classes; the same with six scores of random genes as abundant and as variable as the markers (30 draws).

    python why_sheep_mix.py      -> output/why_sheep_mix.csv
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np, pandas as pd  # noqa: E402,E401
from joblib import Parallel, delayed  # noqa: E402
from clocksync._core import arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATA  # noqa: E402
from why_sheep import KEYS, OUT, WF, fit, G  # noqa: E402
MARKERS = dict(epithelium=["EPCAM", "KRT8", "KRT18", "CDH1"], squamous=["KRT5", "KRT14", "TP63", "DSP"],
               smooth_muscle=["MYH11", "DES", "ACTA2", "CNN1"], fibroblast=["COL1A1", "COL3A1", "DCN", "LUM"],
               immune=["PTPRC", "CD3E", "CD79A", "CORO1A"], endothelium=["PECAM1", "VWF", "CDH5", "EMCN"])
NEUTRAL = np.arange(len(G))


def adjusted(y, X, st):
    """y without what X explains (both centred within strata), and T with the columns' freedom paid."""
    y, X = arms._centred(y, st), arms._centred(X, st)
    q = np.linalg.qr(X)[0]
    r = y - q @ (q.T @ y)
    return fit(r, st, NEUTRAL)[0] * (len(y) - len(np.unique(st)) - q.shape[1]) / (len(y) - len(np.unique(st)))


def unit(i, name, t):
    limit_threads(1)
    rng, st = np.random.default_rng([5774, i]), arms._strata(t)
    others = [c for c in t.columns if c not in KEYS and pd.api.types.is_numeric_dtype(t[c]) and c not in G]
    off = arms.sample_offset(t, WF, others)
    y = arms._log_fractions(t, G) - off[:, None]
    T, (_, _, S) = fit(y, st, NEUTRAL)
    z = arms._centred(arms._log_fractions(t, others) - off[:, None], st)
    level, sd = arms._log_fractions(t, others).mean(0), z.std(0)
    pos = {g: k for k, g in enumerate(others)}
    use = [[pos[g] for g in v if g in pos] for v in MARKERS.values()]
    X = np.column_stack([z[:, u].mean(1) for u in use])
    cy = arms._centred(y, st)
    q = np.linalg.qr(X)[0]
    row = dict(organ=name, n=len(t), T=T, size=np.sqrt(np.trace(S[:2, :2]) / 2), mix_sd=X.std(0).mean(),
               explained=1 - ((cy - q @ (q.T @ cy)) ** 2).sum() / (cy ** 2).sum(), T_mix=adjusted(y, X, st))
    expressed = np.flatnonzero((t[others].to_numpy(float) >= 3).mean(0) >= .9)
    near = {k: expressed[np.argsort(((level[expressed] - level[k]) / level.std()) ** 2 + ((sd[expressed] - sd[k]) / sd.std()) ** 2)[:60]] for u in use for k in u}
    R = [adjusted(y, np.column_stack([z[:, [rng.choice(near[k]) for k in u]].mean(1) for u in use]), st) for _ in range(30)]
    row |= dict(random_T=np.median(R), random_q95=np.quantile(R, .95))
    # 10 % most unusual samples out (distance under a common covariance)
    d = np.einsum("ij,jk,ik->i", cy, np.linalg.pinv(np.cov(cy.T)), cy)
    k = d <= np.quantile(d, .9)
    k &= pd.Series(st).map(pd.Series(st[k]).value_counts()).fillna(0).to_numpy() >= 2
    return row | dict(T_trimmed=fit(y[k], st[k], NEUTRAL)[0])


if __name__ == "__main__":
    pb = pd.read_parquet(DATA / "derived/A263/sheep_genomewide.parquet")
    print("markers present", {k: [g for g in v if g in pb.columns] for k, v in MARKERS.items()})
    lab = pd.read_csv(OUT / "animals_atlases.csv").query("source=='sheep'").set_index("compartment").label
    d = pd.DataFrame(Parallel(10)(delayed(unit)(i, k, t.reset_index(drop=True)) for i, (k, t) in enumerate(pb.groupby("compartment"))))
    d["label"] = d.organ.map(lab)
    d.to_csv(OUT / "why_sheep_mix.csv", index=False)
    print(d.sort_values(["label", "T"]).round(2).to_string())
    print(d.groupby("label")[["n", "size", "explained", "mix_sd"]].median().round(3).to_string())
