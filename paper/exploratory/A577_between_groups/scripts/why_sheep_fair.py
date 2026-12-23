"""A577, post hoc diagnostic 5: why_sheep_waveform.py with a fair rival. The separate-programmes model also learns its
gene amplitudes on the same training animals and takes its groups from the learned peaks (CRY2 moves with the morning
genes in sheep). Control: evening genes of the scored animals taken from other animals of the same project (20 draws).

    python why_sheep_fair.py      -> output/why_sheep_fair.csv
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np, pandas as pd  # noqa: E402,E401
from joblib import Parallel, delayed  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
from clocksync._core import arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATA  # noqa: E402
from why_sheep import AMP, OUT, G  # noqa: E402
from why_sheep_waveform import ONE, cov, learn, prepared  # noqa: E402


def rival_amplitudes(Cs, morning):
    B = np.stack(Cs)
    def loss(x):
        a = AMP * np.exp(x)
        return -arms._fit(B, np.column_stack([a * morning, a * ~morning, ONE]), arms.RIVAL, 1)[0].mean() * 60 + .5 * ((x / .5) ** 2).sum()
    old, arms.ITERATIONS = arms.ITERATIONS, 60
    r = minimize(loss, np.zeros(14), method="L-BFGS-B", options=dict(maxiter=60, eps=1e-3))
    arms.ITERATIONS = old
    return AMP * np.exp(r.x)


def fold(P, lab, half):
    limit_threads(1)
    rng = np.random.default_rng([5775, half])
    test = sorted({x for p in P for x in p[3]})[half::2]
    train = {k: cov(y, st, ~np.isin(d, test))[0] for k, y, st, d in P if lab[k] == "clock"}
    train = {k: c for k, c in train.items() if c is not None}
    psi, amp = learn(list(train.values()))
    morning = np.mod(psi * arms.HOURS, 24) < arms.MORNING_BEFORE
    ramp = rival_amplitudes(list(train.values()), morning)
    clock = np.column_stack([amp * np.cos(psi), amp * np.sin(psi), ONE]); rival = np.column_stack([ramp * morning, ramp * ~morning, ONE])
    T = lambda C, f: arms._fit(C, clock, arms.CLOCK, f)[0] - arms._fit(C, rival, arms.RIVAL, f)[0]  # noqa: E731
    rows = []
    for k, y, st, d in P:
        keep = np.isin(d, test)
        C, f = cov(y, st, keep)
        if C is None:
            continue
        z, s = y[keep], st[keep]
        U = [cov(u, s, np.ones(len(s), bool))[0] for u in arms._unlinked(z, s, morning, 20, rng)]
        u = T(np.stack(U), f)
        rows.append(dict(organ=k, label=lab[k], fold=half, f=f, T=float(T(C[None], f)[0]), unlinked_mean=u.mean(), unlinked_max=u.max(), unlinked_pos=(u > 0).mean()))
    return rows, dict(fold=half, morning=[g for g, m in zip(G, morning) if m])


if __name__ == "__main__":
    pb = pd.read_parquet(DATA / "derived/A263/sheep_genomewide.parquet")
    lab = pd.read_csv(OUT / "animals_atlases.csv").query("source=='sheep'").set_index("compartment").label
    P = Parallel(8)(delayed(prepared)(k, t.reset_index(drop=True)) for k, t in pb.groupby("compartment"))
    got = Parallel(2)(delayed(fold)(P, lab, h) for h in (0, 1))
    print([m for _, m in got])
    d = pd.DataFrame([r for x, _ in got for r in x]); d.to_csv(OUT / "why_sheep_fair.csv", index=False)
    s = d.groupby(["label", "organ"]).agg(f=("f", "sum"), T=("T", "sum"), folds=("T", "size"), both_positive=("T", lambda x: (x > 0).all()), unlinked_mean=("unlinked_mean", "sum"), unlinked_pos=("unlinked_pos", "mean"))
    print(s.round(2).to_string()); print(s["T"].gt(0).groupby("label").agg(["sum", "size"]))
