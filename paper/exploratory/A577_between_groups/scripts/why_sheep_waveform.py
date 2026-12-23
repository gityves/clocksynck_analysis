"""A577, post hoc diagnostic 4: is the human reference wrong for sheep? T of the arms test with gene peaks and
amplitudes learned from the sheep organs that read "clock" (even-numbered animals only) and scored in the other animals
of every organ, next to the human reference on the same animals. Learning starts from the human reference: gradient-free
maximum of the summed likelihood of the clock model over peaks and amplitudes, organs weighted equally.

    python why_sheep_waveform.py      -> output/why_sheep_waveform.csv, why_sheep_learned.csv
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
from why_sheep import AMP, HOUR, KEYS, OUT, PSI, WF, G  # noqa: E402
MORNING, ONE = HOUR < arms.MORNING_BEFORE, np.ones(len(G))


def prepared(name, t):
    limit_threads(1)
    off = arms.sample_offset(t, WF, [c for c in t.columns if c not in KEYS and pd.api.types.is_numeric_dtype(t[c])])
    return name, arms._log_fractions(t, G) - off[:, None], t.stratum.to_numpy(), t.donor.to_numpy()


def cov(y, st, keep):
    y, st = y[keep], st[keep]
    n = pd.Series(st).map(pd.Series(st).value_counts()).to_numpy() >= 2
    y, st = arms._centred(y[n], st[n]), st[n]
    f = len(y) - len(np.unique(st))
    return (y.T @ y / f, f) if f > 15 else (None, f)


def T(C, f, amp, psi):
    c = arms._fit(C[None], np.column_stack([amp * np.cos(psi), amp * np.sin(psi), ONE]), arms.CLOCK, f)[0][0]
    return float(c - arms._fit(C[None], np.column_stack([amp * MORNING, amp * ~MORNING, ONE]), arms.RIVAL, f)[0][0])


def learn(Cs):
    B = np.stack(Cs)
    def loss(x):  # weak pull to the reference (SD 3 h, 0.5 log), so unread genes stay
        psi, amp = PSI + x[:14], AMP * np.exp(x[14:])
        ll = arms._fit(B, np.column_stack([amp * np.cos(psi), amp * np.sin(psi), ONE]), arms.CLOCK, 1)[0].mean() * 60
        return -ll + .5 * ((x[:14] * arms.HOURS / 3) ** 2).sum() + .5 * ((x[14:] / .5) ** 2).sum()
    old, arms.ITERATIONS = arms.ITERATIONS, 60
    r = minimize(loss, np.zeros(28), method="L-BFGS-B", options=dict(maxiter=60, eps=1e-3))
    arms.ITERATIONS = old
    return PSI + r.x[:14], AMP * np.exp(r.x[14:])


def fold(P, lab, half):
    limit_threads(1)
    test = [c for *_, d in [(0, 0, 0, sorted({x for p in P for x in p[3]}))] for c in d][half::2]
    Cs = [cov(y, st, ~np.isin(d, test))[0] for k, y, st, d in P if lab[k] == "clock"]
    psi, amp = learn([c for c in Cs if c is not None])
    rows = []
    for k, y, st, d in P:
        C, f = cov(y, st, np.isin(d, test))
        if C is not None:
            rows.append(dict(organ=k, label=lab[k], fold=half, f=f, human=T(C, f, AMP, PSI), sheep=T(C, f, amp, psi)))
    return rows, pd.DataFrame(dict(gene=G, fold=half, human_h=HOUR, sheep_h=np.mod(psi * arms.HOURS, 24), human_amp=AMP, sheep_amp=amp))


if __name__ == "__main__":
    pb = pd.read_parquet(DATA / "derived/A263/sheep_genomewide.parquet")
    lab = pd.read_csv(OUT / "animals_atlases.csv").query("source=='sheep'").set_index("compartment").label
    P = Parallel(8)(delayed(prepared)(k, t.reset_index(drop=True)) for k, t in pb.groupby("compartment"))
    got = Parallel(2)(delayed(fold)(P, lab, h) for h in (0, 1))
    d, w = pd.DataFrame([r for x, _ in got for r in x]), pd.concat([x for _, x in got])
    d.to_csv(OUT / "why_sheep_waveform.csv", index=False); w.to_csv(OUT / "why_sheep_learned.csv", index=False)
    print(w.round(2).to_string())
    s = d.groupby(["label", "organ"])[["f", "human", "sheep"]].sum()
    print(s.round(1).to_string()); print((s[["human", "sheep"]] > 0).groupby("label").agg(["sum", "size"]))
