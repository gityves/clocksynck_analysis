"""A587 (registered in paper/docs/registered_experiments.md): outputs against their clock in people whose behaviour or meals were moved.

    python a587.py      # ../output/{nightshift,window,early_late}.csv
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER), str(PAPER / "exploratory/A582_disease_outputs/scripts"), str(PAPER / "exploratory/A257_nightshift_muscle/scripts"), str(PAPER / "exploratory/scouts_2026-11-15/T1_nightshift")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a582 as A  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS, Waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_BOOT = 587, 200, 2000


def muscle_programme() -> Waveform:
    """The 100 clearest daily genes of healthy muscle over 24 h (GSE108539), outside the excluded lists."""
    from scout_t1 import reference
    r = reference()
    r = r[~r.gene.isin(C.EXCLUDED)].sort_values("p").head(100)
    print("muscle programme: largest p", r.p.max(), "median amplitude (log2)", round(r.amp.median(), 2))
    return Waveform(tuple(r.gene), r.amp.to_numpy(float) * np.log(2), r.acro_h.to_numpy(float) * C.W24, name="living muscle")


def nightshift(programmes):
    from compute_a257 import load
    smp, y = load()
    X = C.Expression.from_log2(y / np.log(2.0))
    case, man = (smp.cond == "mis").to_numpy(), smp.subjectid.to_numpy()
    lab = np.array([f"{c}" for c in case])
    rows = []
    for j, w in enumerate(programmes):
        w = C.restrict(w, X.level.index)
        S = C.scores(X, C.CLOCK, [w, *C.matched_programmes(X, w, N_SETS, [SEED, j])], lab)
        b = C.baseline(S, ~case, rng=[SEED, j, 1])
        r = C.contrast(S, case, None, 2000, N_BOOT, [SEED, j, 2], pairs=man)
        rows.append(dict(programme=w.name, genes=len(w.genes), men=len(set(man)), align_aligned=r["align_control"], companion_q95=b["companion_q95"], p_baseline=b["p_companion"], offset_aligned_h=b["shift_h"],
                         **{k: r[k] for k in ("align_case", "rel_control", "rel_case", "gain_ratio", "gain_lo", "gain_hi", "shift_h", "shift_lo", "shift_hi", "p_change", "p_shift", "p_change_companion", "clock_var_ratio")}))
    return pd.DataFrame(rows)


def daily(z, hours, man, w=None):
    """Complex daily amplitude of a complex state (weights per sample), man means removed: z = m_i + a e^{i w t} + b e^{-i w t}."""
    man = pd.factorize(man)[0]
    w = np.ones(len(z)) if w is None else w
    D = np.c_[np.eye(man.max() + 1)[man], np.exp(1j * C.W24 * hours), np.exp(-1j * C.W24 * hours)]
    k = w > 0
    s = np.sqrt(w[k])[:, None]
    return np.linalg.lstsq(D[k] * s, z[k] * s[:, 0], rcond=None)[0][-2]


def window(programmes):
    m = pd.read_csv(ROOT / "tx_beh_gse129843/meta.csv", dtype={"sample": str, "person": str})
    X = A.expression("tx_beh_gse129843", m["sample"])
    h, man, case = m.clock_time.to_numpy(float), m.person.to_numpy(), (m.feeding == "TRF").to_numpy()
    lab = np.zeros(len(m))
    x = C._set_terms(X, C.CLOCK, lab)[0]
    people = np.unique(man)
    rng = np.random.default_rng([SEED, 20])
    W = rng.multinomial(len(people), np.ones(len(people)) / len(people), size=N_BOOT)[:, pd.factorize(man, sort=True)[0]].astype(float)
    amp = lambda z, w=None: np.array([daily(z[k], h[k], man[k], None if w is None else w[k]) for k in (case, ~case)])   # noqa: E731
    ax, bx = amp(x), np.array([amp(x, w) for w in W])
    rows = []
    for j, w in enumerate(programmes):
        w = C.restrict(w, X.level.index)
        sets = [w, *C.matched_programmes(X, w, N_SETS, [SEED, 21, j])]
        Y = [C._set_terms(X, v, lab)[0] for v in sets]
        a = np.array([amp(y) for y in Y])                                             # sets x (restricted, long window)
        b = np.array([amp(Y[0], v) for v in W])
        q = lambda v: tuple(np.quantile(v, [.025, .975]))                              # noqa: E731
        sh = lambda n, d: np.angle(n / d) * HOURS                                      # noqa: E731
        dx, dy = sh(ax[0], ax[1]), sh(a[0, 0], a[0, 1])
        d = np.angle((b[:, 0] / b[:, 1]) / (bx[:, 0] / bx[:, 1]) / np.exp(1j * (dy - dx) / HOURS)) * HOURS + (dy - dx)
        rows.append(dict(programme=w.name, genes=len(w.genes), men=len(people), daily_outputs=abs(a[0, 1]), companions_q95=np.quantile(np.abs(a[1:, 1]), .95), clock_shift_h=dx, clock_lo=q(sh(bx[:, 0], bx[:, 1]))[0], clock_hi=q(sh(bx[:, 0], bx[:, 1]))[1],
                         clock_amplitude_ratio=abs(ax[0] / ax[1]), clock_amp_lo=q(np.abs(bx[:, 0] / bx[:, 1]))[0], clock_amp_hi=q(np.abs(bx[:, 0] / bx[:, 1]))[1], outputs_shift_h=dy, outputs_minus_clock_h=dy - dx, lo=q(d)[0], hi=q(d)[1],
                         outputs_amplitude_ratio=abs(a[0, 0] / a[0, 1]), amp_lo=q(np.abs(b[:, 0] / b[:, 1]))[0], amp_hi=q(np.abs(b[:, 0] / b[:, 1]))[1], together=bool(q(d)[0] > -3 and q(d)[1] < 3)))
    return pd.DataFrame(rows)


def early_late(programmes, gains):
    m = pd.read_csv(ROOT / "tx_beh_gse287198/meta.csv", dtype={"sample": str, "person": str})
    m = m.sort_values(["person", "feeding"])
    late = m.feeding.astype(str).str.lower().str.contains("late|ltre").to_numpy()
    assert late.sum() == (~late).sum() == m.person.nunique(), m.feeding.unique()
    X = A.expression("tx_beh_gse287198", m["sample"])
    lab = np.zeros(len(m))
    x = C._set_terms(X, C.CLOCK, lab)[0]
    d = lambda z: z[late] - z[~late]                                                   # noqa: E731
    assert (m.person.to_numpy()[late] == m.person.to_numpy()[~late]).all()
    dx, n = d(x), int(late.sum())
    rng = np.random.default_rng([SEED, 30])
    F = np.vstack([np.ones(n), rng.choice([-1.0, 1.0], size=(4000, n))]) / n
    size = lambda D: np.abs(F @ D)                                                      # noqa: E731
    p = lambda s: float((s >= s[0] - 1e-12).mean())                                    # noqa: E731
    B = rng.integers(0, n, size=(N_BOOT, n))
    rows = []
    for j, (w, g) in enumerate(zip(programmes, gains)):
        w = C.restrict(w, X.level.index)
        sets = [w, *C.matched_programmes(X, w, N_SETS, [SEED, 31, j])]
        E = np.array([d(C._set_terms(X, v, lab)[0]) for v in sets])
        e = E - g * dx
        s = size(e[0])
        m0 = dx.mean()
        rows.append(dict(programme=w.name, genes=len(w.genes), women=n, gain_used=g, clock_moves=abs(m0), clock_sd=float(np.sqrt(np.mean(np.abs(x) ** 2))), p_clock=p(size(dx)), outputs_move=abs(E[0].mean()), p_outputs=p(size(E[0])),
                         beyond_clock=abs(e[0].mean()), beyond_hi95=float(np.quantile(np.abs(e[0][B].mean(1)), .95)), p_beyond=p(s), p_companion=float((1 + (np.abs(e[1:].mean(1)) >= abs(e[0].mean())).sum()) / len(e))))
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    limit_threads(6)
    warnings.filterwarnings("ignore")
    P = A.programmes()
    muscle, shared = muscle_programme(), P["shared"]
    gtex_muscle, fat = P["tissue"]["Muscle - Skeletal"], P["tissue"]["Adipose - Subcutaneous"]
    pd.set_option("display.width", 250, "display.max_columns", 60)
    a = nightshift([shared, muscle, gtex_muscle])
    a.to_csv(OUT / "nightshift.csv", index=False)
    print("night shift, times not used\n", a.round(3).T.to_string())
    b = window([shared, muscle, gtex_muscle])
    b.to_csv(OUT / "window.csv", index=False)
    print("eating window, times known\n", b.round(3).T.to_string())
    pr = pd.read_csv(PAPER / "exploratory/A580_outputs_calibration/output/precision.csv")
    g0 = float(pr[(pr.tissue == "Adipose - Subcutaneous") & (pr["axes"] == 0)].gain.iloc[0])
    pg = pd.read_csv(PAPER / "exploratory/A583_own_or_body/output/tissues_sudden_tissue.csv").set_index("tissue")
    c = early_late([shared, fat], [g0, float(pg.R["Adipose - Subcutaneous"])])
    c.to_csv(OUT / "early_late.csv", index=False)
    print("early against late eating\n", c.round(3).T.to_string())


if __name__ == "__main__":
    main()
