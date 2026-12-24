"""A603 (registered in paper/docs/registered_experiments.md): people treated by timing. Does the tissue's clock move or strengthen, and do its outputs go along?

    python a603.py      # ../output/{fat,men,monocytes,tests}.csv
Hours: +: later."""
import sys
import warnings
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A587_human_misalignment/scripts"), str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import a587 as W  # noqa: E402  (daily amplitude with the men's means removed)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a582 as A  # noqa: E402
from bundle import ROOT  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_BOOT = 603, 200, 2000
H = 12 / np.pi
q = lambda v: tuple(np.quantile(v, [.025, .975]))                                      # noqa: E731


def hours(b, e):
    """Interval of the angle of the resampled ratios b around the estimate e, in hours, + : later (a later clock turns its state backwards)."""
    d = -np.angle(e) * H - np.angle(b / e) * H
    return (-np.angle(e) * H, *q(d))


def reading(X, programmes, amp, draws):
    """amp(z, w): (treated, untreated) complex daily amplitude of a state; draws: resampling weights."""
    lab = np.zeros(draws.shape[1])
    x = C._set_terms(X, C.CLOCK, lab)[0]
    ax, bx = amp(x), np.array([amp(x, w) for w in draws])
    ck, bc = ax[0] / ax[1], bx[:, 0] / bx[:, 1]
    rows = []
    for j, w in enumerate(programmes):
        w = C.restrict(w, X.level.index)
        sets = [w, *C.matched_programmes(X, w, N_SETS, [SEED, j])]
        Y = [C._set_terms(X, v, lab)[0] for v in sets]
        a, b = np.array([amp(y) for y in Y]), np.array([amp(Y[0], v) for v in draws])
        r, br = a[0, 0] / a[0, 1], b[:, 0] / b[:, 1]
        c, o, l = hours(bc, ck), hours(br, r), hours(br / bc, r / ck)
        se = lambda v: float(np.sqrt(np.mean(np.abs(v - v.mean()) ** 2) / 2))           # noqa: E731
        rows.append(dict(programme=w.name, genes=len(w.genes), snr_clock_after=abs(ax[0]) / se(bx[:, 0]), snr_clock_before=abs(ax[1]) / se(bx[:, 1]), clock_ratio=abs(ck), clock_lo=q(abs(bc))[0], clock_hi=q(abs(bc))[1], clock_later_h=c[0], clock_later_lo=c[1], clock_later_hi=c[2],
                         outputs_before=abs(a[0, 1]), companions_q95=np.quantile(np.abs(a[1:, 1]), .95), snr_outputs_before=abs(a[0, 1]) / se(b[:, 1]), outputs_ratio=abs(r), outputs_lo=q(abs(br))[0], outputs_hi=q(abs(br))[1], outputs_later_h=o[0], outputs_later_lo=o[1], outputs_later_hi=o[2],
                         kappa=abs(r / ck), kappa_lo=q(abs(br / bc))[0], kappa_hi=q(abs(br / bc))[1], leaves_h=l[0], leaves_lo=l[1], leaves_hi=l[2]))
    return pd.DataFrame(rows), x


def fat(P):
    m = pd.read_csv(ROOT / "c603_gse168705/meta.csv", dtype={"sample": str, "person": str})
    X = A.expression("c603_gse168705", m["sample"])
    h, man, after = m.clock_time.to_numpy(float), m.person.to_numpy(), (m.visit == "after").to_numpy()
    k = pd.factorize(man, sort=True)[0]
    n = k.max() + 1
    draws = np.random.default_rng([SEED, 1]).multinomial(n, np.ones(n) / n, size=N_BOOT)[:, k].astype(float)
    amp = lambda z, w=None: np.array([W.daily(z[s], h[s], man[s], None if w is None else w[s]) for s in (after, ~after)])          # noqa: E731
    T, x = reading(X, [P["shared"], P["tissue"]["Adipose - Subcutaneous"]], amp, draws)
    # every man's own clock at each visit (four hours, 6 h apart: the daily term is orthogonal to the mean and to its mirror)
    own = np.array([[np.mean(x[(k == i) & s] * np.exp(-1j * C.W24 * h[(k == i) & s])) for i in range(n)] for s in (after, ~after)])
    u = own / np.abs(own)
    R = lambda v: np.abs(v.mean(-1))                                                   # noqa: E731
    d0 = R(u[0]) - R(u[1])
    flips = np.array(list(product([False, True], repeat=n)))
    null = R(np.where(flips, u[1], u[0])) - R(np.where(flips, u[0], u[1]))
    men = pd.DataFrame(dict(visit=["after", "before"], men=n, concentration=[R(u[0]), R(u[1])], spread_h=[np.sqrt(-2 * np.log(R(v))) * H for v in u], amplitude=np.abs(own).mean(1)))
    men["change"], men["p_exchange"] = d0, float(np.mean(null >= d0 - 1e-12))
    return T, men


def monocytes(P):
    m = pd.read_csv(ROOT / "c603_gse309688/meta.csv", dtype={"sample": str})
    X = A.expression("c603_gse309688", m["sample"])
    day, late = (m.light == "natural").to_numpy(), (m.clock_time == 16).to_numpy()
    turn = 1j * np.sqrt(3) * np.exp(1j * C.W24 * 12)                                   # e^{iw16} - e^{iw8}
    g = [day & late, day & ~late, ~day & late, ~day & ~late]
    mean = lambda z, w, s: np.sum(z[s] * w[s]) / max(np.sum(w[s]), 1e-9)                # noqa: E731

    def amp(z, w=None):
        w = np.ones(len(z)) if w is None else w
        return np.array([mean(z, w, g[0]) - mean(z, w, g[1]), mean(z, w, g[2]) - mean(z, w, g[3])]) / turn
    rng = np.random.default_rng([SEED, 2])
    out = []
    for how in ("samples within groups (registered)", "consecutive samples as one person's day"):
        d = np.zeros((N_BOOT, len(m)))
        if how.startswith("samples"):
            for s in g:
                d[:, s] = rng.multinomial(s.sum(), np.ones(s.sum()) / s.sum(), size=N_BOOT)
        else:
            for s in (day, ~day):
                k = pd.factorize(m.day[s])[0]
                d[:, s] = rng.multinomial(k.max() + 1, np.ones(k.max() + 1) / (k.max() + 1), size=N_BOOT)[:, k]
        T, _ = reading(X, [P["shared"]], amp, d)
        out.append(T.assign(resampled=how))
    return pd.concat(out, ignore_index=True)


def main():
    limit_threads(6)
    warnings.filterwarnings("ignore")
    OUT.mkdir(exist_ok=True)
    P = A.programmes()
    pd.set_option("display.width", 220, "display.max_columns", 60)
    f, men = fat(P)
    f.to_csv(OUT / "fat.csv", index=False)
    men.to_csv(OUT / "men.csv", index=False)
    o = monocytes(P)
    o.to_csv(OUT / "monocytes.csv", index=False)
    r = f.iloc[0]
    t = pd.DataFrame([dict(test="H603.1 clock of fat strengthened", estimate=r.clock_ratio, lo=r.clock_lo, hi=r.clock_hi, passed=r.clock_lo > 1), dict(test="H603.2 clock of fat moved (h, + later)", estimate=r.clock_later_h, lo=r.clock_later_lo, hi=r.clock_later_hi, passed=r.clock_later_lo > 0 or r.clock_later_hi < 0),
                      *[dict(test=f"H603.3 outputs stay with the clock, {v.programme}", estimate=v.leaves_h, lo=v.leaves_lo, hi=v.leaves_hi, passed=v.leaves_lo > -3 and v.leaves_hi < 3) for v in f.itertuples()],
                      dict(test="H603.4 men agree more", estimate=men.change[0], p=men.p_exchange[0], passed=men.p_exchange[0] < .05)])
    t.to_csv(OUT / "tests.csv", index=False)
    print("fat, after / before\n", f.round(3).T.to_string(), "\n", men.round(3).to_string(index=False), "\nmonocytes, natural / artificial light\n", o.round(3).T.to_string(), "\n", t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
