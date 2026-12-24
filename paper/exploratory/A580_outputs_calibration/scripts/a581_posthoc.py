"""A581, POST HOC (label E, written after its result): does staying with the clock depend on how clear a gene's rhythm is, and where do
the other genes go? Genes ranked by the F test of the control arm in another laboratory (Deota 2023 ad libitum, same tissue), so
that the ranking shares no noise with the arms compared. Per rank bin: R = sum c_conflict conj(c_control) / sum |c_control|^2
(noise removed): modulus = rhythm kept, angle = common shift; and the share of genes whose own shift is nearer the clock's than the
meal's. Output: `../output/conflict_by_rank.csv`."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from clocksync.genes import CLOCK_GENES
from clocksync.waveform import mouse as mouse_waveform
import mouse as M
from a580 import MATCH, OUT, h, timed
from a581 import ARMS, SHOWN, TESTED, fit
from common import clock_outputs as C

BINS = ((0, 50), (50, 100), (100, 200), (200, 400), (400, 800), (800, 1600), (1600, 3200))
rows = []
for i, (source, tissue) in enumerate((*TESTED, *SHOWN)):
    X, d = M.load(source, tissue)
    if source == "manella":
        k = (d.genotype == "AlbCre").to_numpy(); X, d = X.rows(k), d[k]
    ctrl, case = ARMS[source]
    arm, zt = d.arm.to_numpy(), d.zt.to_numpy(float)
    S = C.scores(X, mouse_waveform(), [C.restrict(mouse_waveform(), X.level.index)], arm)
    R, dd = M.load("deota", MATCH[tissue])
    k = (dd.arm == "ALF").to_numpy()
    f = pd.Series(C.cosinor(R.y[k].to_numpy(float), dd.zt[k]).F.to_numpy(), index=R.y.columns).sort_values(ascending=False)
    f = f[[g for g in f.index if g in X.level.index and g not in CLOCK_GENES]]
    rng = np.random.default_rng([581, 9, i])
    cells = [np.flatnonzero((arm == r) & (zt == z)) for r in (ctrl, case) for z in np.unique(zt)]
    draws = [np.arange(len(arm))] + [np.concatenate([rng.choice(c, len(c)) for c in cells]) for _ in range(300)]
    for lo, hi in BINS:
        g = list(f.index[lo:hi])
        if len(g) < 30:
            continue
        Y, got = X.y[g].to_numpy(float), []
        for r in draws:
            a, b = r[arm[r] == ctrl], r[arm[r] == case]
            (c0, v0), (c1, _) = fit(Y[a], zt[a]), fit(Y[b], zt[b])
            sh = h(timed(S.x[b], zt[b]) / timed(S.x[a], zt[a]))
            got.append((np.sum(c1 * np.conj(c0)) / np.sum(np.abs(c0) ** 2 - 2 * v0), sh, np.mean((c1 / c0 * np.exp(-1j * sh * C.W24)).real > 0)))
        z, sh = np.array([v[0] for v in got]), np.array([v[1] for v in got])
        s = (z * np.exp(-1j * sh * C.W24)).real
        rows.append(dict(source=source, tissue=tissue, ranks=f"{lo + 1}-{hi}", genes=len(g), clock_shift_h=sh[0], kept=abs(z[0]), shift_h=h(z[0]),
                         S=s[0], S_lo=np.quantile(s[1:], .025), S_hi=np.quantile(s[1:], .975), nearer_clock=got[0][2]))
T = pd.DataFrame(rows)
T.to_csv(OUT / "conflict_by_rank.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(2).to_string(index=False))
