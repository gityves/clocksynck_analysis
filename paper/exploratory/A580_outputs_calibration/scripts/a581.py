"""A581 (registered in paper/docs/registered_experiments.md): which rhythmic outputs stay with the local clock when meals are inverted?

    python a581.py
Outputs (`../output/`): conflict_tissues.csv (score S, class shares), conflict_genes.csv.gz (score s per gene and tissue),
conflict_tests.csv.
"""
from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import mouse as M  # noqa: E402
from a580 import MATCH, OUT, h, timed  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from clocksync.waveform import mouse as mouse_waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

SEED, N_BOOT, JITTER_H, MEAL_H = 581, 1000, 1.5, 12.0
TESTED = (("xin", "heart"), ("xin", "kidney"), ("manella", "Lung"))
SHOWN = (("xin", "liver"), ("xin", "VAT"), ("manella", "Liver"), ("manella", "WAT"))
ARMS = {"xin": ("N", "D"), "manella": ("AL", "DF")}
A100 = PAPER / "results/figure_3/output/gtex_cues/a100_rhythmic_pairs.csv.gz"
CLASSES = PAPER / "exploratory/A496_output_classes/output/classes/classes.csv"


def fit(Y, t):
    """Complex amplitude per gene and its noise variance per axis."""
    X = np.c_[np.ones(len(t)), np.cos(t * C.W24), np.sin(t * C.W24)]
    B, *_ = np.linalg.lstsq(X, Y, rcond=None)
    s2 = ((Y - X @ B) ** 2).sum(0) / (len(t) - 3)
    inv = np.linalg.inv(X.T @ X)
    return B[1] + 1j * B[2], s2 * (inv[1, 1] + inv[2, 2]) / 2


def later(x, case, ctrl, zt) -> float:
    """Hours by which the clock runs later in the case arm. A later clock turns the state by a NEGATIVE angle and the peak of a gene (fit) by a
    positive one: the sign is changed here (corrected 2026-12-24; the first scoring compared the two without it)."""
    return -h(timed(x[case], zt[case]) / timed(x[ctrl], zt[ctrl]))


def likelihoods(c0, v0, c1, v1, d_h):
    """genes x (stays, follows the meal, other phase, lost): density of the conflict amplitude given the control one."""
    rho = np.linspace(.05, 2, 40)
    off = np.arange(-24, 24) * 0.5
    jit = np.exp(-0.5 * (off[(off >= -5) & (off <= 5)] / JITTER_H) ** 2)
    jo = off[(off >= -5) & (off <= 5)]

    def dens(shift):
        m = c0[:, None] * rho * np.exp(1j * shift * C.W24)
        v = v1[:, None] + rho**2 * v0[:, None]
        return np.mean(np.exp(-np.abs(c1[:, None] - m) ** 2 / (2 * v)) / (2 * np.pi * v), 1)

    near = lambda centre: sum(w * dens(centre + o) for w, o in zip(jit / jit.sum(), jo))   # noqa: E731
    return np.c_[near(d_h), near(MEAL_H), np.mean([dens(o) for o in np.arange(0, 24, 1.0)], 0),
                 np.exp(-np.abs(c1) ** 2 / (2 * v1)) / (2 * np.pi * v1)]


def shares(L, n=200):
    w = np.ones(4) / 4
    for _ in range(n):
        g = L * w
        w = (g / np.maximum(g.sum(1, keepdims=True), 1e-300)).mean(0)
    return w


def conflict(source, tissue, rng):
    X, d = M.load(source, tissue)
    if source == "manella":
        k = (d.genotype == "AlbCre").to_numpy()
        X, d = X.rows(k), d[k]
    ctrl, case = ARMS[source]
    arm, zt = d.arm.to_numpy(), d.zt.to_numpy(float)
    S = C.scores(X, mouse_waveform(), [C.restrict(mouse_waveform(), X.level.index)], arm)
    shift = later(S.x, arm == case, arm == ctrl, zt)
    genes = np.array([g for g in X.y.columns if g not in CLOCK_GENES])
    Y = X.y[genes].to_numpy(float)
    a, b = np.flatnonzero(arm == ctrl), np.flatnonzero(arm == case)
    q = stats.false_discovery_control(C.cosinor(Y[a], zt[a]).p.to_numpy(), method="bh")
    keep = q <= 0.05
    genes, Y = genes[keep], Y[:, keep]
    listed = np.array([g in C.EXCLUDED for g in genes])

    def score(ia, ib, x_shift):
        c0, v0 = fit(Y[ia], zt[ia])
        c1, v1 = fit(Y[ib], zt[ib])
        e = np.exp(-1j * x_shift * C.W24)
        w = np.abs(c0) ** 2 - 2 * v0
        num = (c1 * np.conj(c0) * e).real
        return c0, v0, c1, v1, num.sum() / w.sum(), num[~listed].sum() / w[~listed].sum(), (c1 / c0 * e).real

    c0, v0, c1, v1, S0, S0x, s = score(a, b, shift)
    L = likelihoods(c0, v0, c1, v1, shift)
    pi, pix = shares(L), shares(L[~listed])
    cells = [np.flatnonzero((arm == r) & (zt == z)) for r in (ctrl, case) for z in np.unique(zt)]
    Bs, Bp, Sg = [], [], []
    for i in range(N_BOOT):
        k = np.concatenate([rng.choice(c, len(c)) for c in cells])
        ia, ib = k[arm[k] == ctrl], k[arm[k] == case]
        sh = later(S.x, ib, ia, zt)
        r = score(ia, ib, sh)
        Bs.append((r[4], r[5]))
        Sg.append(r[6].astype(np.float32))
        if i < 200:
            Bp.append(shares(likelihoods(*r[:4], sh), 60))
    Bs, Bp = np.array(Bs), np.array(Bp)
    names = ("stays", "meal", "other", "lost")
    kept = pi[:3].sum()
    row = dict(source=source, tissue=tissue, clock_shift_h=shift, genes=len(genes), S=S0, S_lo=np.quantile(Bs[:, 0], .025), S_hi=np.quantile(Bs[:, 0], .975),
               S_unlisted=S0x, Su_lo=np.quantile(Bs[:, 1], .025), Su_hi=np.quantile(Bs[:, 1], .975),
               **{f"share_{n}": pi[i] for i, n in enumerate(names)}, **{f"share_{n}_lo": np.quantile(Bp[:, i], .025) for i, n in enumerate(names)},
               **{f"share_{n}_hi": np.quantile(Bp[:, i], .975) for i, n in enumerate(names)}, **{f"unlisted_{n}": pix[i] for i, n in enumerate(names)},
               stays_of_kept=pi[0] / kept, meal_of_kept=pi[1] / kept)
    post = L * pi
    post /= post.sum(1, keepdims=True)
    G = pd.DataFrame(dict(source=source, tissue=tissue, gene=genes, s=s, amp=np.abs(c0), hour=np.angle(c0) / C.W24 % 24, level=X.level[genes].to_numpy(),
                          listed=listed, **{f"p_{n}": post[:, i] for i, n in enumerate(names)}))
    return row, G, np.array(Sg)


def partial_spearman(a, b, Z):
    R = lambda v: stats.rankdata(v)   # noqa: E731
    Q = np.c_[np.ones(len(a)), *[R(z) for z in Z]]
    ra, rb = (R(v) - Q @ np.linalg.lstsq(Q, R(v), rcond=None)[0] for v in (a, b))
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    warnings.filterwarnings("ignore")
    limit_threads(8)
    OUT.mkdir(parents=True, exist_ok=True)
    rows, G, boots, tests = [], [], {}, []
    for i, (s, t) in enumerate((*TESTED, *SHOWN)):
        r, g, b = conflict(s, t, np.random.default_rng([SEED, i]))
        rows.append(dict(tested=(s, t) in TESTED, **r))
        G.append(g)
        boots[(s, t)] = b
        print(time.strftime("%T"), s, t, "done", flush=True)
    T, G = pd.DataFrame(rows), pd.concat(G, ignore_index=True)
    T.to_csv(OUT / "conflict_tissues.csv", index=False)
    k = T[T.tested]
    up, down = int((k.S_lo > 0).sum()), int((k.S_hi < 0).sum())
    tests.append(dict(test="H581.1", value=up, detail=f"{up} above 0, {down} below 0 of 3",
                      verdict="clock" if up >= 2 and not down else "meal" if down >= 2 and not up else "mixed"))
    # H581.2: number of other tissues (Deota, ad libitum) in which the gene is rhythmic
    pb, _ = M._deota()
    count = {}
    for t in sorted(pb.compartment.unique()):
        X, d = M.load("deota", t)
        a = (d.arm == "ALF").to_numpy()
        c = C.cosinor(X.y[a].to_numpy(float), d.zt[a])
        for g in X.y.columns[stats.false_discovery_control(c.p.to_numpy(), method="bh") <= 0.05]:
            count.setdefault(g, set()).add(t)
    G["tissues"] = [len(count.get(g, set()) - {MATCH[t]}) for g, t in zip(G.gene, G.tissue)]
    rho = []
    for s, t in TESTED:
        g = G[(G.source == s) & (G.tissue == t)]
        r = partial_spearman(g.s, g.tissues, (g.amp, g.level))
        b = [partial_spearman(v, g.tissues, (g.amp, g.level)) for v in boots[(s, t)][:300]]
        rho.append((r, np.quantile(b, .025), np.quantile(b, .975)))
        tests.append(dict(test="H581.2", detail=f"{t}: {len(g)} genes", value=r, lo=rho[-1][1], hi=rho[-1][2]))
    ok = sum(r[1] > 0 for r in rho) >= 2 and not any(r[2] < 0 for r in rho)
    tests.append(dict(test="H581.2", detail="overall", value=np.mean([r[0] for r in rho]), verdict="pass" if ok else "fail"))
    # H581.3: the same genes in people
    H = pd.read_csv(A100).groupby("gene").agg(lock=("lock", "median"), ret_vent=("ret_vent", "median"), ret_h34=("ret_h34", "median"), pairs=("lock", "size"))
    m = G[[(s, t) in TESTED for s, t in zip(G.source, G.tissue)]].groupby("gene").s.mean()
    J = H.join(m, how="inner")
    rng = np.random.default_rng([SEED, 3])
    for col in ("lock", "ret_vent", "ret_h34"):
        j = J.dropna(subset=[col, "s"])
        r = stats.spearmanr(j.s, j[col])[0]
        null = np.array([stats.spearmanr(rng.permutation(j.s), j[col])[0] for _ in range(2000)])
        tests.append(dict(test="H581.3" + ("" if col == "lock" else " secondary" if col == "ret_vent" else " shown"), detail=f"{col}: {len(j)} genes", value=r,
                          p=(1 + np.sum(null >= r)) / 2001, verdict="pass" if (1 + np.sum(null >= r)) / 2001 < 0.05 else "fail"))
    # H581.4: no feeding rhythm at all
    X, d = M.load("greenwell", "liver")
    arm, zt = d.arm.to_numpy(), d.zt.to_numpy(float)
    genes = np.array([g for g in X.y.columns if g not in CLOCK_GENES])
    Y = X.y[genes].to_numpy(float)
    S = C.scores(X, mouse_waveform(), [mouse_waveform()], arm)
    a, b = np.flatnonzero(arm == "night_restricted"), np.flatnonzero(arm == "arrhythmic")
    keep = stats.false_discovery_control(C.cosinor(Y[a], zt[a]).p.to_numpy(), method="bh") <= 0.05
    genes, Y = genes[keep], Y[:, keep]
    cls = pd.read_csv(CLASSES).set_index("gene")["class"]
    cls = cls[~cls.index.duplicated()].reindex(genes)
    sets = {"all outputs": np.ones(len(genes), bool), "need the liver clock": (cls == "clock_driven").to_numpy(), "do not": (cls == "system_driven").to_numpy()}

    def ratios(ia, ib):
        c0, v0 = fit(Y[ia], zt[ia])
        c1, _ = fit(Y[ib], zt[ib])
        clock = timed(S.x[ib], zt[ib]) / timed(S.x[ia], zt[ia])
        return abs(clock), {n: (c1 * np.conj(c0))[k].sum() / (np.abs(c0) ** 2 - 2 * v0)[k].sum() for n, k in sets.items()}

    c, o = ratios(a, b)
    cells = [np.flatnonzero((arm == r) & (zt == z)) for r in ("night_restricted", "arrhythmic") for z in np.unique(zt)]
    B = []
    for _ in range(N_BOOT):
        i = np.concatenate([rng.choice(v, len(v)) for v in cells])
        cb, ob = ratios(i[arm[i] == "night_restricted"], i[arm[i] == "arrhythmic"])
        B.append([cb, *[abs(v) for v in ob.values()]])
    B = np.array(B)
    tests.append(dict(test="H581.4 clock", detail="amplitude kept", value=c, lo=np.quantile(B[:, 0], .025), hi=np.quantile(B[:, 0], .975)))
    for i, (n, kk) in enumerate(sets.items()):
        q = B[:, i + 1] / B[:, 0]
        tests.append(dict(test="H581.4 " + n, detail=f"{int(kk.sum())} genes; amplitude kept {abs(o[n]):.2f}, shift {h(o[n]):+.1f} h; value = outputs / clock",
                          value=abs(o[n]) / c, lo=np.quantile(q, .025), hi=np.quantile(q, .975),
                          verdict=("pass" if np.quantile(q, .975) < 1 else "fail") if i == 0 else ""))
    G.to_csv(OUT / "conflict_genes.csv.gz", index=False)
    tests = pd.DataFrame(tests)
    tests.to_csv(OUT / "conflict_tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 60, "display.max_colwidth", 90)
    print(T[["tissue", "source", "tested", "clock_shift_h", "genes", "S", "S_lo", "S_hi", "S_unlisted", "Su_lo", "Su_hi", "share_stays", "share_stays_lo", "share_stays_hi",
             "share_meal", "share_meal_lo", "share_meal_hi", "share_other", "share_lost", "stays_of_kept"]].round(2).to_string(index=False))
    print(tests.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
