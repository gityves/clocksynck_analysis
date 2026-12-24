"""Is "needs the clock of its own organ" a property of a gene that another study finds again? (mouse data only)

Genes clearly daily in the wild types of an organ (all studies together, signal / noise > 6, amplitude > 0.1 ln), clock-like genes left out.
k: share of the rhythm kept in an arm. need = k(own clock only) - k(body without that clock). Agreement of two studies without common animals:
correlation over genes, noise of the estimates removed (`true_r`); p: genes exchanged within bins of amplitude and hour.

    python mouse_agreement.py       # ../output/mouse_agreement.csv
"""
import sys
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from common import clock_outputs as C  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT, CACHE, CLOCK_LIKE = HERE.parents[1] / "output", DATA / "a612_cache", set(C.CLOCK_LIKE) | set(C.CLOCK_GENES)
OWN, BODY, FED, NONE = "own clock only", "body without own clock", "no clock, fed by night", "no clock"


def table(organ, snr=6, amp=.1, leave=()):
    """genes x arms: k and its variance; wild type (all studies) per gene."""
    T = pd.read_parquet(CACHE / "mouse_kept.parquet")
    T = T[(T.organ == organ) & ~T.gene.isin(CLOCK_LIKE)].assign(b=lambda d: d.re + 1j * d.im, b0=lambda d: d.re0 + 1j * d.im0)
    W = T.drop_duplicates(["gene", "study", "v0"])
    W = W[~W.study.isin(leave)].assign(w=lambda d: 1 / d.v0, wb=lambda d: d.b0 / d.v0).groupby("gene").agg(w=("w", "sum"), wb=("wb", "sum"), studies=("study", "nunique"))
    W["b0"], W["v0"] = W.wb / W.w, 1 / W.w
    W = W[(np.abs(W.b0) / np.sqrt(W.v0 / 2) > snr) & (np.abs(W.b0) > amp) & (W.studies >= 2)]
    T = T[T.gene.isin(W.index)]
    b0 = W.b0.reindex(T.gene).to_numpy()
    T = T.assign(k=np.real(T.b * np.conj(b0)) / np.abs(b0) ** 2, s2=T.v / 2 / np.abs(b0) ** 2, name=T.study + " " + T.arm + np.where(T.site.isin(["soleus", "tibialis"]) & (T.study == "Dyar 2014"), " " + T.site, np.where(T.site == "dd", " dark", "")))
    return T.pivot(index="gene", columns="name", values="k"), T.pivot(index="gene", columns="name", values="s2"), T.drop_duplicates("name").set_index("name").kind, W


def true_r(x, y, vx, vy):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y, vx, vy = (np.asarray(v)[ok] for v in (x, y, vx, vy))
    w = 1 / (vx + vy + .05)
    m = lambda v: np.sum(w * v) / w.sum()                                              # noqa: E731
    cx, cy = x - m(x), y - m(y)
    sx, sy = m(cx**2) - m(vx), m(cy**2) - m(vy)
    return dict(genes=int(ok.sum()), measured_r=m(cx * cy) / np.sqrt(m(cx**2) * m(cy**2)), true_r=m(cx * cy) / np.sqrt(sx * sy) if min(sx, sy) > 0 else np.nan, spread_a=np.sqrt(max(sx, 0)), spread_b=np.sqrt(max(sy, 0)))


def exchange_p(x, y, bins, rng, n=2000):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y, b = x[ok], y[ok], bins[ok]
    r = np.corrcoef(x, y)[0, 1]
    idx, z = [np.flatnonzero(b == v) for v in np.unique(b)], []
    for _ in range(n):
        p = np.arange(len(y))
        for i in idx:
            p[i] = rng.permutation(i)
        z.append(np.corrcoef(x, y[p])[0, 1])
    return (1 + np.sum(np.array(z) >= r)) / (n + 1)


def study(n):
    return " ".join(n.split()[:2])


def main():
    """Every pair (a - c, b - d) of the need for the own clock with own-clock arms a, b and body arms c, d; the wild-type rhythm they are measured against comes from studies outside the four
    (from all of them in the epidermis, where two studies exist)."""
    rng, rows = np.random.default_rng(612), []
    pd.set_option("display.width", 260, "display.max_colwidth", 80, "display.max_rows", 200)
    for organ in ("Liver", "Muscle", "Epidermis"):
        k, v, kind, W = table(organ)
        print(f"\n{organ}: {len(k)} genes. Median share of the rhythm kept per arm:\n" + pd.DataFrame(dict(kind=kind, median=k.median(), genes=k.notna().sum())).sort_values("kind").round(2).to_string())
        sets = {q: [n for n in k if kind[n] == q] for q in (OWN, BODY)}
        for (a, c), (b, d) in combinations([(a, c) for a in sets[OWN] for c in sets[BODY]], 2):
            if a == b or c == d or (organ != "Epidermis" and (study(a) == study(b) or study(c) == study(d) or {study(a), study(c)} & {study(b), study(d)})):
                continue
            kk, vv, _, w = table(organ, leave={study(n) for n in (a, b, c, d)}) if organ == "Liver" else (k, v, kind, W)
            amp, hour = np.abs(w.b0).reindex(kk.index), np.angle(w.b0.reindex(kk.index).to_numpy()) * 12 / np.pi % 24
            bins = pd.qcut(amp, 4, labels=False).to_numpy() * 10 + (hour // 6)
            x, y = kk[a] - kk[c], kk[b] - kk[d]
            rows.append(dict(organ=organ, a=f"{a} - {c}", b=f"{b} - {d}", other_mice=not ({a, c} & {b, d}), other_studies=not ({study(a), study(c)} & {study(b), study(d)}), **true_r(x, y, vv[a] + vv[c], vv[b] + vv[d]),
                             p=exchange_p(x.to_numpy(), y.to_numpy(), bins, rng)))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "mouse_agreement.csv", index=False)
    print(R.round(3).to_string(index=False))
    print(R.groupby(["organ", "other_studies"]).true_r.describe()[["count", "min", "50%", "max"]].round(2))


if __name__ == "__main__":
    main()
