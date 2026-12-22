"""Schematic (results, before birth, slide 2.2b): what the covariance test C checks and what the shape test
iota (A340) adds.

Columns, simulated individuals: no clock (independent gene noise); a daily clock sampled across the whole day; the same
clock sampled 08-18 h (hospital hours); one slow factor moving every individual along a fixed direction of the clock
state (direction 6 h, constant over days, a different amount per individual).
Top row: gene x gene covariance of the 14 clock genes (GTEx waveform), genes ordered by waveform peak time, scaled to
its largest entry (RdBu_r). The two clocks and the slow factor all covary through the clock plane (cos-shaped bands
set by the genes' peak times): the covariance test passes for all three. The slow factor keeps half of the clock's
covariance (Sigma = X Sigma_u X'; a circle is two orthogonal lines): genes peaking 6 h from its direction do not vary.
Bottom row: the same individuals projected on the clock plane (40 per column, small gene noise; faint circle: the
clock's amplitude; states not re-centred for display: the scored iota centres them, which moves the cloud, not its shape). Within the plane the spread differs: round (full day), arc (hospital hours), line (slow factor).
iota reads this shape; with no clock the cloud is round too, so iota is read only after C passes.

Table (slide text): per scenario, 200 simulated cohorts of 40 individuals, gene noise SD 0.5 x the median clock-gene
amplitude, lines with s ~ N(0, 1) along directions 0, 3, 6 and 9 h; medians over cohorts of (1) the signed coherence C
(`clocksync.extra.decompose.signed_coherence`, the fetal covariance test), (2) a heatmap similarity: Pearson correlation
between the upper triangles of the cohort's Spearman gene x gene correlation matrix and the clock's noise-free one (the
comparison of correlation-heatmap methods such as the clock correlation distance), (3) the elongation iota of the
centred projected states, |sum z^2| / sum |z|^2 = (l1 - l2) / (l1 + l2) of the in-plane covariance (A340's statistic
without its counting-noise terms).

Status: post hoc schematic (2026-11-29), simulation only; no data. The fetal values stay on fetal_clock.png panel B.
Output: presentation/figures/fetal_geometry_scheme/fetal_geometry_scheme.{svg,png} (half);
presentation/output/fetal_geometry_scheme/scenarios.csv.

    python scripts/fetal_geometry_scheme.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import spearmanr

import paperfig as pf
from clocksync.extra.decompose import signed_coherence
from clocksync.waveform import gtex

OUT = Path(__file__).resolve().parents[1] / "figures" / "fetal_geometry_scheme"
TAB = Path(__file__).resolve().parents[1] / "output" / "fetal_geometry_scheme"
CLOCK, INK, NONE = sns.color_palette().as_hex()[0], "#222222", "#9A9A9A"
N, NOISE, SEED = 40, 0.12, 1
REPS, TAB_NOISE = 200, 0.5  # table: cohorts per scenario; gene noise [x median amplitude]
COLUMNS = [("no clock", NONE, "fails", "round"),
           ("daily clock,\nwhole day", CLOCK, "passes", "round"),
           ("daily clock,\n08-18 h", CLOCK, "passes", "arc"),
           ("one slow\nfactor", INK, "passes", "line")]


def hours(h):
    return 2 * np.pi * np.asarray(h) / 24


def states(kind, n, rng, direction=6.0, sd=0.7):
    """In-plane states u (n x 2) of each scenario; None for no clock. Line: s ~ N(0, sd^2) along `direction` [h]."""
    if kind == 0:
        return None
    if kind in (1, 2):
        t = hours(rng.uniform(0, 24, n) if kind == 1 else rng.uniform(8, 18, n))
        return np.c_[np.cos(t), np.sin(t)]
    return np.outer(sd * rng.standard_normal(n), [np.cos(hours(direction)), np.sin(hours(direction))])


def elongation(b):
    z = b[:, 0] + 1j * b[:, 1]
    z = z - z.mean()
    return abs(np.sum(z ** 2)) / np.sum(abs(z) ** 2)


def table(wf, rng):
    """Median C, heatmap similarity and elongation per scenario (see module docstring)."""
    X = wf.X
    G, amp, iu = len(X), np.median(np.linalg.norm(X, axis=1)), np.triu_indices(len(X), 1)
    gram = X @ X.T
    ref = (gram / np.sqrt(np.outer(np.diag(gram), np.diag(gram))))[iu]
    scen = [("clock, whole day", 1, None), ("clock, 08-18 h", 2, None),
            *[(f"line, {d} h", 3, d) for d in (0, 3, 6, 9)], ("no clock", 0, None)]
    rows = []
    for name, kind, d in scen:
        c, sim, el = [], [], []
        for _ in range(REPS):
            u = states(kind, N, rng, direction=d or 0, sd=1.0)
            y = (0 if u is None else u @ X.T) + TAB_NOISE * amp * rng.standard_normal((N, G))
            y = y - y.mean(0)
            c.append(signed_coherence(y, wf))
            sim.append(np.corrcoef(spearmanr(y).correlation[iu], ref)[0, 1])
            el.append(elongation(np.linalg.lstsq(X, y.T, rcond=None)[0].T))
        rows.append(dict(scenario=name, C=np.median(c), heatmap_similarity=np.median(sim), elongation=np.median(el)))
    TAB.mkdir(parents=True, exist_ok=True)
    out = pd.DataFrame(rows).round(3)
    out.to_csv(TAB / "scenarios.csv", index=False)
    print(out.to_string(index=False))


def main():
    wf = gtex()
    X = wf.X[np.argsort(np.mod(np.arctan2(wf.X[:, 1], wf.X[:, 0]), 2 * np.pi))]  # genes by peak time
    amp = np.median(np.linalg.norm(X, axis=1))
    rng = np.random.default_rng(SEED)
    table(wf, np.random.default_rng(SEED + 1))

    pf.use_style("slide")
    lay = pf.Layout.slide(["abcd", "efgh"], kind="half")
    for j, (key_cov, key_pl) in enumerate(zip("abcd", "efgh")):
        title, colour, verdict, shape = COLUMNS[j]
        # covariance: large-sample, noise-free for the scenarios with a clock
        u = states(j, 20000, rng)
        cov = np.eye(len(X)) * amp ** 2 if u is None else X @ np.cov(u.T) @ X.T
        ax = lay.axes[key_cov]
        ax.imshow(cov / np.abs(cov).max(), cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(title)
        ax.set_xlabel(verdict, color=INK if verdict == "passes" else NONE)
        # projected individuals
        u = states(j, N, rng)
        signal, sd = (np.zeros((N, len(X))), 3 * NOISE) if u is None else (u @ X.T, NOISE)  # no clock: noise only
        y = signal + sd * amp * rng.standard_normal((N, len(X)))
        b = np.linalg.lstsq(X, y.T, rcond=None)[0].T  # not re-centred: the arc stays on the circle
        ax = lay.axes[key_pl]
        t = np.linspace(0, 2 * np.pi, 200)
        ax.plot(np.cos(t), np.sin(t), color=pf.GREY, lw=0.6, alpha=0.5)
        ax.axhline(0, color=pf.GREY, lw=0.4, alpha=0.4); ax.axvline(0, color=pf.GREY, lw=0.4, alpha=0.4)
        ax.scatter(b[:, 0], b[:, 1], s=9, color=colour, lw=0)
        ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.6, 1.6); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xlabel(shape)
    lay.axes["a"].set_ylabel("covariance test\ngenes covary through\nthe clock plane?")
    lay.axes["e"].set_ylabel("shape test\nhow individuals spread\nin the clock plane")
    fig = lay.finalize()
    print(pf.collisions(fig))
    OUT.mkdir(parents=True, exist_ok=True)
    pf.save(fig, OUT / "fetal_geometry_scheme")


if __name__ == "__main__":
    main()
