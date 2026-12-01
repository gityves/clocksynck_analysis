"""Slide figure (results, organisation in health, 3.4c; reused in systemic states): organs behave as damped oscillators
driven by the body's rhythm, and they differ mainly in drive. Noise units (user, 2026-12-01).

A. The frame (METHOD 3b): the body's rhythm reaches an organ clock with drive K; the organ damps perturbations at rate
   lambda and receives local noise sigma. Stationary reading: shared rhythm = gain^2 V with gain = K / lambda; own noise
   psi = sigma^2 / (2 lambda). K does not enter own noise.
B. Fingerprint plane, both axes log: own noise psi against shared rhythm (gain^2), one dot per baboon organ (timed,
   animal-corrected, 14 genes; organ-system colours). Grey lines through the organs' centroid: the slope each cause
   predicts across organs (drive 0, damping 0.5, readout scale 1: dilution, per-cell amplitude, fewer clock cells).
   Black: the clock's fitted slope, b_t (registered, H395.1).
C. The slope with its 90 % interval: clock genes across baboon organs (baboon-fitted waveform, as the companions are
   read), against 109 sets of rhythmic output genes of the same organs (dots; >= 15 passing organs). Variant `_icu`
   (systemic states, after the results; user, 2026-12-01: the health slide only introduces the frame) adds the same
   fingerprint within organs across a condition, intensive care against fast deaths, kappa (matched design, 14 genes):
   the cleaner drive test, since each organ's own damping, noise and readout scale cancel (METHOD 3b).

Status: the frame is class E (fingerprint ladder written after the slopes; ledger 3.4). Tests: A395 H395.1 PASS (b_t
interval excludes 1; registered value 0.219 on the GTEx waveform), A407 H407.1 PASS (clock below the companion q05),
both C; A412 kappa (C, 14 genes). Core loop not decided (b_t 0.30-0.46, kappa 0.236).
Data: exploratory/A395_baboon_timed_gain/output/{organs_14_genes,tests}.csv; .../a407/{tests_clock,companions_unread}.csv;
exploratory/A412_icu_own_noise/output/score_kappa.csv.
Output: presentation/figures/oscillator_frame/oscillator_frame{,_icu}.{svg,png} (wide).

    python scripts/oscillator_frame.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch

import paperfig as pf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _systems import COLOR, baboon_system  # noqa: E402

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/A395_baboon_timed_gain/output"
ICU = PAPER / "exploratory/A412_icu_own_noise/output"
OUT = PAPER / "presentation" / "figures" / "oscillator_frame"
INK, MUTED, COMP, BLUE = "#222222", pf.GREY, "#BBBBBB", "#1F77B4"
LADDER = ((0.0, "drive"), (0.5, "damping"), (1.0, "readout\nscale"))


def frame(ax):
    """Body's rhythm -> (drive K) -> organ clock (damping lambda) <- local noise sigma; what each sets."""
    t = np.linspace(0, 2 * np.pi, 100)
    ax.plot(0.4 + 0.9 * t / (2 * np.pi), 3.0 + 0.35 * np.sin(t), color=INK, lw=1.6)
    ax.text(0.85, 3.65, "body's rhythm", ha="center", va="bottom", fontsize=10, color=INK)
    ax.add_patch(Circle((3.6, 3.0), 0.75, fc="#EEF3F8", ec=INK, lw=1.2))
    ax.text(3.6, 3.0, "organ\nclock", ha="center", va="center", fontsize=10, color=INK)
    ax.text(3.6, 1.95, "damping λ", ha="center", va="top", fontsize=10, color=INK)
    ax.add_patch(FancyArrowPatch((1.45, 3.0), (2.8, 3.0), arrowstyle="-|>", mutation_scale=14, color=BLUE, lw=2))
    ax.text(2.12, 3.15, "drive K", ha="center", va="bottom", fontsize=10, color=BLUE)
    ax.add_patch(FancyArrowPatch((3.6, 4.75), (3.6, 3.8), arrowstyle="-|>", mutation_scale=12, color=MUTED, lw=1.2))
    ax.text(3.6, 4.85, "local noise σ", ha="center", va="bottom", fontsize=10, color=MUTED)
    ax.text(0.3, 0.95, "shared rhythm ~ (K / λ)²", ha="left", va="center", fontsize=10, color=INK)
    ax.text(0.3, 0.3, "own noise ~ σ² / λ", ha="left", va="center", fontsize=10, color=INK)
    ax.set_xlim(0, 4.8)
    ax.set_ylim(0, 5.6)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")


def plane(ax, o, b):
    x, y = np.log(o.amp_corr ** 2), np.log(o.psi_corr)
    ax.scatter(x, y, s=34, c=[COLOR[baboon_system(c)] for c in o.index], edgecolor="white", lw=0.4, zorder=3)
    xs = np.linspace(x.min() - 0.2, x.max() + 0.2, 50)
    for sl, lab in LADDER:
        ys = y.mean() + sl * (xs - x.mean())
        ax.plot(xs, ys, color=MUTED, lw=1.0, ls="--", zorder=1)
        ax.text(xs[-1] + 0.08, ys[-1], lab.replace("\n", " "), ha="left", va="center", fontsize=9, color=MUTED)
    ax.plot(xs, y.mean() + b * (xs - x.mean()), color=INK, lw=2, zorder=2)
    ax.text(xs[-1] + 0.08, y.mean() + b * (xs[-1] - x.mean()), "clock genes", ha="left", va="center", fontsize=9,
            color=INK, fontweight="bold")
    ax.set_xlim(xs[0] - 0.1, xs[-1] + 1.9)
    ax.set_xlabel("shared rhythm [log]")
    ax.set_ylabel("own noise [log]")


def slopes(ax, comp, clock, icu=None):
    rows = [(2, "clock genes,\nacross organs", clock)]
    if icu is not None:
        rows.append((3, "clock genes, within\norgans: intensive care", icu))
    rng = np.random.default_rng(0)
    ax.scatter(comp, 1 + rng.uniform(-0.22, 0.22, len(comp)), s=14, color=COMP, zorder=2)
    for yv, _, r in rows:
        ax.plot([r.lo90, r.hi90], [yv, yv], color=INK, lw=1.8, zorder=2)
        ax.scatter([r.value], [yv], s=60, color=INK, zorder=3)
    top = max(yv for yv, _, _ in rows) + 0.75
    for sl, lab in LADDER:
        ax.plot([sl, sl], [0.4, top - 0.15], color=MUTED, lw=0.8, ls="--", zorder=1)
        ax.text(sl, top, lab, ha="center", va="bottom", fontsize=9, color=MUTED)
    ax.set_yticks([1] + [yv for yv, _, _ in rows], ["rhythmic output\ngenes, across organs"] + [l for _, l, _ in rows])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(0.4, top + 0.75)
    ax.set_xlim(-0.35, 1.25)
    ax.set_xlabel("own-noise slope")


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    o = pd.read_csv(SRC / "organs_14_genes.csv", index_col="organ")
    t = pd.read_csv(SRC / "tests.csv").set_index(["readout", "slope"])
    b = float(np.polyfit(np.log(o.amp_corr ** 2), np.log(o.psi_corr), 1)[0])
    assert abs(b - t.loc[("14 genes", "b_t corrected"), "value"]) < 1e-6
    comp = pd.read_csv(SRC / "a407/companions_unread.csv").query("used >= 15").b_t
    clock = pd.read_csv(SRC / "a407/tests_clock.csv").query(
        "readout == '14 genes' and waveform == 'baboon-fitted' and slope == 'b_t corrected'").iloc[0]
    k = pd.read_csv(ICU / "score_kappa.csv").query("gene_set == '14 genes' and design == 'matched'").iloc[0]
    icu = pd.Series({"value": k.kappa, "lo90": k.lo90, "hi90": k.hi90})
    print(f"organs {len(o)}; b_t (GTEx waveform) {b:.3f}; clock (baboon waveform) {clock.value:.3f} "
          f"({clock.lo90:.3f}-{clock.hi90:.3f}); companions {len(comp)}, q05/median/q95 {comp.quantile(0.05):.3f} / "
          f"{comp.median():.3f} / {comp.quantile(0.95):.3f}, at or below clock {(comp <= clock.value).mean():.3f}; "
          f"ICU kappa {icu.value:.3f} ({icu.lo90:.3f}-{icu.hi90:.3f})")
    for name, extra in (("oscillator_frame", None), ("oscillator_frame_icu", icu)):
        lay = pf.Layout.slide("ABC", kind="wide", col_ratios=[0.9, 1, 1])
        frame(lay.axes["A"])
        plane(lay.axes["B"], o, b)
        slopes(lay.axes["C"], comp, clock, extra)
        fig = lay.finalize()
        print(name, pf.collisions(fig))
        pf.save(fig, OUT / name)


if __name__ == "__main__":
    main()
