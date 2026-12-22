"""A553 (registered 2026-12-22): is the clock volume of a mouse organ set at or before transcription? The timed companion of A548.

Twelve organs of mice killed every 6 h over two days (Zhang 2014). z: first harmonic of an organ's four clock states of one day, on the
mouse waveform, in mature mRNA (spliced reads) and pre-mRNA (unspliced); volume = log |z|.
    s_T = cov(volume in pre-mRNA, volume in mRNA) / var(volume in mRNA)    over organs, each product between the two days
  --stage power   simulated counts at the real design; the pre-mRNA rhythm is not read
  --stage score   P553.0, H553.1 and the descriptive readouts (run once, after the power note is committed)
Counts: `count_mouse.py`. Outputs (`../output/`): power.csv, decidable.csv | estimates.csv, organs.csv, without_one_organ.csv, tests.csv.

    /home/maxine/miniconda3/envs/sccc/bin/python paper/exploratory/A553_mouse_volume_premrna/scripts/a553.py --stage power
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
from clocksync._core.plane import FLOOR, gene_weights, projector  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from clocksync.waveform import mouse  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT, COUNTS = HERE.parents[1] / "output", DATA / "recount3_a553"
MIN_COUNT = 20  # median unspliced count of a gene in every organ
BRAIN, TRIO = ["Bstm", "Cer", "Hyp"], ["PER1", "PER2", "NR1D1"]
HOURS = 12 / np.pi
SEED, N_SIM, N_BOOT = 553, 300, 2000
Z95 = 1.96  # 95 % intervals (amendment of the power stage; 90 % let 0.077 of the data sets at 0.5 pass, 0.07 allowed)
KINDS = ("spl", "unspl")


def load():
    """{kind: samples x genes}, {kind: depth} and the samples (organ, ct), ordered by organ and time."""
    samples = pd.read_csv(COUNTS / "samples.csv").sort_values(["organ", "ct"]).reset_index(drop=True)
    counts = pd.read_csv(COUNTS / "counts.csv").assign(gene=lambda t: t.gene.map(canonical))
    counts = {k: t.pivot(index="sample", columns="gene", values="count").loc[samples["sample"]].round() for k, t in counts.groupby("kind")}
    depth = dict(spl=samples.auc_exonic / samples.read_len, unspl=(samples.auc_all - samples.auc_exonic) / samples.read_len)
    low = counts["unspl"].groupby(samples.organ.to_numpy()).median().min()
    genes = [g for g in mouse().genes if low.get(g, 0) >= MIN_COUNT]  # a gene without an intron of its own has none
    return {k: t[genes].to_numpy(float) for k, t in counts.items()}, {k: d.to_numpy(float) for k, d in depth.items()}, samples, mouse().subset(genes)


class Design:
    """Organs x 8 times: turns states into the rhythm of every organ and day."""

    def __init__(self, samples):
        self.organs = list(dict.fromkeys(samples.organ))
        self.ct = samples.ct.to_numpy(float).reshape(len(self.organs), 8)
        assert (np.diff(self.ct, axis=1) == 6).all()
        self.turn = np.exp(-1j * self.ct / HOURS)

    def states(self, counts, depth, waveform) -> np.ndarray:
        """Clock states, organ x time."""
        y = np.log(np.maximum(counts, FLOOR) / depth[:, None])
        return (y @ projector(waveform, gene_weights(counts)).T @ [1, 1j]).reshape(self.ct.shape)

    def rhythm(self, states) -> np.ndarray:
        """First harmonic of each day (organ x 2); a day holds four times a quarter of a cycle apart, so the mean drops out."""
        return (states * self.turn).reshape(len(self.organs), 2, 4).mean(-1)

    def fitted(self, states) -> tuple[np.ndarray, np.ndarray]:
        """Mean plus one rhythm over both days, and the deviations from it scaled for the fitted parameters."""
        z = self.rhythm(states).mean(-1, keepdims=True)
        fit = states.mean(-1, keepdims=True) + z * np.conj(self.turn)
        return fit, (states - fit) * np.sqrt(8 / 6)


def slope(z, organs=slice(None)) -> float:
    s, u = (np.log(np.abs(z[k][organs])) for k in KINDS)
    c = lambda a, b: np.cov(a, b)[0, 1]  # noqa: E731
    return float((c(u[:, 0], s[:, 1]) + c(u[:, 1], s[:, 0])) / 2 / c(s[:, 0], s[:, 1]))


def lead(z) -> float:
    turn = z["unspl"].mean(-1) / z["spl"].mean(-1)
    return float(np.angle(np.mean(turn / np.abs(turn))) * HOURS)


def power():
    counts, depth, samples, waveform = load()
    design, rng = Design(samples), np.random.default_rng([SEED, 1])
    means = {k: x.reshape(len(design.organs), 8, -1).mean(1) for k, x in counts.items()}
    mrna = design.states(counts["spl"], depth["spl"], waveform)
    volume = np.log(np.abs(design.rhythm(mrna).mean(-1)))
    phase, own = np.angle(design.rhythm(mrna).mean(-1)), design.fitted(mrna)[1].std(-1) / np.sqrt(2)
    print("genes", waveform.genes, "\nmedian unspliced count per gene", np.median(counts["unspl"], 0).round(0), "\nSD of the log volume in mRNA", volume.std(ddof=1).round(3))

    def simulated(s_T):
        size = dict(spl=volume, unspl=volume.mean() + s_T * (volume - volume.mean()) + np.log(1.3))
        turn = dict(spl=phase, unspl=phase + 1.5 / HOURS)
        deviation = rng.normal(0, 1, (*mrna.shape, 2)) @ [1, 1j] * own[:, None]
        out = {}
        for k, sd in zip(KINDS, (0.15, 0.25)):
            beta = np.exp(size[k] + 1j * turn[k])[:, None] * np.conj(design.turn) + deviation
            log_rate = np.stack([beta.real, beta.imag], -1) @ waveform.X.T + rng.normal(0, sd, (*beta.shape, len(waveform.genes)))
            x = rng.poisson(means[k][:, None] * np.exp(log_rate - log_rate.var(1, keepdims=True) / 2))
            out[k] = design.rhythm(design.states(x.reshape(-1, len(waveform.genes)), np.full(len(samples), 1e8), waveform))
        return slope(out), lead(out)
    rows = []
    for s_T in (1.0, 0.5, 0.0):
        x = np.array([simulated(s_T) for _ in range(N_SIM)])
        sd = x[:, 0].std(ddof=1)
        rows.append(dict(truth=s_T, s_T=x[:, 0].mean(), sd=sd, above_half=np.mean(x[:, 0] - Z95 * sd > .5), below_half=np.mean(x[:, 0] + Z95 * sd < .5),
                         lead_h=x[:, 1].mean(), lead_sd=x[:, 1].std(ddof=1)))
    P = pd.DataFrame(rows).set_index("truth")
    P.to_csv(OUT / "power.csv")
    decidable = bool(P.above_half[1.0] >= .8 and P.above_half[.5] <= .07 and P.below_half[0.0] >= .8)
    pd.Series({"H553.1": decidable, "genes": ";".join(waveform.genes)}).to_csv(OUT / "decidable.csv")
    print(P.round(3).to_string(), "\ndecidable:", decidable)


def score():
    counts, depth, samples, waveform = load()
    design, outside = Design(samples), None
    outside = np.array([o not in BRAIN for o in design.organs])
    core = waveform.drop(TRIO)
    kept = [waveform.genes.index(g) for g in core.genes]

    def read(counts, waveform, label, organs=slice(None)):
        states = {k: design.states(counts[k], depth[k], waveform) for k in KINDS}
        z, rng = {k: design.rhythm(b) for k, b in states.items()}, np.random.default_rng([SEED, 2])
        fits, draws = {k: design.fitted(b) for k, b in states.items()}, []
        for _ in range(N_BOOT):
            pick = rng.integers(0, 8, design.ct.shape)
            drawn = {k: design.rhythm(fit + np.take_along_axis(own, pick, 1)) for k, (fit, own) in fits.items()}
            draws.append((slope(drawn, organs), lead({k: v[organs] for k, v in drawn.items()})))
        lo, hi = np.quantile(draws, [.025, .975], axis=0)
        return z, dict(readout=label, s_T=slope(z, organs), s_T_lo=lo[0], s_T_hi=hi[0], lead_h=lead({k: v[organs] for k, v in z.items()}), lead_lo=lo[1], lead_hi=hi[1])
    z, main = read(counts, waveform, "12 organs")
    E = pd.DataFrame([main, read(counts, waveform, "outside the brain", outside)[1], read({k: x[:, kept] for k, x in counts.items()}, core, "core loop")[1]])
    E.to_csv(OUT / "estimates.csv", index=False)
    turn = z["unspl"].mean(-1) / z["spl"].mean(-1)
    organs = pd.DataFrame(dict(organ=design.organs, volume_mrna=np.log(np.abs(z["spl"].mean(-1))), volume_premrna=np.log(np.abs(z["unspl"].mean(-1))), lead_h=np.angle(turn) * HOURS))
    organs.to_csv(OUT / "organs.csv", index=False)
    out = pd.Series({o: slope(z, np.arange(len(design.organs)) != i) for i, o in enumerate(design.organs)}, name="s_T")
    out.to_csv(OUT / "without_one_organ.csv")
    control = bool(main["lead_lo"] > 0 and main["lead_hi"] < 6)
    reading = "at or before transcription" if main["s_T_lo"] > .5 else "after transcription" if main["s_T_hi"] < .5 else "undecided"
    pd.DataFrame([dict(test="P553.0", passes=control, reading=f"lead {main['lead_h']:.2f} h"),
                  dict(test="H553.1", passes=bool(control and main["s_T_lo"] > .5), reading=reading if control else "not read")]).to_csv(OUT / "tests.csv", index=False)
    print(E.round(3).T.to_string(), "\n", organs.round(3).to_string(index=False), "\nwithout one organ", round(out.min(), 3), round(out.max(), 3),
          "\nSD of the log loss by stability", round(float(np.log(np.cos(np.clip(organs.lead_h, 0, 5.9) / HOURS)).std()), 3), "| SD of the log volume", round(organs.volume_mrna.std(), 3),
          "| Spearman", round(organs.volume_mrna.corr(organs.volume_premrna, method="spearman"), 3))
    print((OUT / "tests.csv").read_text())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    power() if a.stage == "power" else score()
