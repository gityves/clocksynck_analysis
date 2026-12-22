"""A548 (registered 2026-12-22): is an organ's clock volume set at or before transcription, or after it?

Mature-mRNA (spliced) and pre-mRNA (unspliced) clock states of every organ are read on one host: the clock state that the donor's other
organs share in their mature mRNA. Volume: log |z|^2 of an organ's loading, sampling noise removed.
    s_T = cov(volume in pre-mRNA, volume in mRNA) / var(volume in mRNA)    over organs,
each product taken between two disjoint halves of the donors, so that noise and what a sample's two counts share drop out.
  --stage power   simulated counts at the real design (donors x organs; mean counts per organ and gene, no clock statistic)
  --stage score   H548.1-2, P548.0 and the descriptive readouts (run once, after the power note is committed)
Counts: `count_clock.py` (`$SCCC_DATA/recount3_a548`). Outputs (`../output/`): design.csv, power.csv, decidable.csv | tests.csv,
estimates.csv, organs.csv. Aggregates only.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A548_volume_premrna/scripts/a548.py --stage power
"""
import argparse
import sys
import time
import warnings
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(HERE.parent))
import clocksync as cs  # noqa: E402
from clocksync._core import host as core  # noqa: E402
from common import gtex  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT, COUNTS = HERE.parents[1] / "output", DATA / "recount3_a548"
ORGANS = PAPER / "exploratory" / "A294_floor" / "output" / "tissues.csv"
MIN_COUNT = 20  # median unspliced count of a gene in every organ
TRIO = ["PER1", "PER2", "NR1D1"]
HOURS = 12 / np.pi
SEED, N_HALF, N_BOOT, N_SIM, JOBS = 548, 200, 500, 100, 4
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)


# ---- data ------------------------------------------------------------------------------------------------------------
def design_counts():
    """(samples with donor and organ, mean counts per organ x kind x gene over the samples counted so far)."""
    jobs = pd.read_parquet(COUNTS / "jobs.parquet").set_index("sample")
    jobs = jobs[jobs.hardy.isin([1, 2])]
    have = [s for s in jobs.index if (COUNTS / "shards" / f"{s}.csv").exists()]
    counted = pd.concat({s: pd.read_csv(COUNTS / "shards" / f"{s}.csv") for s in have}, names=["sample"]).reset_index("sample")
    counted["organ"] = counted["sample"].map(jobs.tissue)
    return jobs, counted.groupby(["organ", "kind", "gene"])["count"]


def pseudobulks():
    """Spliced and unspliced tables (donor, compartment, depth, clock genes) of the fast deaths. Depths: coverage of all exons, of all introns
    (recount3's sums; against A532's sums over every gene in 606 skin samples r = 0.993 and 0.987 in logs)."""
    counts, samples = pd.read_parquet(COUNTS / "clock_counts.parquet"), pd.read_parquet(COUNTS / "samples.parquet")
    samples = samples[samples.hardy.isin([1, 2])]
    out = {}
    for kind, depth in (("spl", samples.auc_exonic), ("unspl", samples.intron_sum)):
        t = counts[kind].loc[samples.index].round()
        out[kind] = t.assign(donor=samples.subject.astype(str), compartment=samples.tissue.astype(str), depth=depth / samples.read_len).reset_index(drop=True)
    return out


def usable(medians) -> list:
    """Clock genes with enough unspliced reads in every organ."""
    low = medians.unstack("organ").min(axis=1)
    return [g for g in cs.gtex().genes if low.get(g, 0) >= MIN_COUNT]


# ---- volumes ---------------------------------------------------------------------------------------------------------
class Reader:
    """Loadings of both kinds of RNA on the host of the other organs' mature mRNA (or on the time of death)."""

    def __init__(self, tables, waveform, hours=None):
        data = {}
        for kind, table in tables.items():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                data[kind] = cs.Dataset(table[["donor", "compartment", "depth", *waveform.genes]], anchors=None, waveform=waveform).data
        self.data, self.organs = data, sorted(set(data["spl"].compartment) & set(data["unspl"].compartment))
        full = core.host(data["spl"], self.organs, max_iter=3000)
        if hours is None:
            hosts = [core.host(data["spl"], self.organs, exclude=k, max_iter=3000) for k in self.organs]
        else:  # the host state is the recorded time itself
            hours = hours.reindex(full.resections)
            known = np.isfinite(hours.to_numpy(float))
            phase = hours.to_numpy(float)[known] / HOURS
            timed = replace(full, resections=full.resections[known], f=np.column_stack([np.cos(phase), np.sin(phase)]), f_cov=np.zeros((known.sum(), 2, 2)))
            hosts = [timed] * len(self.organs)
        self.hosts = dict(zip(self.organs, hosts))
        self.scale = {k: self._scale(full, h) for k, h in self.hosts.items()}
        self.donors = np.array(sorted(set(data["spl"].resection)))
        self.rows = {(kind, k): core.host_rows(d, k, self.hosts[k]) for kind, d in data.items() for k in self.organs}
        self.row_of = {(kind, k): {data[kind].resection[i]: np.array([i]) for i in rows} for (kind, k), (rows, _) in self.rows.items()}

    @staticmethod
    def _scale(full, h) -> complex:
        """A host is defined up to the loading of its reference organ: put every organ's loadings on the scale of the full host."""
        if h.ref == full.ref:
            return 1.0
        of = dict(zip(full.compartments, full.z))
        z = np.array([of[c] for c in h.compartments])
        return complex(np.sum(np.conj(h.z) * z) / np.sum(np.abs(h.z) ** 2))

    def loadings(self, kind, donors) -> tuple[np.ndarray, np.ndarray]:
        """Per organ: complex loading and log |z|^2 without its sampling noise (NaN below it), over `donors` (repeats allowed)."""
        unique, times = np.unique(donors, return_counts=True)
        z, volume = np.full(len(self.organs), np.nan, complex), np.full(len(self.organs), np.nan)
        for i, k in enumerate(self.organs):
            if times.max() == 1:
                e = core.on_host(self.data[kind], k, self.hosts[k], unique, rows=self.rows[kind, k])
            else:
                row_of = self.row_of[kind, k]
                drawn = [d for d in donors if d in row_of]
                if len(set(drawn)) < 5:
                    continue
                e = core.on_host_drawn(self.data[kind], k, self.hosts[k], drawn, row_of)
            z[i] = e["z"] * self.scale[k]
            if e["z2_debiased"] > 0:
                volume[i] = np.log(e["z2_debiased"] * abs(self.scale[k]) ** 2)
        return z, volume


def slope(reader, donors, n_half, rng) -> dict:
    """s_T over random halvings of the distinct donors (a repeated donor stays in one half)."""
    unique = np.unique(donors)
    num, den = [], []
    for _ in range(n_half):
        first = np.isin(donors, rng.choice(unique, len(unique) // 2, replace=False))
        s, u = ([reader.loadings(kind, donors[half])[1] for half in (first, ~first)] for kind in ("spl", "unspl"))
        read = np.isfinite(np.array([*s, *u])).all(0)
        if read.sum() < 5:
            continue
        c = lambda a, b: float(np.cov(a[read], b[read])[0, 1])  # noqa: E731
        num.append((c(u[0], s[1]) + c(u[1], s[0])) / 2)
        den.append(c(s[0], s[1]))
    return dict(s_T=np.mean(num) / np.mean(den), cov=np.mean(num), var=np.mean(den))


def lead(reader, donors) -> float:
    """Hours by which the pre-mRNA runs ahead of the mature mRNA, circular mean over organs."""
    z = reader.loadings("unspl", donors)[0] / reader.loadings("spl", donors)[0]
    z = z[np.isfinite(z)]
    return float(np.angle(np.mean(z / np.abs(z))) * HOURS)


# ---- power -----------------------------------------------------------------------------------------------------------
def simulated(jobs, means, waveform, table, s_T, rng, lead_h=1.5, gain=1.3, person_sd=0.35, gene_sd=(0.15, 0.25)):
    """Counts of a cohort in which the pre-mRNA volume of an organ follows its mRNA volume with slope `s_T`."""
    donors = np.array(sorted(set(jobs.subject)))
    state = dict(zip(donors, np.exp(rng.normal(0, person_sd, len(donors)) + 1j * rng.uniform(0, 2 * np.pi, len(donors)))))
    log_s = np.log(table.S) / 2
    out = {"spl": [], "unspl": []}
    for organ, rows in jobs.groupby("tissue"):
        offset = np.exp(1j * rng.normal(0, 1.5) / HOURS)
        shared = np.array([state[d] for d in rows.subject]) * offset
        own = rng.normal(0, np.sqrt(table.own[organ] / 2), (len(rows), 2)) @ [1, 1j]
        for kind, sd in zip(("spl", "unspl"), gene_sd):
            size = log_s[organ] if kind == "spl" else log_s.mean() + s_T * (log_s[organ] - log_s.mean()) + np.log(gain)
            beta = np.exp(size) * shared + own * np.exp(size - log_s[organ])
            beta = beta * (np.exp(1j * lead_h / HOURS) if kind == "unspl" else 1.0)
            mean = np.array([means[(kind, g, organ)] for g in waveform.genes])
            log_rate = np.column_stack([beta.real, beta.imag]) @ waveform.X.T + rng.normal(0, sd, (len(rows), len(mean)))
            counts = rng.poisson(mean * np.exp(log_rate - log_rate.var(0) / 2))
            out[kind].append(pd.DataFrame(counts, columns=list(waveform.genes)).assign(donor=rows.subject.to_numpy(), compartment=organ, depth=1e8))
    return {k: pd.concat(v, ignore_index=True) for k, v in out.items()}


def power():
    jobs, counted = design_counts()
    genes = usable(counted.median().xs("unspl", level="kind"))
    wf, table = cs.gtex().subset(genes), pd.read_csv(ORGANS, index_col="tissue").loc[sorted(set(jobs.tissue))]
    means = counted.mean().unstack("organ").reindex(columns=table.index)
    means = means.T.fillna(means.mean(axis=1)).T.stack().to_dict()  # (kind, gene, organ); an organ not counted yet: mean of the others
    design = pd.DataFrame(dict(donors=jobs.groupby("tissue").subject.nunique(), counted=counted.size().xs(("unspl", genes[0]), level=("kind", "gene")),
                               median_unspliced=counted.median().xs("unspl", level="kind").unstack("gene")[genes].median(axis=1)))
    design.to_csv(OUT / "design.csv")
    say(f"{len(jobs)} samples, {jobs.subject.nunique()} donors, {len(table)} organs; genes used: {genes}")

    def one(s_T, r):
        rng = np.random.default_rng([SEED, 1, r])
        reader = Reader(simulated(jobs, means, wf, table, s_T, rng), wf)
        return slope(reader, reader.donors, 40, rng)["s_T"], lead(reader, reader.donors)
    rows = []
    for s_T in (1.0, 0.5, 0.0):
        x = np.array(Parallel(n_jobs=JOBS)(delayed(one)(s_T, r) for r in range(N_SIM)))
        sd = x[:, 0].std(ddof=1)
        rows.append(dict(truth=s_T, s_T=x[:, 0].mean(), sd=sd, above_half=np.mean(x[:, 0] - 1.645 * sd > .5), below_half=np.mean(x[:, 0] + 1.645 * sd < .5),
                         lead_h=x[:, 1].mean(), lead_sd=x[:, 1].std(ddof=1)))
        say(rows[-1])
    P = pd.DataFrame(rows).set_index("truth")
    P.to_csv(OUT / "power.csv")
    print(P.round(3).to_string())
    D = {"H548.1": bool(P.above_half[1.0] >= .8 and P.above_half[.5] <= .07 and P.below_half[0.0] >= .8), "genes": ";".join(genes)}
    pd.Series(D).to_csv(OUT / "decidable.csv")
    say(D)


# ---- score -----------------------------------------------------------------------------------------------------------
def intervals(reader, label, n_boot=N_BOOT, n_half=N_HALF):
    rng = np.random.default_rng([SEED, 2])
    est = slope(reader, reader.donors, n_half, rng) | dict(lead_h=lead(reader, reader.donors))

    def one(b):
        rng = np.random.default_rng([SEED, 3, b])
        drawn = rng.choice(reader.donors, len(reader.donors))
        return slope(reader, drawn, 8, rng)["s_T"], lead(reader, drawn)
    boot = np.array(Parallel(n_jobs=JOBS)(delayed(one)(b) for b in range(n_boot)))
    lo, hi = np.nanquantile(boot, [.05, .95], axis=0)
    out = dict(readout=label, s_T=est["s_T"], s_T_lo=lo[0], s_T_hi=hi[0], var_mrna=est["var"], lead_h=est["lead_h"], lead_lo=lo[1], lead_hi=hi[1],
               organs=len(reader.organs))
    say({k: round(v, 3) if isinstance(v, float) else v for k, v in out.items()})
    return out


def score():
    tables = pseudobulks()
    medians = pd.concat([t.groupby("compartment").median(numeric_only=True).assign(kind=k) for k, t in tables.items()])
    genes = usable(medians[medians.kind == "unspl"].drop(columns=["kind", "depth"]).rename_axis("organ").stack().swaplevel())
    registered = pd.read_csv(OUT / "decidable.csv", index_col=0).loc["genes"].iloc[0].split(";")
    say("genes", genes, "| power stage", registered)
    wf = cs.gtex().subset(genes)
    main = Reader(tables, wf)
    say("hosts fitted")
    rows = [intervals(main, "untimed, on the other organs' clock")]
    _, donors = gtex.load(tissues=main.organs[:1] + main.organs, genes="clock")
    rows.append(intervals(Reader(tables, wf, donors.tod.set_axis(donors.index.astype(str))), "timed, on the hour of death", 200))
    rows.append(intervals(Reader(tables, wf.drop([g for g in TRIO if g in genes])), "core loop", 200))
    E = pd.DataFrame(rows)
    E.to_csv(OUT / "estimates.csv", index=False)
    z = {k: main.loadings(k, main.donors) for k in ("spl", "unspl")}
    organs = pd.DataFrame(dict(organ=main.organs, donors=[len(main.rows["spl", k][0]) for k in main.organs], volume_mrna=z["spl"][1] / 2, volume_premrna=z["unspl"][1] / 2,
                               lead_h=np.angle(z["unspl"][0] / z["spl"][0]) * HOURS))
    organs.to_csv(OUT / "organs.csv", index=False)
    print(organs.round(3).to_string(index=False))
    out = []
    for k in main.organs:  # one organ out
        part = organs[organs.organ != k]
        out.append(np.polyfit(part.volume_mrna, part.volume_premrna, 1)[0])
    say("plain slope", round(np.polyfit(organs.volume_mrna, organs.volume_premrna, 1)[0], 3), "without one organ", round(min(out), 3), round(max(out), 3),
        "Spearman", round(organs.volume_mrna.corr(organs.volume_premrna, method="spearman"), 3),
        "SD of the log loss by stability", round(float(np.log(np.cos(np.clip(organs.lead_h, 0, 5.9) / HOURS)).std()), 3), "SD of the log volume", round(organs.volume_mrna.std(), 3))
    m, t = E.iloc[0], E.iloc[1]
    control = bool(m.lead_lo > 0 and m.lead_hi < 6)
    read = lambda r: "at or before transcription" if r.s_T_lo > .5 else "after transcription" if r.s_T_hi < .5 else "undecided"  # noqa: E731
    V = [dict(test="P548.0", passes=control, reading=f"lead {m.lead_h:.2f} h"), dict(test="H548.1", passes=bool(control and m.s_T_lo > .5), reading=read(m)),
         dict(test="H548.2", passes=bool(control and t.s_T_lo > .5), reading=read(t))]
    pd.DataFrame(V).to_csv(OUT / "tests.csv", index=False)
    print(E.round(3).T.to_string())
    print(pd.DataFrame(V).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    power() if a.stage == "power" else score()
