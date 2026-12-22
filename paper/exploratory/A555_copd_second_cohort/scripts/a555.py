"""A555 (registered 2026-12-22): is the lung clock quieter in COPD in living patients of two independent surgical cohorts?

GSE57148 (RNA-seq FPKM, lung-cancer resections) and GSE47460 (LTRC, two Agilent platforms; COPD GOLD 1-2 against controls).
W = trace of the clock-plane covariance of an arm (states centred per arm and stratum; GSE47460 also without age and sex);
L = inverse-null-variance mean over strata of log(W_COPD / W_control). Organised part O = W less the genes' own variances.

Stages: power (balance, gate of the controls, label nulls; prints no observed contrast) | score.

    RUN_CAP_GB=10 paper/common/run.sh paper/exploratory/A555_copd_second_cohort/scripts/a555.py --stage power | score
Outputs (`../output/<stage>/`): balance.csv, gate.csv, power.csv | tests.csv, strata.csv, companions.csv.
"""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

import clocksync as cs
from clocksync._core.pattern import likelihood_test
from clocksync.config import limit_threads
from clocksync.paired import log_expr, projector, pseudo_waveforms

DATA = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
OUT = Path(__file__).resolve().parents[1] / "output"
SEED, N_PERM, N_BOOT, N_SETS = 555, 5000, 2000, 200
CORE = ("ARNTL", "CLOCK", "NPAS2", "NR1D1", "NR1D2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "DBP", "TEF")
GTEX_LUNG, TIMED = -0.53, 0.82 ** 2


# ---- data: per stratum a table of log2 expression (samples x genes) and a sample sheet ------------------------------------
def gse57148():
    x = pd.read_csv(DATA / "gse57148/GSE57148_COPD_FPKM_Normalized.txt.gz", sep="\t", index_col=0).T
    x = np.log2(x.loc[:, x.median() >= 1] + 0.01)
    return x, pd.DataFrame(dict(case=x.index.str.endswith("-COPD"), severe=False), index=x.index)


def gse47460(platform):
    f = DATA / f"gse47460/GSE47460-{platform}_series_matrix.txt.gz"
    x = pd.read_csv(f, sep="\t", comment="!", index_col=0)
    skip = next(i for i, l in enumerate(open(DATA / f"gse47460/{platform}.txt", errors="replace")) if l[0] not in "#!^")
    a = pd.read_csv(DATA / f"gse47460/{platform}.txt", sep="\t", skiprows=skip, low_memory=False).set_index("ID").GENE_SYMBOL
    x.index = a.reindex(x.index)
    x = x[x.index.notna() & ~x.index.duplicated()].T
    fields = {}
    for line in pd.io.common.gzip.open(f, "rt", errors="replace"):
        if line.startswith("!Sample_characteristics_ch1"):
            for gsm, cell in zip(x.index, line.rstrip("\n").split("\t")[1:]):
                key, _, value = cell.strip('"').partition(":")
                fields.setdefault(gsm, {})[key.strip()] = value.strip()
        elif line.startswith("!series_matrix_table_begin"):
            break
    s = pd.DataFrame(fields).T.reindex(x.index)
    gold = s["gold stage"].fillna("").str[:1]
    copd, control = s["disease state"].str.startswith("Chronic"), s["disease state"] == "Control"
    s = pd.DataFrame(dict(case=copd, severe=copd & gold.isin(["3", "4"]), age=s.age.astype(float), male=(s.Sex == "1-Male").astype(float),
                          ever=s["smoker?"].isin(["1-Current", "2-Ever (>100)"])))
    keep = control | (copd & gold.isin(["1", "2", "3", "4"]))
    return x[keep], s[keep]


# ---- readouts --------------------------------------------------------------------------------------------------------------
class Stratum:
    """Log expression of the genes of one waveform, centred per arm (and without age and sex, slopes common to the arms)."""

    def __init__(self, x, sheet, waveform):
        y = log_expr(x[list(waveform.genes)]).to_numpy(float)
        self.case = sheet.case.to_numpy(bool)
        self.L = projector(x, waveform, counts=False)
        design = np.column_stack([self.case, ~self.case] + [sheet[c] - sheet[c].mean() for c in ("age", "male") if c in sheet]).astype(float)
        self.y = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
        self.z = self.y @ self.L.T
        self.own = self.y ** 2 @ (self.L ** 2).sum(0)  # per sample: the genes' own variances seen in the plane

    def W(self, rows):
        z = self.z[rows]
        return ((z - z.mean(0)) ** 2).sum() / (len(rows) - 1)

    def O(self, rows):
        y = self.y[rows] - self.y[rows].mean(0)
        return self.W(rows) - (y ** 2 @ (self.L ** 2).sum(0)).sum() / (len(rows) - 1)

    def ratio(self, case):
        return np.log(self.W(np.flatnonzero(case)) / self.W(np.flatnonzero(~case)))

    def organised(self, case):
        return (self.O(np.flatnonzero(case)) - self.O(np.flatnonzero(~case))) / self.O(np.arange(len(case)))


def nulls(strata, rng, n_perm=N_PERM):
    """Label nulls of L_s and D_s: strata x draws."""
    draws = [[(s.ratio(c), s.organised(c)) for c in (rng.permutation(s.case) for _ in range(n_perm))] for s in strata]
    return np.moveaxis(np.array(draws), -1, 0)


def boot(strata, weights, rng):
    out = []
    for _ in range(N_BOOT):
        v = 0
        for s, w in zip(strata, weights):
            a, b = (rng.choice(r, len(r)) for r in (np.flatnonzero(s.case), np.flatnonzero(~s.case)))
            v += w * np.log(s.W(a) / s.W(b))
        out.append(v)
    return np.quantile(out, [0.05, 0.95])


def contrast(strata, rng, observed=True):
    null_L, null_D = nulls(strata, rng)
    weights = 1 / null_L.var(1)
    weights /= weights.sum()
    pooled, pooled_D = weights @ null_L, weights @ null_D
    r = dict(n_case=sum(int(s.case.sum()) for s in strata), n_control=sum(int((~s.case).sum()) for s in strata), null_sd=pooled.std(),
             mde80=2.49 * pooled.std(), null_sd_D=pooled_D.std(), mde80_D=2.49 * pooled_D.std())
    if observed:
        L_s, D_s = np.array([s.ratio(s.case) for s in strata]), np.array([s.organised(s.case) for s in strata])
        L, D = weights @ L_s, weights @ D_s
        lo, hi = boot(strata, weights, rng)
        r |= dict(L=L, lo90=lo, hi90=hi, p_lower=(1 + (pooled <= L).sum()) / (1 + N_PERM), p_upper=(1 + (pooled >= L).sum()) / (1 + N_PERM),
                  D_O=D, D_p_lower=(1 + (pooled_D <= D).sum()) / (1 + N_PERM))
    return r, weights


def matched(sheet):
    """1:1 pairs exact on sex, age within 5 years, nearest first."""
    free, keep = set(sheet.index[~sheet.case]), []
    for i in sheet.index[sheet.case]:
        d = {j: abs(sheet.age[i] - sheet.age[j]) for j in sorted(free) if sheet.male[i] == sheet.male[j]}
        if d and min(d.values()) <= 5:
            j = min(d, key=d.get)
            free.remove(j)
            keep += [i, j]
    return sheet.index.isin(keep)


def gate(x, sheet, waveform, rng):
    """The paper's pattern test on the controls."""
    s = Stratum(x, sheet, waveform)
    t = pd.DataFrame(np.exp(s.y[~s.case]) * 1e3, columns=list(waveform.genes)).assign(depth=1.0)
    return likelihood_test(t, waveform, 1000, rng)


def main(stage):
    limit_threads(4)
    out = OUT / stage
    out.mkdir(parents=True, exist_ok=True)
    data = dict(GSE57148=gse57148(), GSE47460_GPL14550=gse47460("GPL14550"), GSE47460_GPL6480=gse47460("GPL6480"))
    full = cs.gtex()
    genes = set.intersection(*(set(x.columns) for x, _ in data.values()))
    waveform = full.drop([g for g in full.genes if g not in genes])
    core = waveform.drop([g for g in waveform.genes if g not in CORE])
    print("genes", len(waveform.genes), "missing", sorted(set(full.genes) - genes), flush=True)
    primary = {k: (x[~s.severe], s[~s.severe]) for k, (x, s) in data.items()}

    rng = np.random.default_rng([SEED, 0])
    rows = []
    for k, (x, s) in primary.items():
        g = gate(x, s, waveform, rng)
        t = Stratum(x, s, waveform)
        c = np.flatnonzero(~t.case)
        rows.append(dict(stratum=k, n_case=int(s.case.sum()), n_control=int((~s.case).sum()), **g, W_control=t.W(c), r_control=t.O(c) / t.W(c)))
    G = pd.DataFrame(rows)
    use = [k for k, p in zip(G.stratum, G.p) if p < 0.05 or k == "GSE47460_GPL6480"]  # the small platform follows the gate of its cohort
    if "GSE47460_GPL14550" not in use:
        use = [k for k in use if not k.startswith("GSE47460")]
    G["used"] = G.stratum.isin(use)
    G.to_csv(out / "gate.csv", index=False)
    print(G.round(3).to_string(index=False), flush=True)
    pd.concat({k: s.groupby("case").agg({c: ["mean", "std"] for c in ("age", "male", "ever") if c in s} or {"case": "size"})
               for k, (x, s) in primary.items() if "age" in s}).to_csv(out / "balance.csv")
    if not use:
        return print("no stratum passes the gate: not decidable")

    ltrc = [k for k in use if k.startswith("GSE47460")]
    designs = dict(primary=[(k, *primary[k]) for k in use])
    designs |= {f"only_{k}": [(k, *primary[k])] for k in use}
    if ltrc:
        designs["matched"] = [(k, primary[k][0][m], primary[k][1][m]) for k in ltrc for m in [matched(primary[k][1])]]
        designs["ever_smokers"] = [(k, primary[k][0][primary[k][1].ever], primary[k][1][primary[k][1].ever]) for k in ltrc]
        designs["gold_3_4"] = [(k, x[m], s[m]) for k in ltrc for x, s in [data[k]] for m in [s.severe | ~s.case]]
    designs["core_loop"] = designs["primary"]
    rows = []
    for i, (name, parts) in enumerate(designs.items()):
        strata = [Stratum(x, s, core if name == "core_loop" else waveform) for _, x, s in parts]
        r, weights = contrast(strata, np.random.default_rng([SEED, 1, i]), observed=stage == "score")
        rows.append(dict(design=name, **r))
        if name == "primary":
            main_weights = weights
        print(name, "done", flush=True)
    T = pd.DataFrame(rows)
    if stage == "power":
        r = np.average(G.r_control[G.used], weights=main_weights)
        T["r_control"], T["expected_timed"] = r, np.log(1 - (1 - TIMED) * r)
        T["decidable_gtex_lung"] = T.mde80 <= -GTEX_LUNG
        T.to_csv(out / "power.csv", index=False)
        return print(T.round(3).to_string(index=False))

    rows = []
    for tag, kind in ((1, "matched"), (2, "responsive")):
        mean = pd.concat([x.mean().sub(x.mean().mean()) for _, x, _ in designs["primary"]], axis=1).dropna().mean(1) * np.log(2)
        for j, w in enumerate(pseudo_waveforms(mean, N_SETS, np.random.default_rng([SEED, 2, tag]), waveform, kind=kind)):
            strata = [Stratum(x, s, w) for _, x, s in designs["primary"]]
            rows.append(dict(kind=kind, set=j, L=main_weights @ [s.ratio(s.case) for s in strata]))
    C = pd.DataFrame(rows)
    C.to_csv(out / "companions.csv", index=False)
    q = C.groupby("kind").L.quantile([0.05, 0.5]).unstack()
    first = T.design == "primary"
    for kind in q.index:
        T.loc[first, f"{kind}_q05"], T.loc[first, f"{kind}_median"] = q.loc[kind, 0.05], q.loc[kind, 0.5]
    T.loc[first, "H555_1"] = (T.p_lower < 0.05) & (T.L < q[0.05].min()) & (T.L < 0)
    T.to_csv(out / "tests.csv", index=False)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    main(ap.parse_args().stage)
