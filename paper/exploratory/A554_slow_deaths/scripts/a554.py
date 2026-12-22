"""A554 (registered 2026-12-22): do the clocks of people who die slowly, without a ventilator, weaken as much as in intensive care?

Sudden deaths (Hardy 1-2), slow deaths (Hardy 4) and ventilated donors with a living brain, 16 solid tissues, one model of the rhythm the
organs share (`common.clock_strength`): a = change of its log variance against sudden deaths, g = the same for the organs' own variation;
age, sex, RIN, ischaemic time and COPD act on both and on the means.
  --stage power    SDs on the real data (no estimate is kept) and the recovery of planted changes on simulated data
  --stage score    H554.1-3 and the descriptive readouts (run once, after the power note is committed)
  --stage compass  the compass with the settings of A478 E1, slow against sudden deaths (paper mode; descriptive)
Outputs (`../output/`): design.csv, power.csv, recovery.csv, decidable.csv | tests.csv, estimates.csv, companions.csv, organs.csv, alignment.csv |
compass/. Aggregates only.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A554_slow_deaths/scripts/a554.py --stage power
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from scipy.stats import norm

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER), str(PAPER / "exploratory/A549_quieting_fingerprint/scripts")]
import a549 as A  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.compass.balance import imbalance, match  # noqa: E402
from clocksync.moments import off_plane  # noqa: E402
from clocksync.pairwise import companions  # noqa: E402
from common import clock_strength as C, gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
TISSUES = A.SOLID + A.MORE
MAIN = ("sudden", "slow", "intensive care")
COVARIATES = ["age", "male", "rin", "ischaemic", "copd"]
LOSS = -0.77  # shared rhythm in intensive care, living brain, one model (A549)
SEED, N_PERM, N_BOOT, N_SIM, Z90 = 554, 1000, 500, 50, 1.645
COLUMNS = ["a_slow", "a_icu", "more_than_half", "g_slow", "own_noise_stays", "total_slow"]
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)


# ---- design ------------------------------------------------------------------------------------------------------------
def donor_table() -> pd.DataFrame:
    """Group, covariates and place of death of every donor with a group and complete covariates."""
    ph = gtex.phenotypes(["COHORT", "DTHHRDY", "DTHVNT", "DTHVNTD", "AGE", "SEX", "MHCOPD", "DTHPLCE"])
    number = lambda c: pd.to_numeric(ph[c], errors="coerce")  # noqa: E731
    hardy, never = number("DTHHRDY"), number("DTHVNT") == 0
    group = pd.Series(np.nan, index=ph.index, dtype=object)
    group[hardy.isin([1, 2]) & never], group[(hardy == 3) & never], group[(hardy == 4) & never] = "sudden", "intermediate", "slow"
    group[(hardy == 0) & (number("DTHVNTD") / 24).between(0, 21) & ph.COHORT.eq("Postmortem")] = "intensive care"
    copd = number("MHCOPD")
    out = pd.DataFrame(dict(group=group, age=number("AGE") / 10, male=(number("SEX") == 1) * 1.0, copd=copd.where(copd.isin([0, 1])),
                            inpatient=ph.DTHPLCE.eq("Hospital inpatient")))
    q = A.sample_table(TISSUES, (0, 1, 2, 3, 4))
    return out.join(q.assign(ischaemic=q.ischaemic / 10), how="inner").dropna()


def covariates(donors: pd.DataFrame, groups=MAIN) -> tuple[pd.DataFrame, pd.Series]:
    """(one column per group against the first, then the covariates centred on these donors; permutation blocks)."""
    t = donors[donors.group.isin(groups)]
    x = pd.DataFrame({g: (t.group == g) * 1.0 for g in groups[1:]}).join(t[COVARIATES] - t[COVARIATES].mean())
    blocks = t.male.astype(str) + "|" + (t.age > t.age.median()).astype(str) + "|" + t.copd.astype(str)
    return x.loc[:, x.std() > 0], blocks


class Design:
    """Clock states of the donors of `x`, the fit, and the registered statistics of its batches."""

    def __init__(self, table, x, blocks, waveform=None, drop=None):
        ds = cs.Dataset(table[table.donor.isin(x.index)][["donor", "compartment", "depth", *(waveform or cs.gtex()).genes]],
                        anchors=sorted(set(table.compartment)), waveform=waveform or cs.gtex(), drop_genes=drop)
        n_groups = len([c for c in x if c not in COVARIATES])
        label = pd.Series(x.iloc[:, :n_groups].to_numpy() @ np.arange(1, n_groups + 1), index=x.index)
        self.d = C.States.from_dataset(ds, x).with_gene_noise(ds, label)
        order = pd.Index(self.d.donors)
        self.label, self.blocks = (s.set_axis(s.index.astype(str)).reindex(order).to_numpy() for s in (label, blocks))
        self.icu = list(x).index("intensive care") if "intensive care" in x else None

    def statistics(self, f) -> np.ndarray:
        """Batches x COLUMNS. total_slow: change of the shared variance plus the squared displacement of the group's mean along the clock."""
        a, g, p = f.a[:, 0], f.g[:, 0], f.params
        a_icu = np.full(len(a), np.nan) if self.icu is None else f.a[:, self.icu]
        gain, moved = p["G"] @ [1, 1j], p["D"][:, :, :, 0] @ [1, 1j]
        n = self.d.seen[self.label == 1].sum(0)
        v = np.sum(n * np.conj(gain) * moved, 1) / np.sum(n * np.abs(gain) ** 2, 1)
        size = np.exp(p["L"][:, 0]) ** 2 + p["L"][:, 1] ** 2 + np.exp(p["L"][:, 2]) ** 2
        return np.column_stack([a, a_icu, a - a_icu / 2, g, g - a / 2, np.log(np.exp(a) + np.abs(v) ** 2 / size)])

    def bootstrap(self, start, n, seed) -> np.ndarray:
        W = C.bootstrap_weights(len(self.d.donors), n, np.random.default_rng([SEED, seed]), self.label)
        return np.concatenate([self.statistics(C.estimate(self.d, weights=W[s], start=start)) for s in A.batches(n)])

    def permutations(self, start, n, seed) -> np.ndarray:
        """Labels of slow (1) and sudden (0) deaths exchanged within blocks; every other donor keeps its group."""
        rng, out = np.random.default_rng([SEED, seed]), []
        groups = [np.flatnonzero((self.blocks == b) & np.isin(self.label, [0, 1])) for b in np.unique(self.blocks)]
        for s in A.batches(n):
            X = np.repeat(self.d.x[None], s.stop - s.start, 0)
            for draw in X:
                for rows in groups:
                    draw[rows, 0] = self.d.x[rng.permutation(rows), 0]
            out.append(self.statistics(C.estimate(self.d, x=X, start=start)))
        return np.concatenate(out)

    def signed_z(self) -> float:
        """Signed likelihood-ratio z of the change of the shared rhythm in slow deaths."""
        try:
            full = C.estimate(self.d)
        except IndexError:  # the line search of the optimiser fails on some gene sets: start from the fit without group differences
            full = C.estimate(self.d, start=C.estimate(self.d, fixed=("a", "g")))
        without = C.estimate(self.d, start=full, fixed=(("a", 0),))
        return float(np.sign(full.a[0, 0]) * np.sqrt(max(2 * (full.loglik[0] - without.loglik[0]), 0)))


def companion_z(table, x, blocks, waveform) -> float:
    """`signed_z` of a companion gene set (NaN: not readable)."""
    warnings.simplefilter("ignore")
    torch.set_num_threads(1)
    try:
        return Design(table, x, blocks, waveform).signed_z()
    except (ValueError, IndexError, RuntimeError, np.linalg.LinAlgError):
        return np.nan


def clock_table() -> pd.DataFrame:
    return gtex.load(tissues=TISSUES, hardy=(0, 1, 2, 3, 4), genes="clock", depth="library_size", require_tod=False)[0]


# ---- power -------------------------------------------------------------------------------------------------------------
def power():
    donors, table = donor_table(), clock_table()
    x, blocks = covariates(donors)
    D = Design(table, x, blocks)
    d, t = D.d, donors.set_axis(donors.index.astype(str)).loc[D.d.donors]
    design = t.groupby("group")[["age", "male", "rin", "ischaemic", "copd", "inpatient"]].mean().assign(
        donors=t.groupby("group").size(), organs=pd.Series(d.seen.sum(1), index=t.index).groupby(t.group).mean())
    design.round(3).to_csv(OUT / "design.csv")
    print(design.round(2).to_string())
    start = C.estimate(d)
    sd = pd.DataFrame({"bootstrap": D.bootstrap(start, N_BOOT, 1).std(0, ddof=1), "permutation": D.permutations(start, 500, 2).std(0, ddof=1)}, index=COLUMNS)
    del start  # only the spread is kept: no estimate is looked at
    sd.loc[["a_icu"], "permutation"] = np.nan
    sd["used"] = sd.max(axis=1)
    effect = {"H554.1": ("a_slow", LOSS), "H554.2": ("more_than_half", LOSS / 2), "H554.3": ("own_noise_stays", -LOSS / 2)}
    P = pd.DataFrame({h: dict(statistic=c, effect=e, sd=sd.used[c], power=norm.cdf(abs(e) / sd.used[c] - Z90)) for h, (c, e) in effect.items()}).T
    P["decidable"] = P.power >= 0.8
    sd.to_csv(OUT / "spread.csv")
    P.to_csv(OUT / "power.csv")
    print(sd.round(3).to_string(), "\n", P.to_string())
    nuisance = C.estimate(d, fixed=("a", "g"))
    base, rows = {k: v[0].copy() for k, v in nuisance.params.items()}, []
    for truth, (a, icu, g) in {"as in intensive care": (LOSS, LOSS, 0), "none": (0, LOSS, 0), "half": (LOSS / 2, LOSS, 0), "damping": (LOSS, LOSS, LOSS / 2)}.items():
        q = {k: v.copy() for k, v in base.items()}
        q["a"][:2], q["g"][0], q["D"][:, :, :2] = (a, icu), g, 0
        draws = np.concatenate([D.statistics(C.estimate(C.simulate(d, q, np.random.default_rng([SEED, 3, r])), start=nuisance)) for r in range(N_SIM)])
        rows += [dict(truth=truth, planted_a=a, planted_g=g, statistic=c, mean=m, sd=s) for c, m, s in zip(COLUMNS, draws.mean(0), draws.std(0, ddof=1))]
        say(truth, dict(zip(COLUMNS, draws.mean(0).round(3))))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "recovery.csv", index=False)
    P.decidable.to_csv(OUT / "decidable.csv")
    say("decidable:", P.decidable.to_dict())


# ---- score -------------------------------------------------------------------------------------------------------------
def summary(label, D: Design, n_boot=N_BOOT, n_perm=N_PERM) -> dict:
    f = C.estimate(D.d)
    estimate, boot = D.statistics(f)[0], D.bootstrap(f, n_boot, 4)
    null = D.permutations(f, n_perm, 5) if n_perm else np.full((2, len(COLUMNS)), np.nan)
    sd = np.fmax(boot.std(0, ddof=1), null.std(0, ddof=1))
    out = dict(readout=label, slow=int((D.label == 1).sum()), sudden=int((D.label == 0).sum()))
    for c, e, s in zip(COLUMNS, estimate, sd):
        out |= {c: e, f"{c}_lo": e - Z90 * s, f"{c}_hi": e + Z90 * s}
    if n_perm:
        out["p"] = float((1 + np.sum(null[:, 0] <= estimate[0])) / (1 + n_perm))
    difference = boot[:, 0] - boot[:, 1]
    out |= dict(slow_minus_icu=estimate[0] - estimate[1], slow_minus_icu_lo=estimate[0] - estimate[1] - Z90 * difference.std(ddof=1),
                slow_minus_icu_hi=estimate[0] - estimate[1] + Z90 * difference.std(ddof=1), share=estimate[0] / estimate[1])
    say(label, {k: round(v, 3) for k, v in out.items() if isinstance(v, float)})
    return out


def apart(D: Design, n_boot=200) -> tuple[dict, pd.DataFrame]:
    """Slow and sudden deaths fitted on their own: median over the organs of the change of log S, and every organ."""
    keep = np.isin(D.label, [0, 1])
    d, case = D.d.take(keep), (D.label[keep] == 1).astype(float)
    d = d.with_x(np.column_stack([case, d.x[:, [i for i, c in enumerate(D.d.names) if c in COVARIATES]]]))
    start = A.start_of(d, True)
    organs = A.arms(d, case[None], np.ones((1, len(case))), start)[0][0]
    W = C.bootstrap_weights(len(case), n_boot, np.random.default_rng([SEED, 6]), case)
    boot = np.concatenate([np.median(A.arms(d, np.broadcast_to(case, W[s].shape), W[s], start)[0], axis=1) for s in A.batches(n_boot)])
    a, sd = float(np.median(organs)), boot.std(ddof=1)
    return (dict(readout="slow and sudden deaths fitted apart", slow=int(case.sum()), sudden=int((1 - case).sum()), a_slow=a, a_slow_lo=a - Z90 * sd, a_slow_hi=a + Z90 * sd),
            pd.DataFrame(dict(organ=d.organs, slow_donors=d.seen[case == 1].sum(0), change_log_S=organs)))


def score():
    donors = donor_table()
    x, blocks = covariates(donors)
    table = gtex.load(tissues=TISSUES, hardy=(0, 1, 2, 3, 4), genes="all", depth="library_size", require_tod=False)[0]
    pooled, rng, clock = table[table.donor.isin(x.index)], np.random.default_rng([SEED, 7]), cs.gtex()
    sets = {**{f"off_{i}": w for i, w in enumerate(off_plane(pooled, clock, 40, rng))},
            **{f"responsive_{i}": w for i, w in enumerate(companions(pooled, 200, "responsive", rng, clock))}}
    table = table[["donor", "compartment", "depth", *sorted(set(clock.genes) | {g for w in sets.values() for g in w.genes})]]
    main = Design(table, x, blocks)
    rows = [summary("slow deaths and intensive care against sudden deaths", main)]
    pd.DataFrame(rows).to_csv(OUT / "estimates.csv", index=False)
    z, keys = main.signed_z(), ["donor", "compartment", "depth"]
    families = pd.DataFrame(dict(set=list(sets), family=[name.split("_")[0] for name in sets], z=Parallel(n_jobs=6)(
        delayed(companion_z)(table[[*keys, *dict.fromkeys(w.genes)]], x, blocks, w) for w in sets.values())))
    families.to_csv(OUT / "companions.csv", index=False)
    # a set that cannot be read counts as reaching the clock
    q05 = families.fillna({"z": -np.inf}).groupby("family").z.quantile(0.05, interpolation="lower").to_dict()
    say("z", round(z, 2), "5th percentiles", q05, "unread", int(families.z.isna().sum()))

    # descriptive
    rows.append(summary("with intermediate deaths", Design(table, *covariates(donors, (*MAIN, "intermediate"))), 200, 0))
    f = C.estimate(Design(table, *covariates(donors, (*MAIN, "intermediate"))).d)
    rows[-1]["a_intermediate"] = float(f.a[0, 2])
    two = donors[donors.group.isin(["sudden", "slow"])].assign(sex=lambda t: t.male.astype(str), lung=lambda t: t.copd.astype(str))
    columns = ["age", "ischaemic", "sex", "lung"]
    matched = match(two, two.group, ("sudden", "slow"), columns)
    pd.DataFrame(dict(before=imbalance(two, two.group, ("sudden", "slow"), columns), after=imbalance(two, matched, ("sudden", "slow"), columns))).to_csv(OUT / "matching.csv")
    keep = set(matched.index) | set(donors.index[donors.group == "intensive care"])
    for label, part, options in (("slow and sudden deaths matched", donors[donors.index.isin(keep)], {}),
                                 ("without COPD", donors[donors.copd == 0], {}),
                                 ("hospital inpatients", donors[(donors.group != "slow") | donors.inpatient], {}),
                                 ("core loop", donors, dict(drop=A.TRIO))):
        rows.append(summary(label, Design(table, *covariates(part), **options), 200, 200))
    row, organs = apart(main)
    rows.append(row)
    organs.to_csv(OUT / "organs.csv", index=False)
    E = pd.DataFrame(rows)
    E.to_csv(OUT / "estimates.csv", index=False)
    alignment(donors)
    m = E.iloc[0]
    weaker, guard = bool(m.a_slow < 0 and m.p < 0.05 and z < min(q05.values())), bool(m.total_slow_hi < 0)
    decide = lambda lo, hi, below, above: below if hi < 0 else above if lo > 0 else "undecided"  # noqa: E731
    V = [dict(test="H554.1", passes=weaker and guard, reading="weaker without a ventilator" if weaker and guard else "weaker or gathered, not told apart" if weaker else "not shown"),
         dict(test="H554.2", passes=bool(m.more_than_half_hi < 0), reading=decide(m.more_than_half_lo, m.more_than_half_hi, "more than half of the loss of intensive care", "less than half")),
         dict(test="H554.3", passes=bool(weaker and guard and m.own_noise_stays_lo > 0), reading="own noise stays: a weaker drive" if m.own_noise_stays_lo > 0 else "undecided")]
    V = pd.DataFrame(V).assign(p=m.p, z=z, **{f"q05_{k}": v for k, v in q05.items()})
    V.to_csv(OUT / "tests.csv", index=False)
    print(E.round(3).T.to_string(), "\n", organs.round(2).to_string(index=False), "\n", V.to_string(index=False))


def alignment(donors) -> None:
    """How well the internal time of each group's donors follows the hour of death."""
    table, tod = gtex.load(tissues=TISSUES, hardy=(0, 1, 2, 3, 4), genes="clock", depth="library_size", require_tod=True)
    rows = []
    for group, t in donors.groupby("group"):
        part = table[table.donor.isin(t.index)]
        ds = cs.Dataset(part, anchors=sorted(set(part.compartment)), waveform=cs.gtex())
        r = ds.timed(tod.tod, n_perm=1000, seed=SEED)
        rows.append(dict(group=group, donors=int(r["n"]), R=float(r["R"]), p=float(r["p_R"])))
    pd.DataFrame(rows).to_csv(OUT / "alignment.csv", index=False)
    say("alignment", rows)


# ---- the compass, as intensive care was read -------------------------------------------------------------------------------
def compass(jobs: int):
    sys.path.insert(0, str(PAPER / "exploratory/A470_compass_port_check/scripts"))
    import e_gtex as E1
    tissues, _ = E1.tissues15()
    table, info = E1.cohort(tissues, hardy=(1, 2, 4))
    donors = donor_table()
    keep = info.index[info.index.isin(donors.index[donors.group.isin(["sudden", "slow"])])]
    info = info.loc[keep].assign(group=donors.group.reindex(keep), copd=donors.copd.reindex(keep).map({0.0: "no", 1.0: "yes"}))
    result = cs.compass(table[table.donor.isin(keep)], donors=info, groups="group", levels=("sudden", "slow"), anchors=tissues,
                        covariates=["age", "male", "ischaemic_h", "copd"], times="tod", sampling="around the clock", mode="paper", n_jobs=jobs,
                        out_dir=OUT / "compass")
    print(result.summary())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["power", "score", "compass"], required=True)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    torch.set_num_threads(6)
    OUT.mkdir(parents=True, exist_ok=True)
    compass(a.jobs) if a.stage == "compass" else dict(power=power, score=score)[a.stage]()
