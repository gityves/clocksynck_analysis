"""A493 (registered in paper/docs/registered_experiments.md, "A493"): does the cancer cells' own clock state persist in the
same tumour between two biopsies taken about a week apart (Bassez 2021 BIOKEY: Pre = core biopsy before anti-PD-1, On =
surgery), beyond the patient's time?

Units (A486 machinery, half A = Pre, half B = On): cancer cells (authors' malignant label), tumour fibroblasts (host
reference), myeloid cells (descriptive). Patients with >= 50 cells of the unit in both biopsies; stratum = cohort
(treatment-naive / neoadjuvant chemotherapy). Statistic: cross-biopsy signed coherence C_x (leave-one-gene-out state
fitted on one biopsy, gene taken from the other, both directions; A486 `c_cross`); `--partial`: every gene first
residualised on the host states of both biopsies (fibroblast + endothelial host, `clocksync.Dataset.host`, per biopsy).

  power  BLIND to every clock-gene statistic of the real biopsies: companions (non-clock genes) on the real data;
         simulation on real biopsy pairs whose clock genes are permuted across patients within stratum (each gene's
         (Pre, On) pair moved together), plus a tumour clock persistent (P), labile (L) or drifting (W) between
         biopsies.                                                                   -> output/power/
  check  the score code path on data whose clock genes are permuted first (no real clock statistic). -> output/check/
  score  H493.1 / H493.2 and the references.  NOT TO BE RUN before the power note.  -> output/score/

    RUN_CAP_GB=20 RUN_LOG_NAME=a493_power paper/common/run.sh paper/exploratory/A493_tumour_persistence/scripts/a493.py \
        --stage power --jobs 4
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A486_cell_synchrony/scripts"))
sys.path.insert(0, str(PAPER / "exploratory/A401_cancer_timekeeping/scripts"))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a486 as S  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402

DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/bassez2021_3ca/pseudobulk.parquet")
OUT = HERE.parents[1] / "output"
BASE, CORE = S.BASE, S.CORE
SEED = 493
MIN_CELLS, MIN_ANCHOR = 50, 20
UNITS = {"cancer": "tumour:malignant", "fibroblast": "tumour:fibroblast", "myeloid": "tumour:myeloid"}
ANCHORS = ["tumour:fibroblast", "tumour:endothelial"]
C_A441_BRCA = 0.271  # A441 per-cancer C of BRCA cancer cells (seen; calibrates the simulated amplitude)
R_GRID = (0.25, 0.5, 0.75, 1.0, 1.5)
SCENARIOS = [("P", r) for r in R_GRID] + [("L", 1.0), ("L", 1.5), ("W", 1.0)]  # W: drift, wrapped normal sd pi/4
N_SET, N_PERM, N_PERM_SIM = 200, 10_000, 500
log = S.log


# ---- data ----------------------------------------------------------------------------------------------------------------

def load_table() -> pd.DataFrame:
    T = pd.read_parquet(DATA)
    T["stratum"] = "bassez2021|" + T.cohort.astype(str)
    return T


def unit_frame(T: pd.DataFrame, comp: str) -> pd.DataFrame:
    """A486-shaped rows (half A = Pre, B = On) of the patients with >= MIN_CELLS cells of `comp` in both biopsies."""
    g = T[T.compartment == comp].copy()
    n = g.pivot_table(index="donor", columns="timepoint", values="n_cells", aggfunc="sum")
    ok = n.index[(n.get("Pre", 0) >= MIN_CELLS) & (n.get("On", 0) >= MIN_CELLS)]
    g = g[g.donor.isin(ok)].copy()
    g["half"] = g.timepoint.map({"Pre": "A", "On": "B"})
    g["unit"] = comp
    drop = {"sample", "timepoint", "compartment", "expansion", "cohort", "BC_type"}
    return g[[c for c in g.columns if c not in drop]].sort_values(["donor", "half"]).reset_index(drop=True)


def hosts(T: pd.DataFrame) -> pd.DataFrame:
    """Host posterior means per biopsy (fibroblast + endothelial anchors, >= MIN_ANCHOR cells): columns fA, fB (complex)."""
    out = {}
    for tp, h in (("Pre", "fA"), ("On", "fB")):
        a = T[(T.timepoint == tp) & T.compartment.isin(ANCHORS) & (T.n_cells >= MIN_ANCHOR)]
        tab = a[["donor", "compartment", "stratum", "n_cells", "depth", *BASE.genes]].reset_index(drop=True)
        f = cs.Dataset(tab, anchors=ANCHORS, waveform=BASE, mixed_strata=True).host()
        out[h] = f.x + 1j * f.y
    return pd.DataFrame(out).dropna()


class Pair(S.Halves):
    """A486 `Halves` with optional extra covariates (host states) in the residual maker of both biopsies."""

    def __init__(self, G: pd.DataFrame, host: pd.DataFrame | None = None):
        if host is not None:
            G = G[G.donor.isin(host.index)]
        super().__init__(G)
        if host is not None:
            f = host.loc[self.a.index]
            fa, fb = f.fA.to_numpy(complex), f.fB.to_numpy(complex)
            Z = np.column_stack([fa.real, fa.imag, fb.real, fb.imag])
            st = self.a.stratum.astype(str).to_numpy()
            D = pd.get_dummies(pd.Series(st), drop_first=True).to_numpy(float).reshape(self.n, -1)
            M = np.column_stack([np.ones(self.n), D, Z - Z.mean(0)])
            self.R = np.eye(self.n) - M @ np.linalg.pinv(M)


def stats(yA, yB, wf) -> dict:
    d = S.stats(yA, yB, wf)
    d.update(C_A=signed_coherence(yA, wf), C_B=signed_coherence(yB, wf))
    return d


# ---- simulation ----------------------------------------------------------------------------------------------------------

def simulate(h: Pair, kind, r, rng):
    cA, cB = S.background(h, rng)
    th = rng.uniform(0, 2 * np.pi, h.n)
    if kind == "P":
        tB = th
    elif kind == "L":
        tB = rng.uniform(0, 2 * np.pi, h.n)
    else:
        tB = th + rng.normal(0, np.pi / 4, h.n)
    st = lambda t: r * np.column_stack([np.cos(t), np.sin(t)])  # noqa: E731
    return thin_clock(cA, BASE.X, st(th), rng), thin_clock(cB, BASE.X, st(tB), rng)


_S: dict = {}


def sim_task(t):
    si, rep = t
    kind, r = SCENARIOS[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    row = dict(kind=kind, r=r, rep=rep)
    rng = np.random.default_rng([SEED, 5, si, rep])
    sim = simulate(_S["raw"], kind, r, rng)
    for tag, h in (("raw", _S["raw"]), ("partial", _S["partial"])):
        keep = np.isin(_S["raw"].a.index, h.a.index)
        cA, cB = sim[0][keep], sim[1][keep]
        yA, yB = h.y(cA, cB)
        s = stats(yA, yB, BASE)
        nul = S.perm_null(h, yA, yB, BASE, N_PERM_SIM, np.random.default_rng([SEED, 6, si, rep, tag == "partial"]))
        p = (1 + (nul[:, 0] >= s["C_x"]).sum()) / (1 + len(nul))
        row.update({f"{tag}_C_x": s["C_x"], f"{tag}_C_A": s["C_A"], f"{tag}_p": p,
                    f"{tag}_pass": bool(p < 0.05 and s["C_x"] > _S["q95"][tag])})
    return row


def companion_q95(h: Pair, unit, tag, out) -> tuple[float, pd.DataFrame]:
    rows = []
    for f, fam in enumerate(S.FAMILIES):
        cm = S.companions(h, BASE, fam, np.random.default_rng([SEED, list(UNITS).index(unit), f, tag == "partial"]))
        rows += [dict(unit=unit, tag=tag, family=fam, set=j, C_x=v[0], C_d=v[1], C_sum=v[2]) for j, v in enumerate(cm)]
    T = pd.DataFrame(rows)
    q = T.groupby("family").C_x.quantile(0.95)
    return float(q.max()), T


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    T = load_table()
    host = hosts(T)
    G = unit_frame(T, UNITS["cancer"])
    raw, partial = Pair(G), Pair(G, host)
    design = pd.DataFrame([dict(unit="cancer", tag=k, patients=h.n, median_cells_pre=float(np.median(h.nA)),
                                median_cells_on=float(np.median(h.nB)), genes=len(h.genes))
                           for k, h in (("raw", raw), ("partial", partial))])
    for u in ("fibroblast", "myeloid"):
        h = Pair(unit_frame(T, UNITS[u]))
        design.loc[len(design)] = dict(unit=u, tag="raw", patients=h.n, median_cells_pre=float(np.median(h.nA)),
                                       median_cells_on=float(np.median(h.nB)), genes=len(h.genes))
    design.to_csv(out / "design.csv", index=False)
    log("design\n" + design.to_string(index=False))
    q95, comps = {}, []
    for tag, h in (("raw", raw), ("partial", partial)):
        q95[tag], C = companion_q95(h, "cancer", tag, out)
        comps.append(C)
    pd.concat(comps).to_csv(out / "companions.csv", index=False)
    log(f"companion q95 (max of families): {q95}")
    _S.update(raw=raw, partial=partial, q95=q95)
    tasks = [(si, rep) for si in range(len(SCENARIOS)) for rep in range(args.reps)]
    with Pool(args.jobs) as pool:
        res = []
        for i, r in enumerate(pool.imap_unordered(sim_task, tasks, chunksize=4)):
            res.append(r)
            if (i + 1) % 200 == 0:
                log(f"{i + 1} / {len(tasks)} replicates, {(time.time() - t0) / 60:.1f} min")
    Sm = pd.DataFrame(res)
    Sm.to_csv(out / "simulations.csv", index=False)
    summ = Sm.groupby(["kind", "r"]).agg(
        pass_raw=("raw_pass", "mean"), pass_partial=("partial_pass", "mean"), C_x=("raw_C_x", "median"),
        C_x_partial=("partial_C_x", "median"), C_pre=("raw_C_A", "median"), reps=("rep", "size")).reset_index()
    summ.to_csv(out / "power.csv", index=False)
    P = summ[summ.kind == "P"].sort_values("r")
    hit = P[P.C_pre >= C_A441_BRCA]
    r_star = float(hit.r.iloc[0]) if len(hit) else float(P.r.max())
    pr = summ.set_index(["kind", "r"])
    dec = dict(r_star=r_star, power_raw=float(pr.loc[("P", r_star), "pass_raw"]),
               power_partial=float(pr.loc[("P", r_star), "pass_partial"]),
               false_raw=float(pr.loc[("L", 1.5), "pass_raw"]), false_partial=float(pr.loc[("L", 1.5), "pass_partial"]))
    dec["H493_1"] = bool(dec["power_raw"] >= 0.7 and dec["false_raw"] <= 0.1)
    dec["H493_2"] = bool(dec["power_partial"] >= 0.7 and dec["false_partial"] <= 0.1)
    pd.DataFrame([dec]).to_csv(out / "decision.csv", index=False)
    log("power\n" + summ.round(3).to_string(index=False))
    log(f"decision {dec}; power done {(time.time() - t0) / 60:.1f} min")


# ---- score ---------------------------------------------------------------------------------------------------------------

def scramble(G: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Clock genes permuted across patients within stratum, each gene's (Pre, On) pair moved together (fractions moved)."""
    h = Pair(G)
    cA, cB = S.background(h, np.random.default_rng([SEED, 8, seed]))
    G = G.copy()
    for half, c in (("A", cA), ("B", cB)):
        m = G.half == half
        G.loc[m, list(BASE.genes)] = pd.DataFrame(c, index=h.a.index, columns=list(BASE.genes)).loc[G.loc[m, "donor"]].to_numpy()
    return G


def score_unit(h: Pair, unit, tag, wf, k, n_perm, comps=True) -> dict:
    yA, yB = h.y(*h.counts(wf.genes))
    s = stats(yA, yB, wf)
    nul = S.perm_null(h, yA, yB, wf, n_perm, np.random.default_rng([SEED, 7, k]))
    row = dict(unit=unit, tag=tag, waveform=wf.name, patients=h.n, **s,
               p_x=float((1 + (nul[:, 0] >= s["C_x"]).sum()) / (1 + n_perm)),
               p_d=float((1 + (nul[:, 1] >= s["C_d"]).sum()) / (1 + n_perm)))
    if comps:
        for f, fam in enumerate(S.FAMILIES):
            cm = S.companions(h, wf, fam, np.random.default_rng([SEED, 9, k, f]))
            row[f"{fam}_q95"] = float(np.quantile(cm[:, 0], 0.95))
            row[f"{fam}_pct"] = float(100 * np.mean(cm[:, 0] < s["C_x"]))
        row["pass"] = bool(row["p_x"] < 0.05 and s["C_x"] > max(row["matched_q95"], row["responsive_q95"]))
    return row


def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    T = load_table()
    host = hosts(T)
    rows, k = [], 0
    for unit, comp in UNITS.items():
        G = unit_frame(T, comp)
        if args.check:
            G = scramble(G, list(UNITS).index(unit))
        tags = (("raw", None), ("partial", host)) if unit == "cancer" else (("raw", None),)
        for tag, hh in tags:
            h = Pair(G, hh)
            for wf in (BASE, CORE):
                rows.append(score_unit(h, unit, tag, wf, k, N_PERM if wf is BASE else 2_000, comps=wf is BASE))
                k += 1
                log(f"{unit} {tag} {wf.name}: done ({(time.time() - t0) / 60:.1f} min)")
    R = pd.DataFrame(rows)
    R.to_csv(out / "tests.csv", index=False)
    pd.set_option("display.width", 250)
    log("\n" + R.round(4).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=200)
    args = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    if args.stage == "power":
        stage_power(args)
    else:
        stage_score(args)


if __name__ == "__main__":
    main()
