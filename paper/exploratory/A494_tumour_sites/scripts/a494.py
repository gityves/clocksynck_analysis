"""A494 power stage: do cancer cells at two tumour sites of the same patient (sampled at the same time) share their own
clock state beyond the patient's time?  A493 machinery (A486 `Halves`, cross-pair coherence C_x), half A / B = the two
solid sites of a patient with the most cancer cells (>= 50 each; fluid sites excluded).

Units: OV (MSK SPECTRUM) and 'other' (BRCA, STAD, THCA, kidney, lung, LUAD, PAAD sources; strata = source x chemistry).
Excluded before any clock statistic: cancers without a coherent cancer-cell clock or stroma in A441 / A447 (COAD, HNSC,
BLCA, SCLC) and GSE239676 (5 of the 14 clock genes not in the deposited matrix).
Pooled C_x = patient-weighted mean of the two units; `partial`: genes residualised on the host states of both sites
(fibroblast + endothelial, >= 20 cells), patients with a host at both sites.

  power  BLIND (as A493): simulation on real site pairs whose clock genes are permuted across patients within stratum
         (each gene's pair moved together) plus a clock shared by the two sites (P), independent (L) or drifting (W).
"""
from __future__ import annotations

import argparse
import glob
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A493_tumour_persistence/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a493 as T3  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

S, BASE = T3.S, T3.BASE
OUT = HERE.parents[1] / "output"
SEED = 494
EXCLUDE_CANCERS = {"COAD", "HNSC", "BLCA", "SCLC"}
EXCLUDE_SOURCES = {"GSE239676"}
# A441 per-cancer C of cancer cells (seen; `a441/score/per_cancer.csv`), for the amplitude calibration
C_A441 = {"OV": 0.2745, "BRCA": 0.2712, "STAD": 0.4608, "THCA": 0.4253, "kidney_unspecified": 0.5564,
          "lung_mixed": 0.7445, "LUAD": 0.7324, "PAAD": 0.3916}
META = ["donor", "site", "site_class", "unit", "stratum", "n_cells", "depth", "median_umi", "source", "patient", "treated",
        "fluid", "cancer_def", "n_samples", "cancer"]
log = S.log


def load_all() -> pd.DataFrame:
    fs = [f for f in sorted(glob.glob(str(OUT / "cache/sites_*.parquet")))
          if Path(f).stem.removeprefix("sites_") not in EXCLUDE_SOURCES]
    D = pd.concat([pd.read_parquet(f) for f in fs], join="inner", ignore_index=True)
    return D[~D.cancer.isin(EXCLUDE_CANCERS) & ~D.fluid.astype(bool)].reset_index(drop=True)


def pairs(D: pd.DataFrame) -> pd.DataFrame:
    """Per patient the two solid sites with the most cancer cells (>= 50 each): columns donor, site_A, site_B."""
    c = D[(D.unit == "cancer") & (D.n_cells >= T3.MIN_CELLS)].sort_values(["donor", "n_cells"], ascending=[True, False])
    top = c.groupby("donor").head(2)
    k = top.groupby("donor").site.apply(list)
    k = k[k.map(len) == 2]
    return pd.DataFrame({"donor": k.index.to_numpy(), "site_A": [s[0] for s in k], "site_B": [s[1] for s in k]})


def unit_frame(D: pd.DataFrame, P: pd.DataFrame, unit: str, group: str) -> pd.DataFrame:
    rows = []
    for half in ("A", "B"):
        m = P[["donor", f"site_{half}"]].rename(columns={f"site_{half}": "site"})
        r = D[D.unit == unit].merge(m, on=["donor", "site"])
        rows.append(r.assign(half=half))
    G = pd.concat(rows, ignore_index=True)
    G = G[(G.cancer == "OV") == (group == "OV")]
    n = G.pivot_table(index="donor", columns="half", values="n_cells")
    ok = n.index[(n.get("A", 0) >= T3.MIN_CELLS) & (n.get("B", 0) >= T3.MIN_CELLS)]
    G = G[G.donor.isin(ok)]
    keep = ["donor", "unit", "half", "stratum", "n_cells", "depth", "median_umi"]
    genes = [g for g in G.columns if g not in META and g != "half"]
    return G[keep + genes].sort_values(["donor", "half"]).reset_index(drop=True), G.drop_duplicates("donor").set_index("donor").cancer


def hosts(D: pd.DataFrame, P: pd.DataFrame, donors) -> pd.DataFrame:
    out = {}
    for half in ("A", "B"):
        m = P[["donor", f"site_{half}"]].rename(columns={f"site_{half}": "site"})
        a = D[D.unit.isin(["fibroblast", "endothelial"]) & (D.n_cells >= T3.MIN_ANCHOR) & D.donor.isin(donors)].merge(m, on=["donor", "site"])
        a = a.assign(compartment="tumour:" + a.unit)
        tab = a[["donor", "compartment", "stratum", "n_cells", "depth", *BASE.genes]].reset_index(drop=True)
        f = cs.Dataset(tab, anchors=["tumour:fibroblast", "tumour:endothelial"], waveform=BASE, mixed_strata=True).host()
        out[f"f{half}"] = f.x + 1j * f.y
    return pd.DataFrame(out).dropna()


_S: dict = {}


def sim_task(t):
    si, rep = t
    kind, r = T3.SCENARIOS[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    row = dict(kind=kind, r=r, rep=rep)
    for tag in ("raw", "partial"):
        obs, nul, w, cA_ = [], [], [], []
        for k, g in enumerate(_S["groups"]):
            raw, h = _S["raw"][g], _S[tag][g]
            rng = np.random.default_rng([SEED, 5, si, rep, k])  # same simulated counts for raw and partial
            sim = T3.simulate(raw, kind, r * _S["rscale"][g], rng)
            keep = np.isin(raw.a.index, h.a.index)
            yA, yB = h.y(sim[0][keep], sim[1][keep])
            s = T3.stats(yA, yB, BASE)
            obs.append(s["C_x"])
            cA_.append(s["C_A"])
            nul.append(S.perm_null(h, yA, yB, BASE, T3.N_PERM_SIM, np.random.default_rng([SEED, 6, si, rep, k, tag == "partial"]))[:, 0])
            w.append(h.n)
        w = np.array(w, float)
        o, nl = float(w @ np.array(obs) / w.sum()), (w[:, None] * np.array(nul)).sum(0) / w.sum()
        p = (1 + (nl >= o).sum()) / (1 + len(nl))
        row.update({f"{tag}_C_x": o, f"{tag}_C_A": float(w @ np.array(cA_) / w.sum()), f"{tag}_p": p,
                    f"{tag}_pass": bool(p < 0.05 and o > _S["q95"][tag])})
    return row


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    D = load_all()
    P = pairs(D)
    P.to_csv(out / "pairs.csv", index=False)
    raw, part, design, target, rows_c = {}, {}, [], {}, []
    for g in ("OV", "other"):
        G, canc = unit_frame(D, P, "cancer", g)
        raw[g] = T3.Pair(G)
        hst = hosts(D, P, set(G.donor))
        part[g] = T3.Pair(G, hst)
        target[g] = float(np.average([C_A441[c] for c in canc.loc[raw[g].a.index]]))
        design.append(dict(group=g, patients=raw[g].n, patients_partial=part[g].n, cancers=canc.value_counts().to_dict(),
                           target_C=target[g], median_cells_A=float(np.median(raw[g].nA)),
                           median_cells_B=float(np.median(raw[g].nB)), genes=len(raw[g].genes)))
    pd.DataFrame(design).to_csv(out / "design.csv", index=False)
    log("design\n" + pd.DataFrame(design).to_string(index=False))
    # companions: pooled over the two groups with patient weights, per tag
    q95 = {}
    for tag, H in (("raw", raw), ("partial", part)):
        per = {}
        for f, fam in enumerate(S.FAMILIES):
            v = [S.companions(H[g], BASE, fam, np.random.default_rng([SEED, k, f, tag == "partial"]))[:, 0]
                 for k, g in enumerate(H)]
            w = np.array([H[g].n for g in H], float)
            per[fam] = (w[:, None] * np.array(v)).sum(0) / w.sum()
            rows_c += [dict(tag=tag, family=fam, set=j, C_x=x) for j, x in enumerate(per[fam])]
        q95[tag] = max(float(np.quantile(v, 0.95)) for v in per.values())
    pd.DataFrame(rows_c).to_csv(out / "companions.csv", index=False)
    log(f"companion q95 {q95}")
    # amplitude scale per group: group g's clock = r x rscale[g], rscale set so that each group sits at its own target C
    # when the pooled grid value r = 1 (calibrated by a short simulation of single-site C)
    rscale = {}
    for k, g in enumerate(raw):
        grid = np.array([0.5, 0.75, 1.0, 1.25, 1.5, 2.0])
        med = []
        for r in grid:
            v = []
            for rep in range(60):
                sim = T3.simulate(raw[g], "P", r, np.random.default_rng([SEED, 3, k, int(100 * r), rep]))
                v.append(T3.stats(*raw[g].y(*sim), BASE)["C_A"])
            med.append(np.median(v))
        med = np.maximum.accumulate(np.array(med))  # monotone for interpolation
        rscale[g] = float(np.interp(target[g], med, grid)) if med.max() >= target[g] else float(grid.max())
        log(f"{g}: single-site C by r {dict(zip(grid, np.round(med, 3)))} -> r for target {target[g]:.3f}: {rscale[g]:.2f}")
    _S.update(groups=list(raw), raw=raw, partial=part, q95=q95, rscale=rscale)
    tasks = [(si, rep) for si in range(len(T3.SCENARIOS)) for rep in range(args.reps)]
    with Pool(args.jobs) as pool:
        res = list(pool.imap_unordered(sim_task, tasks, chunksize=4))
    Sm = pd.DataFrame(res)
    Sm.to_csv(out / "simulations.csv", index=False)
    summ = Sm.groupby(["kind", "r"]).agg(pass_raw=("raw_pass", "mean"), pass_partial=("partial_pass", "mean"),
                                         C_x=("raw_C_x", "median"), C_single=("raw_C_A", "median"),
                                         reps=("rep", "size")).reset_index()
    summ.to_csv(out / "power.csv", index=False)
    pr = summ.set_index(["kind", "r"])
    dec = dict(rscale_OV=rscale["OV"], rscale_other=rscale["other"], power_raw=float(pr.loc[("P", 1.0), "pass_raw"]),
               power_partial=float(pr.loc[("P", 1.0), "pass_partial"]), false_raw=float(pr.loc[("L", 1.5), "pass_raw"]),
               false_partial=float(pr.loc[("L", 1.5), "pass_partial"]))
    dec["H494_1"] = bool(dec["power_raw"] >= 0.7 and dec["false_raw"] <= 0.1)
    dec["H494_2"] = bool(dec["power_partial"] >= 0.7 and dec["false_partial"] <= 0.1)
    pd.DataFrame([dec]).to_csv(out / "decision.csv", index=False)
    log("power\n" + summ.round(3).to_string(index=False))
    log(f"decision {dec}; power done {(time.time() - t0) / 60:.1f} min")


# ---- score ---------------------------------------------------------------------------------------------------------------

N_PERM_SCORE = 10_000


def scramble_frame(G: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Clock genes permuted across patients within stratum, each gene's site pair moved together (`a493.scramble`)."""
    import a493
    return a493.scramble(G, seed)


def unit_arrays(h, wf, n_perm, seed, comps=True):
    yA, yB = h.y(*h.counts(wf.genes))
    s = T3.stats(yA, yB, wf)
    d = dict(n=h.n, stats=s, null=S.perm_null(h, yA, yB, wf, n_perm, np.random.default_rng([SEED, 7, *seed]))[:, 0])
    if comps:
        for f, fam in enumerate(S.FAMILIES):
            d[fam] = S.companions(h, wf, fam, np.random.default_rng([SEED, 9, *seed, f]))[:, 0]
    return d


def pooled_row(arrs: dict, label: str, comps=True) -> dict:
    w = np.array([a["n"] for a in arrs.values()], float)
    pool = lambda key: sum(wi * np.asarray(a[key]) for wi, a in zip(w, arrs.values())) / w.sum()  # noqa: E731
    C = float(sum(wi * a["stats"]["C_x"] for wi, a in zip(w, arrs.values())) / w.sum())
    nul = pool("null")
    row = dict(readout=label, units=",".join(arrs), patients=int(w.sum()), C_x=C, p=float((1 + np.sum(nul >= C)) / (1 + len(nul))))
    for k in ("C_A", "C_B", "C_sum", "C_d"):
        row[k] = float(sum(wi * a["stats"][k] for wi, a in zip(w, arrs.values())) / w.sum())
    if comps:
        for fam in S.FAMILIES:
            v = pool(fam)
            row[f"{fam}_q95"], row[f"{fam}_pct"] = float(np.quantile(v, .95)), float(100 * np.mean(v < C))
        row["pass"] = bool(row["p"] < 0.05 and C > max(row["matched_q95"], row["responsive_q95"]))
    return row


def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_perm = 500 if args.check else N_PERM_SCORE
    D = load_all()
    P = pairs(D)
    rows, per = [], []
    res = {}
    for unit in ("cancer", "fibroblast"):
        for g in ("OV", "other"):
            G, _canc = unit_frame(D, P, unit, g)
            if G.donor.nunique() < S.MIN_PATIENTS:
                continue
            if args.check:
                G = scramble_frame(G, len(res))
            hst = hosts(D, P, set(G.donor)) if unit == "cancer" else None
            tags = (("raw", None), ("partial", hst)) if unit == "cancer" else (("raw", None),)
            for tag, hh in tags:
                h = T3.Pair(G, hh)
                for rd, wf in (("14", BASE), ("core", T3.CORE)):
                    k = (unit, tag, rd, g)
                    res[k] = unit_arrays(h, wf, n_perm if wf is BASE else 2_000, [len(res)], comps=wf is BASE)
                    st = res[k]["stats"]
                    per.append(dict(unit=unit, tag=tag, waveform=rd, group=g, patients=h.n, **st,
                                    p=float((1 + np.sum(res[k]["null"] >= st["C_x"])) / (1 + len(res[k]["null"])))))
                    log(f"{k}: n {h.n} ({(time.time() - t0) / 60:.1f} min)")
    for key in sorted({k[:3] for k in res}):
        arrs = {k[3]: v for k, v in res.items() if k[:3] == key}
        rows.append(pooled_row(arrs, " ".join(key), comps=key[2] == "14"))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_group.csv", index=False)
    pd.set_option("display.width", 250)
    log("\n" + T.round(4).to_string(index=False))
    log("\n" + pd.DataFrame(per).round(4).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--stage", choices=["power", "score"], default="power")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    stage_power(args) if args.stage == "power" else stage_score(args)


if __name__ == "__main__":
    main()
