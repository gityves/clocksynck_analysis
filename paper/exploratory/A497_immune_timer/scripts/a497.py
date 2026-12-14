"""A497 (registered in paper/docs/registered_experiments.md, "A497"): do the tumour's myeloid cells follow the cancer cells'
own clock beyond the patient's time (the epithelial clock timing the immune compartment), and which timer do the
cancer cells' immune-interface genes follow?

Units: A486 half-split pseudobulks of cancer cells and myeloid cells of the same patients (>= 50 cells per half in both),
with the A441 full host f (fibroblast / endothelial / mural anchors); states residualised on the A486 strata.
  H497.1  rho_mk = complex correlation of the myeloid clock state with the cancer-cell clock state (both halves summed),
          each residualised on f; pooled over cancers as a complex mean (weights n: a common GTEx frame), |.|; companions:
          200 matched pseudo waveforms applied to both units (the same genes), q95.  References: myeloid vs host.
  H497.2  (secondary) immune-interface programme in cancer cells (MSigDB interferon-gamma / -alpha response and GO MHC-I
          antigen presentation genes rhythmic in >= 1 GTEx tissue of the A100 table; circular-mean acrophase, median
          amplitude): own|host and host|own as A488 E1, 200 matched companions.

  power  BLIND (simulation on real units whose clock genes are permuted across patients within stratum; a simulated
         cancer clock and a myeloid clock sharing a fraction s of its phase with it)          -> output/power/
  score  [--check]                                                                         -> output/score/ (check/)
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
sys.path.insert(0, str(PAPER / "exploratory/A488_cancer_outputs/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a488 as R  # noqa: E402
import a488_posthoc as PH  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402

S, BASE = R.S, R.BASE
OUT = HERE.parents[1] / "output"
REF = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference")
SEED = 497
N_SET, N_REP, N_SET_PW = 200, 200, 100
R_CANCER, R_MYELOID = 1.0, 0.85  # simulated amplitudes (A441 units): cancer C ~0.4, myeloid C ~0.28 (A447 pooled 0.277)
SHARES = (0.0, 0.11, 0.25)  # share of the myeloid clock phase-locked to the cancer clock (0.11 ~ coupling 0.33)
log = R.log


def load():
    A = pd.read_parquet(PAPER / "exploratory/A401_cancer_timekeeping/output/a441/cache/anchors.parquet")
    dc, dm = S.load("cancer"), S.load("myeloid")
    pairs = {}
    for c in sorted(set(dc) & set(dm)):
        hs = R.Q.host_states(A, c)
        if "full" not in hs:
            continue
        fr = hs["full"]
        fmap = dict(zip(fr.index, fr.x.to_numpy() + 1j * fr.y.to_numpy()))
        d = sorted(set(S.Halves(dc[c]).a.index) & set(S.Halves(dm[c]).a.index) & set(fmap))
        if len(d) < S.MIN_PATIENTS:
            continue
        hc, hm = S.Halves(dc[c][dc[c].donor.isin(d)]), S.Halves(dm[c][dm[c].donor.isin(d)])
        assert list(hc.a.index) == list(hm.a.index)
        f = np.array([fmap[x] for x in hc.a.index])
        pairs[c] = (hc, hm, hc.R @ f.real + 1j * (hc.R @ f.imag))
    return pairs


def rho_mk(hc, hm, f, wf):
    k, m = R.zstate(hc, wf, "S"), R.zstate(hm, wf, "S")
    return dict(mk=R.ccorr(PH.resid(m, f), PH.resid(k, f)), mf=R.ccorr(m, f), kf=R.ccorr(k, f), mk_raw=R.ccorr(m, k))


def immune_programme() -> pd.DataFrame:
    s = set()
    for fn, names in (("h.all", {"HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE"}),
                      ("c5.go.bp", {"GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_ANTIGEN_VIA_MHC_CLASS_I",
                                    "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_ENDOGENOUS_PEPTIDE_ANTIGEN_VIA_MHC_CLASS_I"})):
        for line in open(REF / f"{fn}.v2024.1.Hs.symbols.gmt"):
            x = line.rstrip("\n").split("\t")
            if x[0] in names:
                s |= set(x[2:])
    s -= set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES)
    t = pd.read_csv(R.A100)
    t = t[t.gene.isin(s)].assign(e=lambda d: np.exp(1j * d.acro_h.to_numpy() * np.pi / 12))
    g = t.groupby("gene").agg(amp=("amp_fast", "median"), z=("e", "mean"), tissues=("tissue", "nunique"))
    g["acro_h"] = (np.angle(g.z) * 12 / np.pi) % 24
    return g.drop(columns="z").reset_index()


_W: dict = {}


def task_score(t):
    c, = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    hc, hm, f = _W["pairs"][c]
    k = _W["k"][c]
    obs = rho_mk(hc, hm, f, BASE)
    lm = (hc.log_mean + hm.log_mean.reindex(hc.log_mean.index)).dropna() / 2
    comp = [rho_mk(hc, hm, f, w) for w in pseudo_waveforms(lm, _W["n_set"], np.random.default_rng([SEED, 1, k]), BASE, "matched")]
    genes = [g for g in hc.genes if g in hc.log_mean.index]
    wI = R.wf_of(_W["imm"], genes)
    pi = PH.partials(hc, wI, f)
    pic = [PH.partials(hc, w, f) for w in pseudo_waveforms(hc.log_mean, _W["n_set"], np.random.default_rng([SEED, 2, k]), wI, "matched")]
    return c, obs, comp, pi, pic, len(wI.genes)


def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    pairs = load()
    imm = immune_programme()
    imm.to_csv(out / "immune_programme.csv", index=False)
    if args.check:
        g = list(set(BASE.genes) | set(imm.gene))
        for i, (hc, hm, _f) in enumerate(pairs.values()):
            for j, h in enumerate((hc, hm)):
                R.scramble(h, [x for x in g if x in h.a.columns], np.random.default_rng([SEED, 77, i, j]))
    cl = sorted(pairs)
    log(f"{len(cl)} cancers, {sum(p[0].n for p in pairs.values())} patients; immune programme {len(imm)} genes")
    _W.update(pairs=pairs, imm=imm, k={c: i for i, c in enumerate(cl)}, n_set=20 if args.check else N_SET)
    with Pool(args.jobs) as pool_:
        res = {r[0]: r[1:] for r in pool_.map(task_score, [(c,) for c in cl], chunksize=1)}
    w = np.array([pairs[c][0].n for c in cl], float)
    rows, per = [], []
    for key, agg in (("mk", "complex"), ("mk_raw", "complex"), ("mf", "abs"), ("kf", "abs")):
        f_ = (lambda v: v) if agg == "complex" else abs
        z = sum(wi * f_(res[c][0][key]) for wi, c in zip(w, cl)) / w.sum()
        zc = np.array([abs(sum(wi * f_(res[c][1][j][key]) for wi, c in zip(w, cl)) / w.sum()) for j in range(_W["n_set"])])
        rows.append(dict(readout=key, observed=abs(z), phase_h=float(np.angle(z) * 12 / np.pi) if agg == "complex" else np.nan,
                         comp_median=float(np.median(zc)), comp_q95=float(np.quantile(zc, .95)), pct=float(np.mean(zc < abs(z))),
                         pass_=bool(abs(z) > np.quantile(zc, .95))))
    for key in ("own_given_host", "host_given_own"):
        o = PH.pool_val([res[c][2] for c in cl], w, key)
        cm = np.array([PH.pool_val([res[c][3][j] for c in cl], w, key) for j in range(_W["n_set"])])
        rows.append(dict(readout=f"immune_{key}", observed=o, comp_median=float(np.median(cm)), comp_q95=float(np.quantile(cm, .95)),
                         pct=float(np.mean(cm < o)), pass_=bool(o > np.quantile(cm, .95))))
    for c in cl:
        per.append(dict(cancer=c, patients=pairs[c][0].n, immune_genes=res[c][4],
                        **{f"{k}_abs": abs(v) for k, v in res[c][0].items()},
                        **{f"{k}_arg_h": np.angle(v) * 12 / np.pi for k, v in res[c][0].items()}))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 250)
    log("\n" + T.round(4).to_string(index=False))
    log("\n" + pd.DataFrame(per).round(3).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


# ---- power ---------------------------------------------------------------------------------------------------------------

def bg(h, rng):
    cA, cB = S.background(h, rng)
    return cA, cB


def sim_task(t):
    si, rep = t
    s = SHARES[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    obs, comp = [], []
    for k, c in enumerate(_W["cl"]):
        hc, hm, f = _W["pairs"][c]
        rng = np.random.default_rng([SEED, 5, si, rep, k])
        th_c = rng.uniform(0, 2 * np.pi, hc.n)
        zc = np.exp(1j * th_c)
        zi = np.exp(1j * rng.uniform(0, 2 * np.pi, hc.n))
        zm = np.sqrt(s) * zc + np.sqrt(1 - s) * zi
        zm = zm / np.maximum(abs(zm), 1e-9)
        st = lambda z, r: r * np.column_stack([z.real, z.imag])  # noqa: E731
        sims = []
        for h, z, r in ((hc, zc, R_CANCER), (hm, zm, R_MYELOID)):
            cA, cB = bg(h, rng)
            sims.append((thin_clock(cA, BASE.X, st(z, r), rng), thin_clock(cB, BASE.X, st(z, r), rng)))
        # replace the clock genes of copies of the units by the simulated counts
        hc2, hm2 = _W["copies"][c]
        for h2, (cA, cB) in ((hc2, sims[0]), (hm2, sims[1])):
            h2.a[list(BASE.genes)] = cA
            h2.b[list(BASE.genes)] = cB
        obs.append(rho_mk(hc2, hm2, f, BASE)["mk"])
    w = _W["w"]
    z = abs(sum(wi * o for wi, o in zip(w, obs)) / w.sum())
    return dict(share=s, rep=rep, rho=z, pass_=bool(z > _W["q95"]))


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    pairs = load()
    cl = sorted(pairs)
    w = np.array([pairs[c][0].n for c in cl], float)
    design = pd.DataFrame([dict(cancer=c, patients=pairs[c][0].n, median_cells_cancer=float(np.median(pairs[c][0].nA + pairs[c][0].nB)),
                                median_cells_myeloid=float(np.median(pairs[c][1].nA + pairs[c][1].nB))) for c in cl])
    design.to_csv(out / "design.csv", index=False)
    log("design\n" + design.to_string(index=False))
    # companions on the real data (non-clock genes only): pooled |rho_mk| q95
    zc = []
    for k, c in enumerate(cl):
        hc, hm, f = pairs[c]
        lm = (hc.log_mean + hm.log_mean.reindex(hc.log_mean.index)).dropna() / 2
        zc.append([rho_mk(hc, hm, f, wv)["mk"] for wv in pseudo_waveforms(lm, N_SET_PW, np.random.default_rng([SEED, 1, k]), BASE, "matched")])
    zc = np.abs((w[:, None] * np.array(zc)).sum(0) / w.sum())
    q95 = float(np.quantile(zc, .95))
    log(f"companion q95 {q95:.3f}")
    import copy
    copies = {c: (copy.deepcopy(pairs[c][0]), copy.deepcopy(pairs[c][1])) for c in cl}
    for hc2, hm2 in copies.values():
        for h2 in (hc2, hm2):
            h2.a = h2.a.copy()
            h2.b = h2.b.copy()
            h2.a[list(BASE.genes)] = h2.a[list(BASE.genes)].astype(float)
            h2.b[list(BASE.genes)] = h2.b[list(BASE.genes)].astype(float)
    _W.update(pairs=pairs, cl=cl, w=w, q95=q95, copies=copies)
    tasks = [(si, rep) for si in range(len(SHARES)) for rep in range(args.reps)]
    with Pool(args.jobs) as pool_:
        res = pool_.map(sim_task, tasks, chunksize=4)
    T = pd.DataFrame(res)
    T.to_csv(out / "simulations.csv", index=False)
    summ = T.groupby("share").agg(pass_rate=("pass_", "mean"), rho=("rho", "median")).reset_index()
    summ.to_csv(out / "power.csv", index=False)
    pr = summ.set_index("share").pass_rate
    dec = dict(q95=q95, power_s011=float(pr.loc[0.11]), power_s025=float(pr.loc[0.25]), type1=float(pr.loc[0.0]))
    dec["decidable"] = bool(dec["power_s011"] >= 0.7 and dec["type1"] <= 0.1)
    pd.DataFrame([dec]).to_csv(out / "decision.csv", index=False)
    log("power\n" + summ.round(3).to_string(index=False))
    log(f"decision {dec}; power done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=N_REP)
    args = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    stage_power(args) if args.stage == "power" else stage_score(args)


if __name__ == "__main__":
    main()
