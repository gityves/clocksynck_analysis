"""A542 (registered in `paper/docs/registered_experiments.md`): is the lesional clock delay specific to psoriasis among
chronic inflammatory skin lesions, including an IL-17-driven one (hidradenitis suppurativa)?

The A347 estimator unchanged (per series complex states on one projector, pooled offset arg sum_k w_k ccorr_k, w_k =
1 / se^2 of the variance ratio, swap null, A308 companion calibration q), applied to:
- others: the 13 standard-scale `skin_paired_other` series that pass the A59 gate (primary, H542.1);
- per condition and the pool without mycosis fungoides (descriptive);
- hidradenitis (5 series) against psoriasis (A347's 9 gated discovery series), H542.2.

  --stage power   swap-null SD and MDE_80 per group and readout; expected 90 % half-widths. No observed offset.
  --stage score   pooled offsets, swap p, families q, patient bootstraps, D = PSO - HS, per series, 14-minus-core.
  --smoke         score path on within-patient randomly swapped labels.

Seeds: swaps [542, 99, group]; weights [542, group, 9, series, readout]; companions [542, group, family];
bootstrap [542, 5, group] (shared by the two readouts) (one stream, groups in GROUPS order).

    python a542.py --stage power
    python a542.py --stage score --go
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A347_inflamed_skin/scripts"))
import a347 as A  # noqa: E402
from clocksync import paired as P  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
import a336_common as C  # noqa: E402
import bulk_tables as T  # noqa: E402

OUT = HERE.parents[1] / "output"
A59 = PAPER / "results/figure_5/output/psoriasis_details/a59_all_per_series.csv"
N_SWAP, N_CAL, N_SETS, N_BOOT = 10000, 2000, 200, 2000
FAMILIES = A.FAMILIES
WF14, READOUTS = A.WF14, A.READOUTS
PSO_D = -0.958          # A347 psoriasis core offset [h] (registered bound)


def _load_builder(name):
    import importlib.util
    f = A.DATASETS / name / "build.py"
    spec = importlib.util.spec_from_file_location(f"build_{name}", f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def other_pairs(b):
    """cohort 'series|disease' -> (case, ref, counts) of the A59-gated standard-scale series, every gene column."""
    t = pd.read_csv(A59)
    t = t[t.gated.astype(bool)]
    out = {}
    for coh in sorted(t.cohort):
        series, dis = coh.split("|")
        d = T.read_all_genes(b.ROOT / "processed_other" / f"{series}.parquet", T.META)
        d = d[d.disease == dis]
        gc = T.clock_columns(list(d.columns))
        d = d.rename(columns=dict(zip(gc, T.GENES)))
        d = d.rename(columns={"patient": "unit", "status": "condition"}).assign(unit=lambda z: z["unit"].astype(str))
        case, ref = A.align(d)
        out[coh] = (case.dropna(axis=1, how="all"), ref.dropna(axis=1, how="all"),
                    bool((d.value_type == "counts").all()))
    return out


def load():
    """Groups -> {cohort: (case, ref, counts)} and the gene means keyed by cohort."""
    bo, bp = _load_builder("skin_paired_other"), A.builder()
    oth = other_pairs(bo)
    pso = {f"{k}|psoriasis": v for k, v in A.pairs_all("psoriasis", bp).items()}
    means = {**bo.gene_means(), **bp.gene_means()}
    dis = {k: k.split("|")[1] for k in oth}
    groups = {"others": oth, "others_no_mf": {k: v for k, v in oth.items() if dis[k] != "mycosis_fungoides"},
              "psoriasis": pso}
    for c in sorted(set(dis.values())):
        groups[c] = {k: v for k, v in oth.items() if dis[k] == c}
    return groups, means


def weights_of(data, wf, gi, ro, n_boot):
    w = {}
    for i, (k, (case, ref, c)) in enumerate(data.items()):
        rng = np.random.default_rng([542, gi, 9, i, int(ro == "core")])
        w[k] = 1 / P.boot_se(*P.cohort_states(case, ref, c, wf), n_boot=n_boot, rng=rng) ** 2
    return w


def swaps(gi, sizes, n):
    rng = np.random.default_rng([542, 99, gi])
    return {k: rng.random((n, m)) < 0.5 for k, m in sizes.items()}


def power(groups, means):
    t0 = time.time()
    rows = []
    for gi, (g, data) in enumerate(groups.items()):
        sizes = {k: len(v[0]) for k, v in data.items()}
        F = swaps(gi, sizes, N_SWAP)
        for ro, wf in READOUTS.items():
            w = weights_of(data, wf, gi, ro, 200)
            pr = {k: A.complex_pairs(*data[k], wf) for k in data}
            sd = A.sd0(A.offsets(pr, w, F))
            rows.append(dict(group=g, readout=ro, n_series=len(sizes), n_pairs=sum(sizes.values()), null_sd_h=sd,
                             mde_h=2.49 * sd, halfwidth90_h=1.645 * sd))
        print(g, f"{time.time() - t0:.0f} s", flush=True)
    d = pd.DataFrame(rows)
    for ro in READOUTS:
        s = d[d.readout == ro].set_index("group").null_sd_h
        d.loc[d.readout == ro, "D_pso_hs_halfwidth90_h"] = 1.645 * np.sqrt(s.psoriasis ** 2 +
                                                                            s.hidradenitis_suppurativa ** 2)
    d["H542_1_decidable"] = (d.group == "others") & (d.halfwidth90_h < abs(PSO_D))
    d["H542_2_decidable"] = d.D_pso_hs_halfwidth90_h < abs(PSO_D)
    (OUT / "power").mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "power/power.csv", index=False)
    print(d.round(3).to_string(index=False))


def score(groups, means, smoke=False):
    t0 = time.time()
    n_swap, n_cal, n_sets, n_boot, n_bw = (500, 200, 20, 100, 50) if smoke else (N_SWAP, N_CAL, N_SETS, N_BOOT, 1000)
    out = OUT / ("smoke" if smoke else "score")
    out.mkdir(parents=True, exist_ok=True)
    fam_rows, ser_rows, main, boots = [], [], [], {}
    for gi, (g, data) in enumerate(groups.items()):
        if smoke:
            data = A.smoke_swap(data, seed=gi)
        sizes = {k: len(v[0]) for k, v in data.items()}
        Ffull = swaps(gi, sizes, n_swap)
        Fcal = {k: np.vstack([np.zeros((1, sizes[k]), bool), Ffull[k][:n_cal]]) for k in data}
        Fid = {k: np.zeros((1, sizes[k]), bool) for k in data}
        for ro, wf in READOUTS.items():
            w = weights_of(data, wf, gi, ro, n_bw)
            pr = {k: A.complex_pairs(*data[k], wf) for k in data}
            o = A.offsets(pr, w, Fid)[0]
            null = A.offsets(pr, w, Ffull)
            p = float((1 + np.sum(A.wrap(null) <= o)) / (1 + n_swap))
            clock = A.offsets(pr, w, Fcal)
            sc = A.wsd(clock[1:])
            qs = {}
            for f, fam in enumerate(FAMILIES):
                crng = np.random.default_rng([542, gi, f])
                per = {k: P.pseudo_waveforms(means[k], n_sets, crng, WF14, fam) for k in data}
                M = np.empty((n_sets, n_cal + 1))
                for j in range(n_sets):
                    wfj = {k: (C.restrict(per[k][j], base=WF14) if ro == "core" else per[k][j]) for k in data}
                    M[j] = A.offsets({k: A.complex_pairs(*data[k], wfj[k]) for k in data}, w, Fcal)
                sj = np.array([A.wsd(m[1:]) for m in M])
                tau2 = np.maximum(0.0, M.var(0, ddof=1) - np.mean(sj ** 2))
                qd = norm.cdf((clock - M.mean(0)) / np.sqrt(tau2 + sc ** 2))
                qs[fam] = float(qd[0])
                fam_rows.append(dict(group=g, readout=ro, family=fam, offset_h=o, q=float(qd[0]),
                                     sets_mean_h=float(M[:, 0].mean()), calib_pass_rate=float(np.mean(qd[1:] < 0.05))))
            brng = np.random.default_rng([542, 5, gi])  # same draws for both readouts (paired 14-minus-core)
            bo = A.boot_offset(pr, w, brng, n_boot)
            boots[(g, ro)] = bo
            lo, hi = np.quantile(o + A.wrap(bo - o), [0.05, 0.95])
            row = dict(group=g, readout=ro, n_series=len(sizes), n_pairs=sum(sizes.values()), offset_h=o,
                       p_delay=p, null_sd_h=A.sd0(null), mde_h=2.49 * A.sd0(null), lo90=float(lo), hi90=float(hi),
                       q_matched=qs["matched"], q_responsive=qs["responsive"], q_broad=qs.get("responsive_broad"),
                       delay_called=bool(p < 0.05 and qs["matched"] < 0.05 and qs["responsive"] < 0.05))
            if g == "others":
                row.update(H542_1_pso_sized_excluded=bool(lo > PSO_D), H542_1_half_excluded=bool(lo > PSO_D / 2))
            main.append(row)
            for k in data:
                ser_rows.append(dict(group=g, readout=ro, cohort=k, n_pairs=sizes[k], weight=w[k],
                                     offset_h=float(np.angle(A.ccorr_one(pr[k])) * P.HOURS)))
        print(g, "done", f"{time.time() - t0:.0f} s", flush=True)
    diff = []
    for ro in READOUTS:
        op = next(r["offset_h"] for r in main if r["group"] == "psoriasis" and r["readout"] == ro)
        oh = next(r["offset_h"] for r in main if r["group"] == "hidradenitis_suppurativa" and r["readout"] == ro)
        D = A.wrap(op - oh)
        Db = D + A.wrap(A.wrap(boots[("psoriasis", ro)] - boots[("hidradenitis_suppurativa", ro)]) - D)
        lo, hi = np.quantile(Db, [0.05, 0.95])
        diff.append(dict(contrast="psoriasis_minus_hidradenitis", readout=ro, D_h=float(D), lo90=float(lo),
                         hi90=float(hi), H542_2=bool(hi < 0)))
    for g in ("others", "hidradenitis_suppurativa"):
        o14 = next(r["offset_h"] for r in main if r["group"] == g and r["readout"] == "14")
        oc = next(r["offset_h"] for r in main if r["group"] == g and r["readout"] == "core")
        d = A.wrap(o14 - oc)
        db = d + A.wrap(A.wrap(boots[(g, "14")] - boots[(g, "core")]) - d)  # shared patient draws
        lo, hi = np.quantile(db, [0.05, 0.95])
        diff.append(dict(contrast=f"{g}_14_minus_core", readout="paired", D_h=float(d), lo90=float(lo), hi90=float(hi),
                         reading="removed genes" if (lo > 0 or hi < 0) else "not decided: precision or the removed genes"))
    pd.DataFrame(main).to_csv(out / "main.csv", index=False)
    pd.DataFrame(fam_rows).to_csv(out / "families.csv", index=False)
    pd.DataFrame(ser_rows).to_csv(out / "per_series.csv", index=False)
    pd.DataFrame(diff).to_csv(out / "differences.csv", index=False)
    for x in (main, diff):
        print(pd.DataFrame(x).round(3).to_string(index=False))
    print(f"runtime {time.time() - t0:.0f} s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--go", action="store_true")
    a = ap.parse_args()
    if a.stage == "score" and not (a.smoke or a.go):
        sys.exit("score on the real labels needs --go; use --smoke to test the code path")
    limit_threads(4)
    groups, means = load()
    power(groups, means) if a.stage == "power" else score(groups, means, a.smoke)


if __name__ == "__main__":
    main()
