"""A580 (registered in paper/docs/registered_experiments.md): outputs against their own tissue's clock, calibrated.

    python a580.py mouse                  # known shifts under inverted feeding, and a liver without its clock
    python a580.py gtex --jobs 8          # human tissues: do outputs follow the clock; false positives; power
Outputs (`../output/`): mouse_shifts.csv, mouse_knockout.csv | gtex_baseline.csv, gtex_false_positives.csv, gtex_power.csv,
programmes.csv (gene, amplitude, peak hour per tissue: aggregates over sudden deaths), gates.csv.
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
sys.path[:0] = [str(HERE.parent), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import mouse as M  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS, Waveform  # noqa: E402
from clocksync.waveform import mouse as mouse_waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS = 580, 200
MATCH = {"liver": "Liver", "heart": "Heart", "kidney": "Kidney cortex", "VAT": "eWAT", "Liver": "Liver", "WAT": "eWAT", "Lung": "Lung"}
TESTS = ("p_any", "p_align", "p_shift", "p_slope", "p_change", "p_gain")   # the last two: added after the first run (gain = slope / reliability)
PLANTS = {"shift 2 h": 2, "shift 3 h": 3, "shift 4 h": 4, "slope halved": None, "half detached": None, "clock halved": None, "none": 0}


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def timed(state, zt) -> complex:
    """Complex daily amplitude of a state at balanced known hours."""
    return complex(np.mean(state * np.exp(-1j * np.asarray(zt, float) * C.W24)))


def h(z) -> float:
    return float(np.angle(z) * HOURS)


def mouse_programme(tissue) -> Waveform:
    X, d = M.load("deota", MATCH[tissue])
    k = (d.arm == "ALF").to_numpy()
    return C.rhythmic_programme(X.rows(k), d.zt[k])


def stage_mouse(_):
    rows, K = [], mouse_waveform()
    for source, tissues, (ctrl, case) in (("xin", M.XIN, ("N", "D")), ("manella", M.MANELLA, ("AL", "DF"))):
        for t in tissues:
            X, d = M.load(source, t)
            if source == "manella":
                k = (d.genotype == "AlbCre").to_numpy()
                X, d = X.rows(k), d[k]
            w = C.restrict(mouse_programme(t), X.level.index)
            is_case = (d.arm == case).to_numpy()
            S = C.scores(X, K, [w, *C.matched_programmes(X, w, N_SETS, [SEED, len(rows)])], d.arm)
            r = C.contrast(S, is_case, rng=[SEED, len(rows), 1])
            c = {(n, a): timed(v[is_case == a], d.zt[is_case == a]) for n, v in (("x", S.x), ("y", S.y)) for a in (True, False)}
            clock, outputs = c["x", True] / c["x", False], c["y", True] / c["y", False]
            rows.append(dict(source=source, tissue=t, genes=len(w.genes), timed_shift_h=h(outputs / clock), clock_shift_h=h(clock),
                             outputs_shift_h=h(outputs), clock_amp_ratio=abs(clock), outputs_amp_ratio=abs(outputs),
                             **{k: v for k, v in r.items() if k not in ("dr", "da", "null", "null_a")}))
            log(source, t, "done")
    T = pd.DataFrame(rows)
    err = (T.shift_h - T.timed_shift_h + 12) % 24 - 12
    lo, hi = T.shift_lo - T.shift_h, T.shift_hi - T.shift_h
    T["error_h"], T["covered"] = err, (-err >= lo) & (-err <= hi)
    T.to_csv(OUT / "mouse_shifts.csv", index=False)
    X, d = M.load("manella", "Liver")
    k = (d.arm == "AL").to_numpy()
    X, d = X.rows(k), d[k]
    w = C.restrict(mouse_programme("Liver"), X.level.index)
    S = C.scores(X, K, [w, *C.matched_programmes(X, w, N_SETS, [SEED, 99])], d.genotype)
    ko = (d.genotype == "BLKO").to_numpy()
    r = C.contrast(S, ko, rng=[SEED, 99, 1])
    a = {(n, g): timed(v[ko == g], d.zt[ko == g]) for n, v in (("x", S.x), ("y", S.y)) for g in (True, False)}
    ko_row = dict(clock_amp_ratio=abs(a["x", True] / a["x", False]), outputs_amp_ratio=abs(a["y", True] / a["y", False]),
                  **{k: v for k, v in r.items() if k not in ("dr", "da", "null", "null_a")})
    pd.DataFrame([ko_row]).to_csv(OUT / "mouse_knockout.csv", index=False)
    gates = [dict(gate="G580.1", value=float(err.abs().median()), detail=f"{int((err.abs() > 2).sum())} of 7 above 2 h",
                  passed=bool(err.abs().median() <= 1 and (err.abs() > 2).sum() <= 1)),
             dict(gate="G580.2", value=int(T.covered.sum()), detail="of 7 covered", passed=bool(T.covered.sum() >= 6)),
             dict(gate="G580.3", value=r["p_clock"], detail=f"reliability ratio {r['rel_ratio']:.2f}", passed=bool(r["p_clock"] < 0.05 and r["rel_ratio"] < 1))]
    pd.DataFrame(gates).to_csv(OUT / "gates_mouse.csv", index=False)
    show = ["source", "tissue", "genes", "clock_shift_h", "outputs_shift_h", "timed_shift_h", "shift_h", "shift_lo", "shift_hi", "error_h", "covered",
            "align_control", "align_case", "p_any", "p_shift", "p_align", "p_companion", "rel_control", "rel_case"]
    print(T[show].round(2).to_string(index=False))
    print(pd.Series(ko_row).round(3).to_string())
    print(pd.DataFrame(gates).to_string(index=False))


# ---- human ---------------------------------------------------------------------------------------------------------------------------


def gtex_tissues(min_donors=60, hardy=(1, 2), require_tod=True):
    """tissue -> (Expression adjusted for age, sex and ischaemic time; donors)."""
    from common import gtex
    pb, don = gtex.load(hardy=hardy, genes="all", depth="sum", require_tod=require_tod, min_donors=min_donors)
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes = list(cols[~cols.duplicated(keep=False)])
    out = {}
    for t, r in pb.groupby("compartment"):
        X = C.Expression.from_counts(r.set_index("donor")[genes], r.depth.to_numpy(float), min_cpm=5)
        d = don.loc[X.y.index]
        out[t] = X.adjusted(d[["age", "male", "ischaemic_h"]]), d
    return out


def planted(S: C.Scores, b: complex, case, kind, rng) -> C.Scores:
    """Outputs of the cases changed by a known amount, on real persons: y + (e^{i d} - 1) b x and its variants."""
    y, x = S.y.copy(), S.x
    if kind.startswith("shift"):
        y[case] += (np.exp(1j * PLANTS[kind] / HOURS) - 1) * b * x[case]
    elif kind == "slope halved":
        y[case] -= 0.5 * b * x[case]
    elif kind == "half detached":
        k = rng.permutation(np.flatnonzero(case))[: case.sum() // 2]
        y[k] += b * (x[rng.permutation(k)] - x[k])
    if kind == "clock halved":     # the whole rhythm of the cases is half as wide, own noise of the clock reading unchanged
        rel = max(S.q.mean() / np.mean(np.abs(x) ** 2), 0.1)
        x, q = x.copy(), S.q.copy()
        noise = np.sqrt((1 - rel) * np.mean(np.abs(x) ** 2) * 0.75 / 2) * (rng.normal(size=case.sum()) + 1j * rng.normal(size=case.sum()))
        y[case] -= 0.5 * b / rel * rel * x[case]
        x[case] = 0.5 * x[case] + noise
        q[case] = np.abs(x[case]) ** 2 - (1 - rel) * np.mean(np.abs(S.x) ** 2)
        return C.Scores((y * np.conj(x))[:, None], q, S.r[:, :1], (np.abs(y) ** 2)[:, None], x, y, S.names[:1])
    return C.Scores((y * np.conj(x))[:, None], S.q, S.r[:, :1], (np.abs(y) ** 2)[:, None], x, y, S.names[:1])


def take(S: C.Scores, k) -> C.Scores:
    return C.Scores(S.p[k][:, :1], S.q[k], S.r[k][:, :1], S.y2[k][:, :1], S.x[k], S.y[k], S.names[:1])


_G: dict = {}


def tissue_task(t):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    X, d = _G["data"][t]
    i = sorted(_G["data"]).index(t)
    tod, shared = d.tod.to_numpy(float), C.restrict(_G["shared"], X.level.index)
    day = (tod >= 8) & (tod < 18)
    rng = np.random.default_rng([SEED, i])
    fold = rng.permutation(len(d)) % 2
    zero = np.zeros(len(d))
    base, out = [], {}
    progs = {"shared": [(shared, np.ones(len(d), bool))]}
    full = C.rhythmic_programme(X, tod)
    halves = [(C.rhythmic_programme(X.rows(fold != f), tod[fold != f]), fold == f) for f in (0, 1)]
    if all(w is not None for w, _ in halves):
        progs["tissue"] = halves
    for name, parts in progs.items():
        for window, keep in (("all", np.ones(len(d), bool)), ("08-18", day)):
            got = []
            for j, (w, rows) in enumerate(parts):
                k = rows & keep
                S = C.scores(X.rows(k), C.CLOCK, [w, *C.matched_programmes(X, w, N_SETS, [SEED, i, j])], zero[k])
                m = C._moments(S, np.ones((1, k.sum())) / k.sum())
                got.append((m["r"][0], m["b"][0], m["rel"][0], int(k.sum()), C.baseline(S, rng=1)["shift_se"]))
            r = np.mean([np.abs(g[0]) for g in got], 0)
            b0 = np.mean([g[1][0] for g in got])
            base.append(dict(tissue=t, programme=name, window=window, donors=sum(g[3] for g in got), genes=len(parts[0][0].genes),
                             align=r[0], companion_median=float(np.median(r[1:])), companion_q95=float(np.quantile(r[1:], .95)),
                             p_companion=C._p(r[0], r[1:]), slope=abs(b0), offset_h=h(b0), clock_rel=float(np.mean([g[2] for g in got]))))
    # false positives and power, shared programme and (where there is one) the tissue's own, daytime deaths
    fp, pw = [], []
    for name, w in (("shared", shared), ("tissue", full)):
        if w is None:
            continue
        S = C.scores(X.rows(day), C.CLOCK, [w], zero[day])
        n = int(day.sum())
        b = complex(C.reading(S)["b"])
        for _ in range(_G["reps"]):
            c = rng.permutation(n) < n // 2
            r = C.contrast(S, c, n_perm=199, n_boot=2, rng=rng)
            fp.append(dict(tissue=t, programme=name, **{k: r[k] < 0.05 for k in ("p_any", "p_align", "p_shift", "p_slope", "p_clock", "p_change", "p_gain")}))
        for per_arm in (50, 100):
            c = np.arange(2 * per_arm) < per_arm
            for kind in PLANTS:
                hit = []
                for _ in range(_G["reps"]):
                    Sk = take(S, rng.integers(0, n, 2 * per_arm))
                    r = C.contrast(planted(Sk, b, c, kind, rng), c, n_perm=199, n_boot=2, rng=rng)
                    hit.append([r[k] < 0.05 for k in TESTS])
                pw.append(dict(tissue=t, programme=name, per_arm=per_arm, plant=kind, donors=n,
                               **dict(zip(TESTS, np.mean(hit, 0)))))
    prog = pd.DataFrame(dict(tissue=t, gene=full.genes, amp=full.amp, hour=np.asarray(full.psi) / C.W24)) if full is not None else None
    return base, pd.DataFrame(fp).groupby(["tissue", "programme"]).mean().reset_index(), pw, prog


def stage_gtex(args):
    _G.update(data=gtex_tissues(), shared=C.shared_programme(), reps=args.reps)
    log(len(_G["data"]), "tissues loaded")
    with Pool(args.jobs) as pool:
        res = pool.map(tissue_task, sorted(_G["data"]), chunksize=1)
    B = pd.DataFrame([r for x in res for r in x[0]])
    B.to_csv(OUT / f"gtex_baseline{args.tag}.csv", index=False)
    F = pd.concat([x[1] for x in res])
    F.to_csv(OUT / f"gtex_false_positives{args.tag}.csv", index=False)
    P = pd.DataFrame([r for x in res for r in x[2]])
    P.to_csv(OUT / f"gtex_power{args.tag}.csv", index=False)
    pd.concat([x[3] for x in res if x[3] is not None]).to_csv(OUT / f"programmes{args.tag}.csv", index=False)
    share = B.assign(ok=B.p_companion <= 0.05).groupby(["programme", "window"]).agg(tissues=("ok", "size"), follow=("ok", "mean"), align=("align", "median"),
                                                                                 companion=("companion_median", "median"), offset_h=("offset_h", "median"), rel=("clock_rel", "median"))
    fpm = F.groupby("programme")[[*TESTS, "p_clock"]].mean()
    print(share.round(3).to_string())
    print(B[B.window == "08-18"].round(2).to_string(index=False))
    print(fpm.round(3).to_string())
    print(P.groupby(["programme", "per_arm", "plant"])[list(TESTS)].median().round(2).to_string())
    ok = share.xs("all", level="window").follow
    pd.DataFrame([dict(gate="G580.4", value=float(ok.min()), detail=ok.round(3).to_dict(), passed=bool((ok >= .75).all())),
                  dict(gate="G580.5", value=float(fpm[["p_any", "p_align", "p_shift", "p_slope"]].to_numpy().max()), detail="largest mean rate",
                       passed=bool(((fpm[["p_any", "p_align", "p_shift", "p_slope"]] >= .03) & (fpm[["p_any", "p_align", "p_shift", "p_slope"]] <= .07)).all().all()))]
                 ).to_csv(OUT / f"gates_gtex{args.tag}.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("mouse", "gtex"))
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--tag", default="", help="suffix of the output files (a second run does not overwrite the first)")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    limit_threads(4)
    {"mouse": stage_mouse, "gtex": stage_gtex}[a.stage](a)
