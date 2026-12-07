"""A467: wording of a coupling (d*) loss by mechanism. Per cohort, compass stage 4 in fast mode on the clock and the
gene sets (`_contrast`, `_contrast_sets`, `_classify`), and the word of the target's d* call (compass `_call_word`:
lower amplitude, detached, detached and quieter, more own noise).

Cohort (H464.7 / A466): three stromal anchors, a T cell and the target "epithelial"; 120 donors (60 + 60), 08-18 h,
depth 2e6, gene noise 0.35 for the clock and 1,500 non-clock genes, every clock x 2.5 (A466). The target's case arm is
changed per scenario (SCENARIOS). Seeds 0-29 per scenario (the design scout used 9200+).

    RUN_CAP_GB=20 paper/common/run.sh a467_detach.py --reps 30 --jobs 12
    python a467_detach.py --smoke      (one cohort per scenario, seeds 9000+, 40 permutations, 4 + 4 sets)
Outputs: ../output/{calls.csv, rates.csv, summary.txt}
"""

import argparse
import importlib
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper" / "exploratory" / "compass_2026-12-03" / "audit"))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402
from clocksync.simulate import Compartment, simulate  # noqa: E402
from common import genome  # noqa: E402

C = importlib.import_module("clocksync.compass")
OUT = HERE.parent / "output"
WF = cs.gtex()
TAU, AMP = 0.35, 2.5
ANCHORS = ["fibroblast", "endothelial cell", "pericyte"]
LEVELS = ("control", "case")
SCENARIOS = {  # target's case arm: amplitude factor, phase sd (h), psi factor, broad programme; correct word
    "null": (1.0, 0.0, 1.0, False, None),
    "amp06": (0.6, 0.0, 1.0, False, "less coupled (lower amplitude)"),
    "jitter2": (1.0, 2.0, 1.0, False, "detached"),
    "jitter3": (1.0, 3.0, 1.0, False, "detached"),
    "detach_quiet": (0.7, 3.0, 1.0, False, "detached and quieter"),
    "noise10": (1.0, 0.0, 10.0, False, "less coupled (more own noise)"),
    "noise20": (1.0, 0.0, 20.0, False, "less coupled (more own noise)"),
    "broad": (1.0, 0.0, 1.0, True, "less coupled (more own noise)"),
}


def cohort(scenario, seed):
    amp, jit, psi, broad, _ = SCENARIOS[scenario]
    comps = {"fibroblast": Compartment(1.0, 0.05), "endothelial cell": Compartment(0.9 * np.exp(0.3j), 0.05),
             "pericyte": Compartment(0.8, 0.08), "T cell": Compartment(0.6, 0.15),
             "epithelial": Compartment(np.exp(0.2j), 0.1, mesor_sd=0),
             "epithelial_q": Compartment(amp * np.exp(0.2j), 0.1 * psi, mesor_sd=0, phase_sd_h=jit)}
    t, _ = simulate(WF, comps, n=120, window_h=(8, 18), seed=seed, depth=2e6, tau=TAU, amplitude=AMP)
    case = sorted(set(t.resection))[60:]
    t = t[~(((t.compartment == "epithelial") & t.resection.isin(case)) |
            ((t.compartment == "epithelial_q") & ~t.resection.isin(case)))].copy()
    t["compartment"] = t.compartment.replace({"epithelial_q": "epithelial"})
    ids = sorted(set(t.resection))
    donors = pd.DataFrame({"status": ["case" if d in case else "control" for d in ids]}, index=ids)
    t = genome(t.rename(columns={"resection": "donor"}), seed=seed + 10_000, tau=TAU)
    if broad:  # H464.7 broad programme on the target's case rows: donor-level loadings on every gene
        rng = np.random.default_rng([seed, 7])
        genes = [c for c in t.columns if c not in ("donor", "compartment", "depth") and
                 pd.api.types.is_numeric_dtype(t[c])]
        rows = np.flatnonzero((t.compartment == "epithelial").to_numpy() &
                              (donors.status.reindex(t.donor) == "case").to_numpy())
        load, u = rng.normal(0, 1, len(genes)), rng.normal(0, 0.35, len(rows))
        X = t[genes].to_numpy(float)
        X[rows] = rng.poisson(X[rows] * np.exp(u[:, None] * load[None, :]))
        t[genes] = X
    return t, donors


def one(scenario, seed, perm, n_sets, set_perm):
    limit_threads(1)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, d = cohort(scenario, seed)
        lab = d.status
        ds = Dataset(t, anchors=ANCHORS, donors=d, waveform=WF)
        targets = ds.compartments
        sets, _ = C._gene_sets(t, WF, n_sets, seed)
        c = C._contrast(ds, lab, LEVELS, targets, [], perm, 0, seed)
        q95, _, _ = C._contrast_sets(t, ANCHORS, d, sets, lab, LEVELS, targets, False, set_perm, 1)
        tab = C._classify(c, [], C.MARGINS, LEVELS, q95, True, set())
    x = tab.loc["epithelial"]
    man = str(x.manifestation)
    word = next((w for w in man.split(" + ") if w.startswith(("detached", "less coupled", "more coupled"))), "")
    return dict(scenario=scenario, seed=seed, call_coupling=x.get("call_coupling"), word=word, manifestation=man,
                d_star=x.d_star, log_z2_ratio=x.log_z2_ratio, p_log_z2=x.p_log_z2, log_psi_ratio=x.log_psi_ratio,
                p_log_psi=x.p_log_psi, log_loud_ratio=x.log_loud_ratio, p_log_loud=x.p_log_loud,
                seconds=time.time() - t0)


def rates(d):
    rows = []
    for s, x in d.groupby("scenario", sort=False):
        down = x[x.call_coupling == "down"]
        right = SCENARIOS[s][4]
        ok = down.word.str.startswith("detached") if right == "detached" else down.word == right
        rows.append(dict(scenario=s, n=len(x), d_star_calls=len(down), d_star_call_rate=len(down) / len(x),
                         correct_share=ok.mean() if len(down) and right else np.nan,
                         detached_share=down.word.str.startswith("detached").mean() if len(down) else np.nan,
                         z2_down=((x.p_log_z2 < 0.05) & (x.log_z2_ratio < 0)).mean(),
                         psi_up=((x.p_log_psi < 0.05) & (x.log_psi_ratio > 0)).mean(),
                         loud_down=((x.p_log_loud < 0.05) & (x.log_loud_ratio < 0)).mean(),
                         loud_up=((x.p_log_loud < 0.05) & (x.log_loud_ratio > 0)).mean(),
                         words="; ".join(f"{w} {n}" for w, n in down.word.value_counts().items())))
    return pd.DataFrame(rows)


def summary(r):
    R = r.set_index("scenario")
    out = ["A467 H467.1 (d* calls on the target; rules from the amendment)", ""]
    ok_a = True
    for s in SCENARIOS:
        if s == "null":
            continue
        n, sh = int(R.loc[s, "d_star_calls"]), R.loc[s, "correct_share"]
        if n >= 5:
            ok = sh >= 0.70
            ok_a &= ok
            out.append(f"  (a) {s}: correct {sh:.3f} of {n} d* calls: {'PASS' if ok else 'FAIL'}")
        else:
            out.append(f"  (a) {s}: {n} d* calls (< 5): not assessed")
    ok_b = True
    for s in ("amp06", "noise10", "noise20", "broad"):
        v = R.loc[s, "detached_share"]
        ok = not (v > 0.10)
        ok_b &= ok
        out.append(f"  (b) {s}: 'detached' in {v:.3f} of d* calls: {'PASS' if ok else 'FAIL'}")
    v = R.loc["null", "d_star_call_rate"]
    ok_c = v <= 0.10
    out.append(f"  (c) null: d* calls {v:.3f}: {'PASS' if ok_c else 'FAIL'}")
    out.append(f"  H467.1: {'PASS' if ok_a and ok_b and ok_c else 'FAIL'}")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    s0, perm, n_sets, set_perm, out = 0, C.SETTINGS["fast"]["perm"], C.SETTINGS["fast"]["gene_sets"], \
        C.SETTINGS["fast"]["gene_set_perm"], OUT
    if a.smoke:
        a.reps, s0, perm, n_sets, set_perm, out = 1, 9000, 40, 4, 10, OUT / "smoke"
    out.mkdir(parents=True, exist_ok=True)
    jobs = [(s, s0 + i) for s in SCENARIOS for i in range(a.reps)]
    rows, t0 = [], time.time()
    gen = Parallel(n_jobs=a.jobs, return_as="generator_unordered")(
        delayed(one)(s, i, perm, n_sets, set_perm) for s, i in jobs)
    for i, res in enumerate(gen, 1):
        rows.append(res)
        print(f"[{time.time() - t0:6.0f}s] {i}/{len(jobs)} {res['scenario']} seed {res['seed']} "
              f"{res['seconds']:.0f}s", flush=True)
        if i % 20 == 0:
            pd.DataFrame(rows).to_csv(out / "calls.csv", index=False)
    d = pd.DataFrame(rows).sort_values(["scenario", "seed"])
    d.to_csv(out / "calls.csv", index=False)
    r = rates(d)
    r.to_csv(out / "rates.csv", index=False)
    txt = summary(r)
    (out / "summary.txt").write_text(txt + "\n")
    print(r.drop(columns="words").round(3).to_string(index=False))
    print(txt)


if __name__ == "__main__":
    main()
