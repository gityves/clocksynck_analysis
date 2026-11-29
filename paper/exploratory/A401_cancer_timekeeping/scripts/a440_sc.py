"""A440 Part B (descriptive, no test): gain / own-scatter decomposition of purified cancer cells on the tumour-stroma host.

Registered in paper/docs/registered_experiments.md ("A440", Part B). Re-fits the A423 design with the clocksync public API
(`a423.cancer_frame`, same pooled stromal anchors, host, pseudo-clock sets seed [423, 0], 14-gene readout): for each cancer
with >= 5 split patients the targets are the c_HIGH half (more aberrant epithelial cells, `tumour:epi_high`), the c_LOW half
(`tumour:epi_low`) and, where the cancer has >= 3 anchor classes including fibroblasts (leave-one-out host), the tumour
fibroblasts (anchor read on its leave-one-out host; all patients of the cancer's frame with a fibroblast row).
Per target: n patients, c, |z|^2 = `z2` (clocksync: |z|^2 minus its sampling noise, truncated at 0) and `z2_debiased` (untruncated),
psi (own unaligned scatter), host spread V, S = z2 V, loudness A = sqrt(|z|^2 V + 2 psi) (`own_amplitude`); beside each the
median over the A423 matched pseudo-clock sets (200, refit per set; n_matched_ok). Output: output/a440/decomposition.csv.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A401_cancer_timekeeping/scripts/a440_sc.py --jobs 4 [--only BRCA ...]
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a401 as U  # noqa: E402
import a423 as W  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = U.OUT / "a440"
METRICS = ["coupling", "z2", "z2_debiased", "psi", "V", "S", "own_amplitude"]
FIB = "tumour:fibroblast"
log = W.log


def fit_table(Gu, classes, wf, targets) -> pd.DataFrame:
    return cs.Dataset(Gu, anchors=classes, waveform=wf, mixed_strata=True).fit(n_boot=0, gate=False, targets=targets).table


def set_chunk(Gu, classes, targets, ws):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = []
    for i, w in ws:
        try:
            t = fit_table(Gu, classes, w, targets)
            out += [dict(set=i, target=k, **{m: float(t.loc[k, m]) for m in METRICS}) for k in targets]
        except Exception as e:  # noqa: BLE001
            out.append(dict(set=i, error=f"{type(e).__name__}: {e}"[:200]))
    return out


def one_cancer(c, t, args) -> list[dict]:
    from clocksync.paired import pseudo_waveforms
    G, classes, genes = t["G"], t["classes"], t["genes"]
    tab = G[W.META + list(W.BASE.genes)]
    targets = [k for k in (W.HIGH, W.LOW) if G[G.compartment == k].donor.nunique() >= 5]
    if t["mode"] == "loo" and FIB in classes:
        targets.append(FIB)
    anc = t["anc"]
    frac = anc[genes].div(anc.depth, axis=0)
    lm = np.log(frac.mean() + 1e-12)[(anc[genes].mean() >= 1) | frac.columns.isin(list(W.BASE.genes))]
    ws = list(enumerate(pseudo_waveforms(lm, 200, np.random.default_rng([W.SEED, 0]), W.BASE, "matched")))
    used = sorted({g for _, w in ws for g in w.genes} | set(W.BASE.genes))
    Gu = G[W.META + used]
    obs = fit_table(tab, classes, W.BASE, targets)
    chunks = [ws[k::args.jobs * 2] for k in range(args.jobs * 2) if ws[k::args.jobs * 2]]
    res = pd.DataFrame([r for x in Parallel(n_jobs=args.jobs)(delayed(set_chunk)(Gu, classes, targets, ch) for ch in chunks) for r in x])
    rows = []
    for k in targets:
        m = res[res.target == k].dropna(subset=["coupling"]) if "target" in res else pd.DataFrame()
        name = {W.HIGH: "cancer_cells_c_HIGH", W.LOW: "cancer_cells_c_LOW", FIB: "fibroblasts"}[k]
        row = dict(cancer=c, compartment=name, patients=int(obs.loc[k, "n"]), host_classes="+".join(x.split(":")[1] for x in classes),
                   host_mode=t["mode"], n_matched_ok=len(m))
        for mt in METRICS:
            row[mt] = float(obs.loc[k, mt])
            row[f"matched_median_{mt}"] = float(m[mt].median()) if len(m) else np.nan
        row["loudness_A"] = row.pop("own_amplitude")
        row["matched_median_loudness_A"] = row.pop("matched_median_own_amplitude")
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--genome-jobs", type=int, default=2)
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    frames, donors, _ = U.pool_sources(args, OUT / "pool_log")
    from joblib.externals.loky import get_reusable_executor
    get_reusable_executor().shutdown(wait=True)
    donors = donors[donors.cancer.notna()].reset_index(drop=True)
    P = pd.read_csv(W.OUT / "power" / "patients.csv", dtype={"patient": str})
    P["split"] = P.n_high.fillna(0).ge(W.MIN_HALF) & P.n_low.fillna(0).ge(W.MIN_HALF)
    split = W.load_split_rows(W.OUT / "cache", sorted(set(P.source)))
    per = P[P.split].groupby("cancer").donor.nunique()
    cancers = [c for c in per.index if per[c] >= 5 and (args.only is None or c in args.only)]
    rows = []
    for c in cancers:
        t = W.cancer_frame(c, frames, donors, split, P)
        if t is None:
            log(f"{c}: no host")
            continue
        rows += one_cancer(c, t, args)
        pd.DataFrame(rows).to_csv(OUT / ("decomposition_partial.csv" if args.only else "decomposition.csv"), index=False)
        log(f"{c}: done ({t['n_split']} split patients, {(time.time() - t0) / 60:.1f} min)")
    log("done")


if __name__ == "__main__":
    main()
