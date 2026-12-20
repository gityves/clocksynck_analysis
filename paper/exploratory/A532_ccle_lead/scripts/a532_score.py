"""A532 descriptive run (one run; reading fixed before it in paper/docs/registered_experiments.md, "A532 descriptive run").

Units and design as the power note (`a532_power.load_units`): GTEx skin (P532.0), CCLE pooled (H532.1, H532.2), Fibroblast lines and
lineages with >= 30 lines (descriptive). Primary split-gene lead (50 splits, 10,000 permutations within stratum, 2,000 bootstrap
resamples within lineage), matched (20 thinning reps) and per-gene leads on the same bootstrap draws; 13 genes (DBP out); seed 532.
Companions (CCLE pooled and GTEx skin): 200 matched + 200 responsive pseudo-waveform sets drawn from genes with >= 1 kb of direct
intron, split lead and kappa only.

    python a532_score.py --check   unspliced := spliced thinned to the unspliced depth (code check) -> output/score_check/
    python a532_score.py           the real run -> output/score/
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings

import numpy as np
import pandas as pd

import a532_power as P
from clocksync import lead as L
from clocksync.config import limit_threads
from clocksync.paired import pseudo_waveforms
from common.development import log_mean

N_PERM, N_BOOT, N_SPLITS, MATCH_REPS, N_SETS, MIN_LINEAGE = 10_000, 2_000, 50, 20, 200, 30


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def thinned_copy(real: P.Real, rng) -> np.ndarray:
    """Code check: spliced counts binomially thinned to the unspliced depth of each sample."""
    p = np.clip(real.du / real.ds, 0, 1)[:, None]
    return rng.binomial(real.s.astype(np.int64), np.broadcast_to(p, real.s.shape)).astype(float)


def subset(real: P.Real, m) -> P.Real:
    strata = pd.factorize(real.strata[m])[0]
    groups = pd.factorize(real.groups[m])[0]
    return P.Real(real.s[m], real.u[m], real.ds[m], real.du[m], strata, groups)


def leads(real: P.Real, u, rng) -> dict:
    boot = L.bootstrap(real.groups, rng, N_BOOT)
    sp = L.split_lead(real.s, u, P.WF, real.ds, real.du, real.Z, groups=real.strata, n_splits=N_SPLITS, n_perm=N_PERM,
                      n_boot=N_BOOT, boot=boot, rng=rng)
    ma = L.pre_mrna_lead(real.s, u, P.WF, real.ds, real.du, real.Z, groups=real.strata, strata=real.strata,
                         reps=MATCH_REPS, n_perm=N_PERM, n_boot=N_BOOT, boot=boot, rng=rng)
    perm = L.permutations(real.strata, rng, N_PERM)
    ys, yu = L.log_fractions(real.s, real.ds, real.Z), L.log_fractions(u, real.du, real.Z)
    pg = L.pergene_lead(ys, yu, real.s, P.WF, perm, boot)[0]
    row = {"n": len(real.s), "n_strata": real.strata.max() + 1, "n_groups": real.groups.max() + 1}
    for k, v in (("split", sp), ("matched", ma), ("pergene", pg)):
        row.update(v.as_dict(f"{k}_"))
    row["cyc_pass"] = bool(sp.gate_p < 0.05 and sp.lo > 0 and sp.hi < 6)
    row["static_pass"] = bool(sp.gate_p < 0.05 and sp.lo > -0.5 and sp.hi < 0.5)
    return row


def companion_tables(src, samples, check, rng):
    """Spliced / unspliced counts (samples x gene symbols) of genes with >= 1 kb direct intron, clock genes excluded."""
    gr = pd.read_csv(P.INV / "gene_regions.csv")
    gr = gr[~gr.flag_lt1kb_intron & ~gr.gene_name.isin(P.GENES) & ~gr.gene_name.duplicated(keep=False)]
    sp = pd.read_parquet(P.D / f"{src}_spliced.parquet")
    keep = gr[gr.gene_id.isin(sp.index)]
    s = sp.loc[keep.gene_id, samples].T.set_axis(keep.gene_name.to_numpy(), axis=1)
    if check:
        return s, None
    un = pd.read_parquet(P.D / f"{src}_unspliced.parquet")
    u = un.loc[keep.gene_id, samples].T.set_axis(keep.gene_name.to_numpy(), axis=1)
    return s, u


def companions(real: P.Real, samples, src, check, rng) -> pd.DataFrame:
    s, u = companion_tables(src, samples, check, rng)
    if check:
        p = np.clip(real.du / real.ds, 0, 1)[:, None]
        u = pd.DataFrame(rng.binomial(s.to_numpy(np.int64), np.broadcast_to(p, s.shape)), columns=s.columns)
    clock = pd.DataFrame(real.s, columns=P.GENES)  # expression matching needs the clock genes' own levels
    lm = log_mean(pd.concat([s.reset_index(drop=True), clock], axis=1), real.ds)
    rows = []
    for kind in ("matched", "responsive"):
        for i, w in enumerate(pseudo_waveforms(lm, N_SETS, rng, P.WF, kind)):
            g = list(w.genes)
            if len(set(g)) < len(g):
                rows.append(dict(kind=kind, set=i, ok=False))
                continue
            r = L.split_lead(s[g].reset_index(drop=True), u[g].reset_index(drop=True), w, real.ds, real.du, real.Z,
                             groups=real.strata, n_splits=N_SPLITS, n_perm=1, n_boot=0, rng=rng)
            rows.append(dict(kind=kind, set=i, ok=True, delta=r.delta, kappa=r.kappa))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    limit_threads(4)
    warnings.filterwarnings("ignore")
    out = P.OUT.parent / ("score_check" if a.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    units, _ = P.load_units()
    q = pd.read_csv(P.D / "qc.csv")
    m = pd.read_csv(P.MODELS)[["ModelID", "OncotreeLineage"]]
    rows, comps = [], []
    plan = [("gtex_skin", units["gtex_skin"], None), ("ccle_pooled", units["ccle_pooled"], None),
            ("fibroblast", units["fibroblast"], None)]
    cc = q[(q.source == "ccle") & (q.group != "Fibroblast")].sort_values("sample").reset_index(drop=True)
    for lin, k in cc.group.value_counts().items():
        if k >= MIN_LINEAGE:
            plan.append((f"lineage:{lin}", subset(units["ccle_pooled"], (cc.group == lin).to_numpy()), None))
    for i, (name, real, _) in enumerate(plan):
        rng = np.random.default_rng([P.SEED, 9, i, int(a.check)])
        u = thinned_copy(real, rng) if a.check else real.u
        row = {"unit": name, **leads(real, u, rng)}
        rows.append(row)
        log(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items() if not k.endswith("draws")})
        pd.DataFrame(rows).to_csv(out / "leads.csv", index=False)
    for i, (name, src, sel) in enumerate((("gtex_skin", "gtex", q.source == "gtex"),
                                          ("ccle_pooled", "ccle", (q.source == "ccle") & (q.group != "Fibroblast")))):
        samples = q[sel].sort_values("sample")["sample"].tolist()
        c = companions(units[name], samples, src, a.check, np.random.default_rng([P.SEED, 10, i, int(a.check)]))
        c.insert(0, "unit", name)
        comps.append(c)
        log(name, "companions done", int(c.ok.sum()), "of", len(c))
    C = pd.concat(comps)
    C.to_csv(out / "companions.csv", index=False)
    summ = (C[C.ok].groupby(["unit", "kind"])
            .agg(n_sets=("delta", "size"), delta_q05=("delta", lambda x: np.quantile(x, 0.05)),
                 delta_q50=("delta", "median"), delta_q95=("delta", lambda x: np.quantile(x, 0.95)),
                 kappa_q95=("kappa", lambda x: np.quantile(x, 0.95))).reset_index())
    summ.to_csv(out / "companion_summary.csv", index=False)
    R = pd.DataFrame(rows).set_index("unit")
    p0 = bool(R.loc["gtex_skin", "cyc_pass"])
    h1 = bool(R.loc["ccle_pooled", "cyc_pass"] and R.loc["ccle_pooled", "pergene_delta"] > 0)
    tests = pd.DataFrame([dict(test="P532.0", passes=p0), dict(test="H532.1", passes=h1 and p0),
                          dict(test="H532.2", passes=bool(R.loc["ccle_pooled", "static_pass"]) and p0)])
    tests.to_csv(out / "tests.csv", index=False)
    print(tests.to_string(index=False))
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
