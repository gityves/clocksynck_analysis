"""A475 Part 2 rows 1.2 (MuTHER), 1.4 (Wu skin layers), 4.6 (lesions, five series): array designs through `cs.compass`
with `pairs=` and log2 values. Public API, fast mode, seed 0, n_jobs 1. Outputs in output/<name>/, time in timing.csv.

    python p1_arrays.py muther_skin|muther_lcl|wu|lesion --gse GSE16134
"""
from __future__ import annotations

import argparse
import gzip
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
PAPER = HERE.parents[2]
PREP = PAPER / "exploratory/A254_paired_lesions/output/prep"
sys.path.insert(0, str(PAPER))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

SRC = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/skin_wu2020_gse139301")
SHEET = PAPER / "exploratory/scouts_2026-11-12/output/wu2020_GSE139300_GSE139301_samples.csv"


def run(name, data, **kw):
    t0 = time.time()
    res = cs.compass(data, mode="fast", seed=0, n_jobs=1, out_dir=OUT / name, **kw)
    print(res.summary(), flush=True)
    f = OUT / "timing.csv"
    pd.DataFrame([dict(name=name, seconds=round(time.time() - t0), n_jobs=1)]).to_csv(f, mode="a", header=not f.exists(),
                                                                                  index=False)
    return res


def stack(parts):
    """parts: {compartment: (persons x genes frame)} -> one matrix, sheet (donor, compartment)."""
    xs, rows = [], []
    for comp, x in parts.items():
        x = x.copy()
        x.index = [f"{comp}|{p}" for p in x.index]
        xs.append(x)
        rows += [dict(sample=f"{comp}|{p}", donor=p, compartment=comp) for p in [i.split("|", 1)[1] for i in x.index]]
    return pd.concat(xs), pd.DataFrame(rows).set_index("sample")


def muther(other):
    ps = pd.read_csv(PREP / "muther_persons.csv", dtype=str)
    keep = ps.person[(ps.has_fat == "True") & (ps[f"has_{other}"] == "True")] if other != "skin" else \
        ps.person[(ps.has_fat == "True") & (ps.has_skin == "True")]
    parts = {}
    for k in ("fat", other):
        x = pd.read_parquet(PREP / f"muther_{k}_expr.parquet").astype(float)
        parts[k] = x.loc[x.index.isin(keep)]
    x, s = stack(parts)
    return run(f"muther_fat_{other}", x, samples=s, donor="donor", compartment="compartment", values="log2",
               pairs={"fat": other}, anchors=None, sampling="hospital hours")


def wu():
    sheet = pd.read_csv(SHEET).set_index("sample_id")
    sym = {}
    with open(SRC / "GPL13667_full.txt", errors="replace") as f:
        for line in f:
            if line[0] in "#^!":
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) > 14 and p[14] and p[14] != "---" and p[0] != "ID":
                sym[p[0]] = canonical(p[14].split("///")[0].strip())
    parts = {}
    for layer, gse in (("epidermis", "GSE139301"), ("dermis", "GSE139300")):
        with gzip.open(SRC / f"{gse}_series_matrix.txt.gz", "rt") as f:
            skip = next(i for i, l in enumerate(f) if l.startswith("!series_matrix_table_begin")) + 1
        x = pd.read_csv(SRC / f"{gse}_series_matrix.txt.gz", sep="\t", skiprows=skip, index_col=0, comment="!")
        x = x.loc[x.index.isin(sym)].astype(np.float32)
        s = sheet.loc[x.columns]
        k = s.index[(s.arm != "timed_men") & (s.site == "forearm")]
        g = pd.Series({i: sym[i] for i in x.index})
        mean = x[k].mean(1)
        specific = ~g.index.str.contains("_s_|_x_")
        has_spec = pd.Series(specific, index=g.index).groupby(g).transform("any")
        cand = mean[(specific | ~has_spec.to_numpy())]
        best = cand.groupby(g[cand.index]).idxmax()
        m = x.loc[best.to_numpy(), k].T
        m.columns = best.index
        m.index = s.loc[k, "subject_id"].to_numpy()
        parts[layer] = m[~m.index.duplicated()].astype(float)
    ids = parts["dermis"].index.intersection(parts["epidermis"].index)
    parts = {k: v.loc[ids] for k, v in parts.items()}
    x, s = stack(parts)
    return run("wu_forearm", x, samples=s, donor="donor", compartment="compartment", values="log2",
               pairs={"dermis": "epidermis"}, anchors=None, sampling="hospital hours")


def lesion(acc):
    """Samples of a person and condition combined as in the old loader (counts summed, log values averaged)."""
    x = pd.read_parquet(PREP / f"{acc}_expr.parquet")
    s = pd.read_csv(PREP / f"{acc}_sheet.csv", dtype={"person": str}).set_index("sample")
    s = s[s.condition.isin(["lesion", "nonlesion"])]
    x = x.loc[s.index].astype(float)
    counts = bool((s.kind == "counts").all())
    key = [s.person.to_numpy(), s.condition.to_numpy()]
    agg = x.groupby(key).sum() if counts else x.groupby(key).mean()
    both = agg.groupby(level=0).size()
    agg = agg.loc[both.index[both == 2]]
    agg.index = [f"{p}|{c}" for p, c in agg.index]
    sh = pd.DataFrame(dict(donor=[i.split("|")[0] for i in agg.index], compartment=[i.split("|")[1] for i in agg.index]),
                      index=agg.index)
    return run(f"lesion_{acc}", agg, samples=sh, donor="donor", compartment="compartment",
               values="counts" if counts else "log2", pairs={"lesion": "nonlesion"}, anchors=None,
               sampling="hospital hours")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["muther_skin", "muther_lcl", "wu", "lesion"])
    ap.add_argument("--gse")
    a = ap.parse_args()
    limit_threads(1)
    OUT.mkdir(exist_ok=True)
    {"muther_skin": lambda: muther("skin"), "muther_lcl": lambda: muther("lcl"), "wu": wu,
     "lesion": lambda: lesion(a.gse)}[a.which]()
