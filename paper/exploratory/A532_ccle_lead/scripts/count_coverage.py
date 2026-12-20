"""A532 counts: per-run spliced / unspliced (direct intron) counts from recount3 per-base coverage bigWigs.

For each job in output/inventory/jobs.csv: download the bigWig to $SCCC_DATA/tmp/a532 (parse only, never executed), record size and
sha256, sum coverage over every gene's spliced and direct-intron regions (regions.parquet of build_regions.py), divide by `read_len`
(recount_qc star.average_mapped_length = summed mate length, recount3's own rule, so counts are fragments; mate-level counts =
2 x these for paired runs), save a shard (<sample>.npz + one line in shards/provenance.tsv) and DELETE the bigWig.
Resumable: samples with a shard are skipped. Progress is logged every ~5 min. `assemble` writes the matrices.
Usage: count_coverage.py run [--jobs 4] [--limit N] [--sources ccle,gtex] [--only id1,id2]   |   count_coverage.py assemble
Environment: conda env sccc_bw (pyBigWig).
"""
import argparse
import hashlib
import os
import sys
import time
import urllib.request
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

D = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
HERE = Path(__file__).resolve().parent
JOBS = HERE.parents[0] / "output" / "inventory" / "jobs.csv"
OUT = D / "recount3_a532"
SHARDS = OUT / "shards"
TMP = D / "tmp" / "a532"
_R = {}


def regions():
    if not _R:
        reg = pd.read_parquet(OUT / "regions" / "regions.parquet")
        gr = pd.read_csv(OUT / "regions" / "gene_regions.csv")
        idx = pd.Series(np.arange(len(gr)), index=gr.gene_id)
        reg["gi"] = idx.loc[reg.gene_id].values
        _R["reg"] = {(k, c): (g.start0.values, g.end0.values, g.gi.values) for (k, c), g in reg.groupby(["kind", "chrom"], observed=True)}
        _R["n"] = len(gr)
        _R["genes"] = gr.gene_id.values
    return _R


def fetch(url, dest, tries=4):
    for t in range(tries):
        try:
            h = hashlib.sha256()
            with urllib.request.urlopen(url, timeout=120) as r, open(dest, "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
                    h.update(chunk)
            return h.hexdigest(), os.path.getsize(dest)
        except Exception as e:  # noqa: BLE001
            print(f"retry {t} {url}: {e}", flush=True)
            time.sleep(10 * (t + 1))
    raise RuntimeError(f"download failed: {url}")


def sums(bw, R):
    out = {"spl": np.zeros(R["n"]), "unspl": np.zeros(R["n"])}
    chroms = bw.chroms()
    total = 0.0
    for chrom, L in chroms.items():
        if not any((k, chrom) in R["reg"] for k in out):
            continue
        v = bw.values(chrom, 0, L, numpy=True)
        np.nan_to_num(v, copy=False)
        P = np.concatenate([[0.0], np.cumsum(v, dtype=np.float64)])
        del v
        for k in out:
            if (k, chrom) in R["reg"]:
                s, e, gi = R["reg"][(k, chrom)]
                out[k] += np.bincount(gi, weights=P[e] - P[s], minlength=R["n"])
    return out


def work(job):
    sid = job["sample"]
    shard = SHARDS / f"{sid}.npz"
    if shard.exists():
        return sid, "skip"
    R = regions()
    dest = TMP / f"{sid}.bw"
    try:
        sha, size = fetch(job["url"], dest)
        t0 = time.time()
        bw = pyBigWig.open(str(dest))
        s = sums(bw, R)
        bw.close()
        rl = float(job["read_len"])
        np.savez(SHARDS / f"{sid}.tmp.npz", spl=(s["spl"] / rl).astype(np.float32), unspl=(s["unspl"] / rl).astype(np.float32))
        os.replace(SHARDS / f"{sid}.tmp.npz", shard)
        with open(SHARDS / "provenance.tsv", "a") as f:
            f.write(f"{sid}\t{job['url']}\t{size}\t{sha}\t{rl}\n")
        return sid, f"ok {time.time() - t0:.0f}s"
    except Exception as e:  # noqa: BLE001
        return sid, f"FAILED {e}"
    finally:
        dest.unlink(missing_ok=True)


def run(a):
    SHARDS.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    jobs = pd.read_csv(JOBS)
    jobs = jobs[jobs.source.isin(a.sources.split(","))]
    if a.only:
        jobs = jobs[jobs["sample"].isin(a.only.split(","))]
    if a.limit:
        jobs = jobs.head(a.limit)
    todo = [r for r in jobs.to_dict("records") if not (SHARDS / f"{r['sample']}.npz").exists()]
    print(f"{len(jobs)} jobs, {len(todo)} to do, {a.jobs} workers", flush=True)
    t0, last, n, failed = time.time(), time.time(), 0, []
    with Pool(a.jobs) as p:
        for sid, st in p.imap_unordered(work, todo):
            n += 1
            if st.startswith("FAILED"):
                failed.append(sid)
                print(sid, st, flush=True)
            if time.time() - last > 300 or n == len(todo):
                last = time.time()
                el = last - t0
                print(f"{time.strftime('%H:%M:%S')} {n}/{len(todo)} done, {len(failed)} failed, {el / 60:.0f} min, eta {el / n * (len(todo) - n) / 60:.0f} min", flush=True)
    print("failed:", failed, flush=True)
    return 1 if failed else 0


def assemble():
    jobs = pd.read_csv(JOBS)
    jobs = jobs[[(SHARDS / f"{s}.npz").exists() for s in jobs["sample"]]].reset_index(drop=True)
    R = regions()
    spl = np.zeros((R["n"], len(jobs)), np.float32)
    uns = np.zeros_like(spl)
    for j, s in enumerate(jobs["sample"]):
        z = np.load(SHARDS / f"{s}.npz")
        spl[:, j], uns[:, j] = z["spl"], z["unspl"]
    prov = pd.read_csv(SHARDS / "provenance.tsv", sep="\t", header=None, names=["sample", "url", "size_bytes", "sha256", "read_len_used"]).drop_duplicates("sample", keep="last")
    for src in ("ccle", "gtex"):
        sel = (jobs.source == src).values
        if not sel.any():
            continue
        cols = jobs["sample"][sel].tolist()
        for name, m in (("spliced", spl), ("unspliced", uns)):
            pd.DataFrame(m[:, sel], index=R["genes"], columns=cols).rename_axis("gene_id").to_parquet(OUT / f"{src}_{name}.parquet")
    gr = pd.read_csv(OUT / "regions" / "gene_regions.csv")
    q = jobs.copy()
    q["depth_spliced"] = spl.sum(0)
    q["depth_unspliced"] = uns.sum(0)
    q["intronic_fraction"] = q.depth_unspliced / (q.depth_spliced + q.depth_unspliced)
    q.drop(columns=["url"]).merge(prov[["sample", "size_bytes", "sha256"]], on="sample").to_csv(OUT / "qc.csv", index=False)
    prov.to_csv(OUT / "bigwig_provenance.tsv", sep="\t", index=False)
    print("assembled", len(jobs), "samples;", len(gr), "genes")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "assemble"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--sources", default="ccle,gtex")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    sys.exit(run(a) if a.cmd == "run" else assemble())
