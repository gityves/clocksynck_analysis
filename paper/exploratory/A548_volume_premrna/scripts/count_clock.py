"""A548 counts: spliced and unspliced coverage of the 14 clock genes in GTEx v8 samples, by remote region queries on recount3.

Regions are A532's (`recount3_a532/regions`: spliced = exon union minus bases shared with another gene; unspliced = direct
introns, outside every gene's exons and every other gene's body). Only those bytes of each public bigWig are read (no
download is kept); counts = coverage sum / mean mapped length, as in A532, whose stored skin counts this reproduces exactly.
Samples: recount3 GTEx, SMAFRZE "RNASEQ", the tissues of TISSUES, Hardy 1-2 (fast) or 0 (ventilated).
No clock statistic is computed here.

    python count_clock.py jobs                       # jobs.parquet from the recount3 metadata
    python count_clock.py run --hardy fast --procs 6
    python count_clock.py assemble                   # clock_counts.parquet (sample x gene x kind), samples.parquet
Environment: conda env sccc_bw (pyBigWig with remote access). Outputs in $SCCC_DATA/recount3_a548 (sample-level: not in git).
"""
import argparse
import glob
import os
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

D = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
OUT, REG = D / "recount3_a548", D / "recount3_a532/regions"
BASE = "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/gtex/base_sums"  # duffel.rail.bio redirects here
CLOCK = ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "TEF", "CIART", "RORA"]
TISSUES = ["Adipose - Subcutaneous", "Adipose - Visceral (Omentum)", "Adrenal Gland", "Artery - Aorta", "Artery - Coronary",
           "Artery - Tibial", "Breast - Mammary Tissue", "Colon - Sigmoid", "Colon - Transverse",
           "Esophagus - Gastroesophageal Junction", "Esophagus - Mucosa", "Esophagus - Muscularis", "Heart - Atrial Appendage",
           "Heart - Left Ventricle", "Liver", "Lung", "Muscle - Skeletal", "Nerve - Tibial", "Pituitary", "Prostate",
           "Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)", "Thyroid"]
_R = {}


def jobs():
    t = []
    for f in sorted(glob.glob(str(OUT / "metadata/gtex.gtex.*.MD.gz"))):
        p = f.split(".")[-3]
        g = pd.read_csv(f, sep="\t", low_memory=False)
        q = pd.read_csv(f.replace("gtex.gtex.", "gtex.recount_qc."), sep="\t", low_memory=False)
        g = g[g.SMAFRZE.eq("RNASEQ") & g.SMTSD.isin(TISSUES)].merge(q, on="external_id", suffixes=("", "_qc"))
        g["url"] = [f"{BASE}/{p[-2:]}/{p}/{s[-4:-2].upper()}/gtex.base_sums.{p}_{s}.ALL.bw" for s in g.external_id]
        t.append(g)
    t = pd.concat(t, ignore_index=True)
    j = pd.DataFrame(dict(sample=t.external_id, subject=t.SUBJID, tissue=t.SMTSD, hardy=t.DTHHRDY, rin=t.SMRIN,
                          ischaemic_min=t.SMTSISCH, read_len=t["star.average_mapped_length"],
                          auc_all=t["bc_auc.all_reads_all_bases"], auc_exonic=t["bc_auc.all_reads_annotated_bases"],
                          intron_sum=t["intron_sum"], url=t.url))
    j.to_parquet(OUT / "jobs.parquet")
    print(len(j), "samples;", j.groupby("hardy", dropna=False).size().to_dict())


def regions():
    if not _R:
        gr = pd.read_csv(REG / "gene_regions.csv")
        ids = gr[gr.gene_name.isin(CLOCK)].set_index("gene_id").gene_name
        reg = pd.read_parquet(REG / "regions.parquet")
        reg = reg[reg.gene_id.isin(ids.index)]
        for g, q in reg.groupby("gene_id"):
            _R[ids[g]] = (q.chrom.iloc[0], int(q.start0.min()), int(q.end0.max()),
                          {str(k): (x.start0.to_numpy(), x.end0.to_numpy()) for k, x in q.groupby("kind", observed=True)})
        assert set(_R) == set(CLOCK)
    return _R


def one(job, tries=4):
    f = OUT / "shards" / f"{job['sample']}.csv"
    if f.exists():
        return "skip"
    for t in range(tries):
        try:
            bw, rows = pyBigWig.open(job["url"]), []
            for gene, (chrom, a, b, kinds) in regions().items():
                v = np.nan_to_num(bw.values(chrom, a, b, numpy=True))
                cum = np.concatenate([[0.0], np.cumsum(v, dtype=np.float64)])
                rows += [(gene, k, (cum[e - a] - cum[s - a]).sum() / job["read_len"]) for k, (s, e) in kinds.items()]
            bw.close()
            tmp = f.with_suffix(".tmp")
            pd.DataFrame(rows, columns=["gene", "kind", "count"]).to_csv(tmp, index=False)
            os.replace(tmp, f)
            return "ok"
        except Exception as e:  # noqa: BLE001  (network errors: retry, then report)
            err = f"{type(e).__name__}: {e}"
            time.sleep(5 * (t + 1))
    return f"FAILED {job['sample']} {err}"


def run(hardy, procs, subjects=None, tissues=None):
    (OUT / "shards").mkdir(exist_ok=True)
    j = pd.read_parquet(OUT / "jobs.parquet")
    j = j[j.hardy.isin(dict(fast=[1, 2], vent=[0])[hardy])]
    if subjects:
        j = j[j.subject.isin(Path(subjects).read_text().split())]
    if tissues:
        j = j[j.tissue.isin(tissues)]
    todo = [r for r in j.to_dict("records") if not (OUT / "shards" / f"{r['sample']}.csv").exists()]
    print(f"{hardy}: {len(j)} samples, {len(todo)} to do, {procs} processes", flush=True)
    regions()
    t0 = last = time.time()
    failed = 0
    with Pool(procs) as p:
        for n, st in enumerate(p.imap_unordered(one, todo), 1):
            if st.startswith("FAILED"):
                failed += 1
                print(st, flush=True)
            if time.time() - last > 300 or n == len(todo):
                last = time.time()
                print(f"{time.strftime('%H:%M:%S')} {n}/{len(todo)}, {failed} failed, eta "
                      f"{(last - t0) / n * (len(todo) - n) / 60:.0f} min", flush=True)
    return failed


def assemble():
    j = pd.read_parquet(OUT / "jobs.parquet").set_index("sample")
    have = [s for s in j.index if (OUT / "shards" / f"{s}.csv").exists()]
    c = pd.concat({s: pd.read_csv(OUT / "shards" / f"{s}.csv") for s in have}, names=["sample"]).reset_index("sample")
    c.pivot_table(index="sample", columns=["kind", "gene"], values="count").to_parquet(OUT / "clock_counts.parquet")
    j.loc[have].drop(columns="url").to_parquet(OUT / "samples.parquet")
    print("assembled", len(have), "samples")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["jobs", "run", "assemble"])
    ap.add_argument("--hardy", choices=["fast", "vent"], default="fast")
    ap.add_argument("--procs", type=int, default=6)
    ap.add_argument("--subjects", help="file with the donors to count (A552)")
    ap.add_argument("--tissues", nargs="*", help="only these tissues (A552)")
    a = ap.parse_args()
    if a.cmd == "run":
        raise SystemExit(1 if run(a.hardy, a.procs, a.subjects, a.tissues) else 0)
    jobs() if a.cmd == "jobs" else assemble()
