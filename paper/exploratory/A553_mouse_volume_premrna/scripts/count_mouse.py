"""A553 counts: spliced and unspliced coverage of the 14 clock genes in 12 mouse organs x 8 times (Zhang 2014, GSE54651 = SRP036186).

Regions as in A532 (bases of a gene's exons outside every other gene's exons; introns outside every exon and every other gene), built
here from GENCODE vM23; counts as in A548 (coverage sum / mean mapped length, remote region queries on recount3).
No clock statistic is computed here.

    python count_mouse.py regions | run
Environment: conda env sccc_bw. Outputs in $SCCC_DATA/recount3_a553: regions/, shards/, counts.csv (sample x gene x kind), samples.csv.
"""
import re
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A548_volume_premrna/scripts"), str(HERE.parents[2] / "A532_ccle_lead/scripts")]
import build_regions as B  # noqa: E402
import count_clock as C  # noqa: E402

OUT = C.D / "recount3_a553"
STUDY = "https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/base_sums/86/SRP036186"
C.OUT, C.REG = OUT, OUT / "regions"
C.CLOCK = ["Arntl", "Clock", "Npas2", "Per1", "Per2", "Per3", "Cry1", "Cry2", "Nr1d1", "Nr1d2", "Dbp", "Tef", "Ciart", "Rora"]


def regions():
    B.GTF = C.D / "gencode_vM23/gencode.vM23.annotation.gtf.gz"
    B.OUT, B.INV = OUT / "regions", HERE.parents[1] / "output/inventory"
    B.CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY", "chrM"]
    B.main()


def samples() -> pd.DataFrame:
    read = lambda name: pd.read_csv(OUT / f"metadata/sra.{name}.SRP036186.MD.gz", sep="\t", low_memory=False)  # noqa: E731
    t = read("sra").merge(read("recount_qc"), on="external_id", suffixes=("", "_qc"))
    organ, hour = zip(*(re.fullmatch(r"(\w+)_CT(\d+)", x).groups() for x in t.sample_title))
    return pd.DataFrame(dict(sample=t.external_id, organ=organ, ct=pd.to_numeric(pd.Series(hour)), read_len=t["star.average_mapped_length"],
                             auc_all=t["bc_auc.all_reads_all_bases"], auc_exonic=t["bc_auc.all_reads_annotated_bases"], intron_sum=t["intron_sum"],
                             url=[f"{STUDY}/{s[-2:]}/sra.base_sums.SRP036186_{s}.ALL.bw" for s in t.external_id]))


def run(procs=4):
    (OUT / "shards").mkdir(parents=True, exist_ok=True)
    j = samples()
    C.regions()
    with Pool(procs) as p:
        for n, state in enumerate(p.imap_unordered(C.one, j.to_dict("records")), 1):
            if state.startswith("FAILED") or n % 24 == 0:
                print(time.strftime("%H:%M:%S"), n, state, flush=True)
    counts = pd.concat({s: pd.read_csv(OUT / "shards" / f"{s}.csv") for s in j["sample"]}, names=["sample"]).reset_index("sample")
    counts.to_csv(OUT / "counts.csv", index=False)
    j.drop(columns="url").to_csv(OUT / "samples.csv", index=False)
    print("assembled", len(j), "samples")


if __name__ == "__main__":
    regions() if sys.argv[1] == "regions" else run()
