"""A475 Part 2 row 6.1: del Valle fetal adrenals (one compartment per fetus) through `cs.compass`: pattern only.

    python p1_fetal.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_arrays import PAPER, OUT, run, limit_threads  # noqa: E402

SRC = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/sccc_mapping/delvalle2023_fetal_adrenal")


def main():
    sheet = pd.read_csv(PAPER / "exploratory/A328_fetal_running_loop/output/prep/dv_sheet.csv").set_index("run")
    c = pd.read_csv(SRC / "counts_exon.tsv.gz", sep="\t", index_col=1).drop(columns="gene_id")
    c = c.groupby(level=0).sum()
    x = c[sheet.index].T
    sheet = sheet.assign(stratum=sheet.stage.astype(int).astype(str))
    donors = sheet.drop_duplicates("donor").set_index("donor")[["stage", "sex", "stratum"]]
    return run("fetal_adrenal", x, samples=sheet[["donor", "compartment", "depth", "stratum"]], donor="donor",
               compartment="compartment", donors=donors, adjust=["stage", "sex"], stratum="stratum", anchors=None,
               sampling="around the clock")


if __name__ == "__main__":
    limit_threads(1)
    OUT.mkdir(exist_ok=True)
    main()
