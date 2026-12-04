"""SOFTWARE CHECK of `clocksync.compass` (2026-12-03, user: "test a few examples to test the different configurations,
don't port all results yet"). One example per input configuration, on data the paper has already scored; nothing here
is a result or a re-reading of a registered hypothesis. Public data only; per-donor tables only for public cohorts.

    cells     h5ad, author annotations (GSE144735, colorectal tumour / normal mucosa), pattern to reading
    table     paper pseudobulk table with groups, companions and covariates (heart_dcm, DCM vs normal)
    tpm       bulk TPM matrix + sample sheet, paired tumour / normal, per-donor time vs recorded resection hour
              (GSE233242 breast)
    arrays    bulk Agilent log2 probes + sample sheet, paired layers (GSE205155 living skin, sampled 08-32 h)
    fpkm      bulk FPKM-derived table of 63 baboon tissues around the clock (pattern, gate, reading only)
    organs    GTEx v10 counts of 12 tissues (fast deaths; no time of death read), bulk-organ anchors, sex contrast with
              age matching (CHIRAL age / sex territory, already scored); aggregates only

    python examples.py <name> [--mode fast]
Outputs: ../output/<name>/ (compass `to_dir`) and ../output/<name>/check.txt (what the example verifies).
"""

import argparse
import gzip
import io
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
OUT = HERE.parent / "output"


def cells(mode):
    res = cs.compass(D / "geo/GSE144735/GSE144735.h5ad", "patient", ["sample_type", "author_cell_type"], tissue="gut",
                     gene_ids="symbol", sampling="hospital hours", mode=mode)
    return res, "cells path: h5ad read backed, counts layer and symbol column found, compartments sample_type:class"


def table(mode):
    from common.data import load
    pb, donors = load("heart_dcm")
    grp = [c for c in donors.columns if donors[c].astype(str).isin(["case", "control"]).any()][0]
    res = cs.compass(pb, donors=donors, groups=grp, levels=("control", "case"), tissue="heart",
                     controls=[k for k in pb.compartment.unique() if "lymph" in k or k.endswith(":T")][:1] or None,
                     covariates=[c for c in ("age", "sex") if c in donors.columns] or None, mode=mode)
    return res, f"pseudobulk table + donor table: groups column {grp!r}, companions and covariate matching"


def tpm(mode):
    t = pd.read_csv(PAPER / "common/datasets/breast_timed_gse233242/resection_times.csv")
    t = t[t.note.fillna("") == ""]
    x = pd.read_csv(D / "validation/GSE233242/GSE233242_Processed_file_tpm.csv.gz").drop_duplicates("gene_name")
    x = x.set_index("gene_name")
    key = pd.concat([pd.DataFrame(dict(patient=t.patient_id.to_numpy(), compartment=c), index=t[f"tpm_column_{c}"])
                     for c in ("normal", "tumour")])
    lengths = x.transcriptLen
    res = cs.compass(x[key.index], "patient", "compartment", samples=key, values="tpm", lengths=lengths,
                     pairs={"tumour": "normal"}, per_donor=True, sampling="hospital hours", mode=mode)
    truth = t.set_index("patient_id").resection_h
    ph = res.donors.phase_h.reindex(truth.index).dropna()
    a = np.angle(np.exp(1j * (ph.to_numpy() - truth[ph.index].to_numpy()) * 2 * np.pi / 24))
    a -= np.angle(np.mean(np.exp(1j * a)))
    err = np.median(np.abs(np.angle(np.exp(1j * a)))) * 24 / (2 * np.pi)
    from scipy.stats import spearmanr
    rho = spearmanr(ph.to_numpy(), truth[ph.index].to_numpy()).correlation
    return res, (f"TPM with transcript lengths; per-donor phase against recorded resection hour: Spearman {rho:.3f}, "
                 f"median |error| {err:.2f} h (A200 / V25.5 arc order: Spearman 0.558, median error 1.12 h)")


def arrays(mode):
    geo = D / "skin_paired/GSE205155"
    meta = {}
    with gzip.open(geo / "GSE205155_series_matrix.txt.gz", "rt") as fh:
        for line in fh:
            if line.startswith(("!Sample_title", "!Sample_geo_accession")):
                p = line.rstrip("\n").split("\t")
                meta[p[0]] = [v.strip('"') for v in p[1:]]
    s = pd.DataFrame(dict(gsm=meta["!Sample_geo_accession"], title=meta["!Sample_title"]))
    parts = s.title.str.extract(r"^(epidermis|dermis)_(\d+)h_subject(\d+)$")
    s["layer"], s["subject"] = parts[0], "P" + parts[2]
    s["unit"] = s.subject + "_" + parts[1].str.zfill(2) + "h"
    m = pd.read_csv(geo / "GSE205155_series_matrix.txt.gz", sep="\t", comment="!", index_col=0)
    lines = [ln for ln in open(geo / "GPL14550_table.txt") if ln[0] not in "#^!"]
    g = pd.read_csv(io.StringIO("".join(lines)), sep="\t", low_memory=False, usecols=["ID", "GENE_SYMBOL"])
    sym = g.set_index("ID").GENE_SYMBOL.reindex(m.index)
    m = m[sym.notna().to_numpy()]
    m.index = sym.dropna().to_numpy()
    res = cs.compass(m[s.gsm], "unit", "layer", samples=s.set_index("gsm"), values="log2", stratum="subject",
                     pairs={"dermis": "epidermis"}, sampling="around the clock", mode=mode)
    return res, ("Agilent log2 probes averaged per symbol, pseudo-counts for the host model, log values for the paired "
                 "layers; paper: untimed dermis minus epidermis -1.58 h (A37 / ledger 1.4)")


def fpkm(mode):
    from common.data import load
    pb, donors = load("baboon")
    res = cs.compass(pb, anchors=None, sampling="around the clock", mode=mode)
    return res, "baboon FPKM-derived approximate counts (builder), free host, around the clock"


def organs(mode):
    from common.gtex import load as gtex_load
    tissues = ["Lung", "Liver", "Heart - Left Ventricle", "Skin - Sun Exposed (Lower leg)", "Adipose - Subcutaneous",
               "Artery - Tibial", "Muscle - Skeletal", "Thyroid", "Esophagus - Mucosa", "Colon - Transverse",
               "Brain - Cortex", "Pituitary"]
    pb, donors = gtex_load(tissues=tissues, require_tod=False, genes="all")
    donors = donors[["male", "age"]]  # nothing controlled reaches compass
    res = cs.compass(pb, donors=donors, groups="male", covariates=["age"], sampling="around the clock", mode=mode,
                     n_jobs=4)
    return res, "bulk organs: peripheral-organ host, brain and pituitary read on it; sex contrast, age matched"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name", choices=["cells", "table", "tpm", "arrays", "fpkm", "organs"])
    ap.add_argument("--mode", default="fast")
    a = ap.parse_args()
    limit_threads()
    warnings.simplefilter("ignore")
    t0 = time.time()
    res, check = globals()[a.name](a.mode)
    out = res.to_dir(OUT / a.name)
    if a.name in ("tpm",):  # per-donor phases of a public cohort only
        pass
    elif res.donors is not None:
        (out / "donors.csv").unlink(missing_ok=True)
    (out / "check.txt").write_text(f"{check}\nruntime {time.time() - t0:.0f} s, mode {a.mode}\n")
    print(res.summary())
    print("\n" + check, f"\n{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
