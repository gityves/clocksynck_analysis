"""A532 inventory: which recount3 runs / samples are processed (metadata only, no expression).

CCLE: recount3 SRP186687 runs whose experiment title "RNAseq of <CCLEName>" matches Model.csv CCLEName of an A529 line in a solid lineage
(SOLID of a529.py) or in Fibroblast. GTEx: project SKIN, SMTSD "Skin - Not Sun Exposed (Suprapubic)" and SMAFRZE == "RNASEQ"
(the recount3 GTEx guide's marker of samples in the GTEx analysis freeze; EXCLUDE samples failed GTEx QC).
Divisor (read length): recount_qc star.average_mapped_length (recount3's own rule in compute_read_counts; STAR reports a pair as one
read, so this is the summed mate length and the counts are fragments); the single-mate length is stored as well (mate_len).
Writes inventory/jobs.csv (+ the recount3 metadata copies under $SCCC_DATA/recount3_a532/metadata).
"""
import os
import re
from pathlib import Path

import pandas as pd

D = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
ROOT = Path(__file__).resolve().parents[3].parent
INV = Path(__file__).resolve().parents[1] / "output" / "inventory"
MD = D / "recount3_a532" / "metadata"
SOLID = ["Lung", "CNS/Brain", "Skin", "Bowel", "Esophagus/Stomach", "Ovary/Fallopian Tube", "Breast", "Head and Neck", "Soft Tissue",
         "Pancreas", "Kidney", "Bone", "Biliary Tract", "Uterus", "Peripheral Nervous System", "Bladder/Urinary Tract", "Liver", "Pleura", "Cervix"]
BASE = "https://duffel.rail.bio/recount3/human/data_sources"


def mate_len(read_info):
    v = [float(x) for x in re.findall(r"average:([0-9.]+)", str(read_info))]
    return sum(v) / len(v) if v else float("nan")


def main():
    INV.mkdir(parents=True, exist_ok=True)
    # CCLE
    md = pd.read_csv(MD / "sra.sra.SRP186687.MD.gz", sep="\t")
    qc = pd.read_csv(MD / "sra.recount_qc.SRP186687.MD.gz", sep="\t")
    md["ccle_name"] = md.experiment_title.str.replace("RNAseq of ", "", regex=False)
    a = pd.read_csv(ROOT / "paper/exploratory/A529_cell_lines/output/units/models.csv")
    a = a[a.OncotreeLineage.isin(SOLID + ["Fibroblast"])]
    mod = pd.read_csv(D / "depmap_24q2" / "Model.csv", usecols=["ModelID", "CCLEName"]).dropna()
    a = a.merge(mod, on="ModelID", how="left")
    x = md.merge(a[["ModelID", "CellLineName", "OncotreeLineage", "CCLEName"]], left_on="ccle_name", right_on="CCLEName", how="inner")
    x = x.merge(qc[["external_id", "star.average_mapped_length", "star.average_input_read_length", "bc_auc.all_reads_all_bases"]], on="external_id")
    x["mate_len"] = x.read_info.map(mate_len)
    x["url"] = [f"{BASE}/sra/base_sums/87/SRP186687/{r[-2:]}/sra.base_sums.SRP186687_{r}.ALL.bw" for r in x.external_id]
    ccle = pd.DataFrame({"sample": x.external_id, "source": "ccle", "group": x.OncotreeLineage, "label": x.ModelID,
                         "read_len": x["star.average_mapped_length"], "mate_len": x.mate_len, "auc": x["bc_auc.all_reads_all_bases"], "url": x.url})
    print("A529 solid+Fibroblast lines:", len(a), "; matched runs:", len(ccle), "; distinct lines:", x.ModelID.nunique(),
          "; lines with >1 run:", int((x.groupby("ModelID").size() > 1).sum()))
    a[~a.ModelID.isin(x.ModelID)][["ModelID", "CellLineName", "OncotreeLineage", "CCLEName"]].to_csv(INV / "ccle_lines_without_run.csv", index=False)
    # GTEx skin
    g = pd.read_csv(MD / "gtex.gtex.SKIN.MD.gz", sep="\t", low_memory=False)
    gq = pd.read_csv(MD / "gtex.recount_qc.SKIN.MD.gz", sep="\t")
    g = g[g.SMTSD.eq("Skin - Not Sun Exposed (Suprapubic)")]
    print("GTEx SKIN not sun-exposed:", len(g), g.SMAFRZE.value_counts().to_dict())
    g = g[g.SMAFRZE.eq("RNASEQ")].merge(gq, on="external_id")
    gt = pd.DataFrame({"sample": g.external_id, "source": "gtex", "group": "SkinNotSunExposed", "label": g.SAMPID,
                       "read_len": g["star.average_mapped_length"], "mate_len": g["star.average_input_read_length"] / 2,
                       "auc": g["bc_auc.all_reads_all_bases"],
                       "url": [f"{BASE}/gtex/base_sums/IN/SKIN/{s[-4:-2].upper()}/gtex.base_sums.SKIN_{s}.ALL.bw" for s in g.external_id]})
    pd.concat([ccle, gt]).to_csv(INV / "jobs.csv", index=False)
    print("jobs:", len(ccle), "ccle +", len(gt), "gtex")


if __name__ == "__main__":
    main()
