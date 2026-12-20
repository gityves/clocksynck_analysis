"""A531 stage 0 (labels only): dosage and lesion inventory of the A529 solid cell lines.  NO expression is read; no relation between copy
number / mutation and expression is computed.   Run with `python -I`.

Inputs : DepMap 24Q2 OmicsCNGene.csv (relative CN, 1 = neutral, not log-transformed), OmicsSomaticMutationsMatrixDamaging.csv,
         A529 units/models.csv, GENCODE v29 (hg38) gene coordinates, UCSC hg38 cytoBand (gencode_v29/cytoBand_hg38.txt.gz).
Rules  : CN values are floored at CN_FLOOR = 0.05 before log2 (homozygous deletions -> log2 = -4.32); NaN CN is skipped in means.
         activator dosage = mean log2 CN of ARNTL CLOCK NPAS2; repressor = PER1 PER2 PER3 CRY1 CRY2; genome-wide = all genes with CN.
         A gene is "lost" if damaging mutation > 0 (ARNTL only for the activator rule; the repressor rule uses CN only unless stated in the
         table `lesion_rules_variants`) or relative CN < 0.3.
"""
from pathlib import Path
import gzip
import re

import numpy as np
import pandas as pd

D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
DM, GC = D / "depmap_24q2", D / "gencode_v29"
HERE = Path(__file__).resolve()
OUT = HERE.parents[1] / "output" / "inventory"
OUT.mkdir(parents=True, exist_ok=True)
MODELS = HERE.parents[2] / "A529_cell_lines" / "output" / "units" / "models.csv"
SOLID = ["Lung", "CNS/Brain", "Skin", "Bowel", "Esophagus/Stomach", "Ovary/Fallopian Tube", "Breast", "Head and Neck", "Soft Tissue",
         "Pancreas", "Kidney", "Bone", "Biliary Tract", "Uterus", "Peripheral Nervous System", "Bladder/Urinary Tract", "Liver", "Pleura", "Cervix"]
ACT, REP = ["ARNTL", "CLOCK", "NPAS2"], ["PER1", "PER2", "PER3", "CRY1", "CRY2"]
CN_FLOOR, LOSS_CN = 0.05, 0.3
sym = lambda c: c.split(" (")[0]


def quant(x):
    return pd.Series({"n": x.notna().sum(), "mean": x.mean(), "sd": x.std(), "min": x.min(), "q05": x.quantile(.05), "q25": x.quantile(.25),
                      "median": x.median(), "q75": x.quantile(.75), "q95": x.quantile(.95), "max": x.max()})


def arm_table():
    """gene symbol -> chromosome, start, arm (p/q from the cytoBand containing the gene midpoint), GENCODE v29 / hg38."""
    bands = pd.read_csv(GC / "cytoBand_hg38.txt.gz", sep="\t", header=None, names=["chr", "s", "e", "name", "stain"])
    rows = []
    with gzip.open(GC / "gencode.v29.basic.annotation.gtf.gz", "rt") as f:
        for ln in f:
            if ln[0] == "#":
                continue
            p = ln.split("\t")
            if p[2] != "gene":
                continue
            rows.append((re.search(r'gene_name "([^"]+)"', p[8]).group(1), re.search(r'gene_type "([^"]+)"', p[8]).group(1), p[0], int(p[3]), int(p[4])))
    g = pd.DataFrame(rows, columns=["gene", "gene_type", "chr", "start", "end"]).drop_duplicates("gene")
    g["mid"] = (g.start + g.end) // 2
    arm = []
    for c, sub in g.groupby("chr"):
        b = bands[bands.chr == c].sort_values("s")
        idx = np.searchsorted(b.e.to_numpy(), sub.mid.to_numpy(), side="right").clip(0, len(b) - 1)
        arm.append(pd.Series(b.name.to_numpy()[idx], index=sub.index).str[0])
    g["arm"] = pd.concat(arm).reindex(g.index)
    g["chrarm"] = g.chr.str.replace("chr", "") + g.arm
    return g.set_index("gene")


def main():
    m = pd.read_csv(MODELS)
    solid = m[m.OncotreeLineage.isin(SOLID)].set_index("ModelID")
    cn = pd.read_csv(DM / "OmicsCNGene.csv", index_col=0)
    cn.columns = [sym(c) for c in cn.columns]
    cn = cn.loc[:, ~cn.columns.duplicated()]
    mut = pd.read_csv(DM / "OmicsSomaticMutationsMatrixDamaging.csv", index_col=0, usecols=lambda c: c == "" or sym(c) in set(ACT + REP + ["BMAL1"]) or c.startswith("Unnamed"))
    mut.columns = ["ARNTL" if sym(c) == "BMAL1" else sym(c) for c in mut.columns]   # the mutation matrix uses the alias BMAL1
    # genes without any damaging call in any model are absent from the matrix (ARNTL): no damaging mutation = 0 for models in the matrix
    for g in ACT + REP:
        if g not in mut.columns:
            print(f"{g}: no column in the damaging matrix ; counted as 0")
            mut[g] = 0.0
    clock = ACT + REP
    print("clock genes with CN:", {g: g in cn.columns for g in clock}, "| with mutation column:", {g: g in mut.columns for g in clock})

    has_cn = solid.index.isin(cn.index)
    print(f"A529 solid lines {len(solid)}; with CN {has_cn.sum()}; missing CN {(~has_cn).sum()}")
    S = solid[has_cn].copy()
    C = cn.loc[S.index]
    L = np.log2(C.clip(lower=CN_FLOOR))
    S["act_dosage"] = L[ACT].mean(axis=1)
    S["rep_dosage"] = L[REP].mean(axis=1)
    S["genome_dosage"] = L.mean(axis=1)
    S["n_genes_cn"] = C.notna().sum(axis=1)
    for g in clock:
        S["cn_" + g] = C[g]
        S["mut_" + g] = mut[g].reindex(S.index) if g in mut.columns else np.nan
    zero = (C[clock] == 0).sum()
    print("clock-gene CN == 0 among solid lines:", zero.to_dict(), "| CN < floor:", (C[clock] < CN_FLOOR).sum().to_dict())
    print("share of all CN entries == 0 (solid lines):", float((C.to_numpy() == 0).mean()))

    def lost(g, use_mut):
        l = (S["cn_" + g] < LOSS_CN)
        if use_mut:
            l = l | (S["mut_" + g] > 0)
        return l.fillna(False)

    # registered rule: ARNTL mutation OR CN < 0.3 (other genes: the registered rule names CN for the repressor pairs, "same rule" = mutation OR CN)
    S["act_loss"] = lost("ARNTL", True)
    S["act_loss_cn_only"] = lost("ARNTL", False)
    S["rep_loss"] = (lost("CRY1", True) & lost("CRY2", True)) | (lost("PER1", True) & lost("PER2", True))
    S["rep_loss_cn_only"] = (lost("CRY1", False) & lost("CRY2", False)) | (lost("PER1", False) & lost("PER2", False))
    S["both_loss"] = S.act_loss & S.rep_loss
    keep = ["CellLineName", "OncotreeLineage", "stratum", "act_dosage", "rep_dosage", "genome_dosage", "n_genes_cn", "act_loss", "rep_loss",
            "act_loss_cn_only", "rep_loss_cn_only", "both_loss"] + [c for c in S.columns if c.startswith(("cn_", "mut_"))]
    S[keep].to_csv(OUT / "line_exposures.csv")  # cell-line labels, public DepMap data (not controlled)

    d = pd.concat({k: quant(S[k]) for k in ["act_dosage", "rep_dosage", "genome_dosage"]}, axis=1).T
    d.to_csv(OUT / "dosage_distribution.csv")
    print(d.round(3).to_string())
    byl = S.groupby("OncotreeLineage").agg(n_lines=("act_dosage", "size"), act_mean=("act_dosage", "mean"), act_sd=("act_dosage", "std"),
                                           rep_mean=("rep_dosage", "mean"), rep_sd=("rep_dosage", "std"), genome_mean=("genome_dosage", "mean"),
                                           genome_sd=("genome_dosage", "std"), act_loss=("act_loss", "sum"), rep_loss=("rep_loss", "sum"),
                                           act_loss_cn_only=("act_loss_cn_only", "sum"), rep_loss_cn_only=("rep_loss_cn_only", "sum"),
                                           both_loss=("both_loss", "sum"))
    byl["n_missing_cn"] = solid[~has_cn].groupby("OncotreeLineage").size()
    byl = byl.fillna({"n_missing_cn": 0}).sort_values("n_lines", ascending=False)
    byl.to_csv(OUT / "dosage_lesions_by_lineage.csv")
    print(byl.round(3).to_string())
    tot = pd.Series({"n_solid": len(solid), "n_with_cn": int(has_cn.sum()), "n_missing_cn": int((~has_cn).sum()),
                     **{k: int(S[k].sum()) for k in ["act_loss", "rep_loss", "act_loss_cn_only", "rep_loss_cn_only", "both_loss"]},
                     "ARNTL_damaging_mut": int((S.mut_ARNTL > 0).sum()), "n_lines_not_in_mutation_matrix": int(S.mut_CLOCK.isna().sum())})
    tot.to_csv(OUT / "lesion_totals.csv", header=["value"])
    print(tot.to_string())
    cl = pd.DataFrame({g: {"cn_lt_0.3": int((S["cn_" + g] < LOSS_CN).sum()), "cn_eq_0": int((S["cn_" + g] == 0).sum()),
                           "damaging_mut": int((S["mut_" + g] > 0).sum()), "cn_median": S["cn_" + g].median(), "cn_q05": S["cn_" + g].quantile(.05),
                           "cn_q95": S["cn_" + g].quantile(.95)} for g in clock}).T
    cl.to_csv(OUT / "per_gene_lesions.csv")
    print(cl.to_string())

    # arm feasibility
    arms = arm_table()
    A = arms.reindex(clock)[["chr", "start", "end", "chrarm", "gene_type"]]
    cn_genes = pd.Index(cn.columns)
    nonclock = [g for g in cn_genes if g not in clock and g in arms.index]
    ar = arms.loc[nonclock]
    pc = ar[ar.gene_type == "protein_coding"]
    A["n_nonclock_genes_with_cn_on_arm"] = [int((ar.chrarm == a).sum()) for a in A.chrarm]
    A["n_nonclock_protein_coding_on_arm"] = [int((pc.chrarm == a).sum()) for a in A.chrarm]
    A["n_clock_genes_on_arm"] = [int((A.chrarm == a).sum()) for a in A.chrarm]
    A["set"] = ["activator" if g in ACT else "repressor" for g in A.index]
    A.index.name = "gene"
    A.to_csv(OUT / "arm_feasibility.csv")
    print(A.to_string())
    print("clock genes with CN but no arm annotation:", [g for g in clock if g in cn.columns and pd.isna(A.loc[g, "chrarm"])],
          "| CN genes without gencode symbol match:", int(sum(g not in arms.index for g in cn_genes)), "of", len(cn_genes))


if __name__ == "__main__":
    main()
