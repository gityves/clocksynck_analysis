"""A537 covariate availability table from the inventory outputs (metadata only). Run after inventory.py."""
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve()
O = HERE.parents[1] / "output/inventory/"
OS = "paper/exploratory/A537_shared_state/output/inventory/"
EXPD = HERE.parents[2]
EX = "paper/exploratory/"
S = pd.read_csv(O / "set387_patients.csv"); F = pd.read_csv(O / "patient_flags.csv")
cs = S.groupby("source").cancer.first(); sn = S.groupby("source").size()


def per(d):
    c = {}
    for s, n in d.items():
        c[cs[s]] = c.get(cs[s], 0) + int(n)
    return ";".join(f"{k}:{v}" for k, v in sorted(c.items()) if v), sum(c.values())


def flag(col):
    f = F[F.column == col]
    return per({s: n for s, n in zip(f.source, f.patients_with_value) if n > 0})


def flagany(cols):
    return per({s: F[(F.source == s) & F.column.isin(cols)].patients_with_value.max() for s in set(F[F.column.isin(cols)].source)})


rows = []
def add(cov, block, source, method, pair, path):
    rows.append(dict(covariate=cov, block=block, source=source, method=method, n_patients_of_387=pair[1], per_cancer=pair[0], path=path))


allp = per(sn.to_dict())
cm = (S.cnv_n_called_malignant >= 50) & (S.cnv_n_called_normal >= 50)
add("copy number: stored per-cell call (cnv_score, clonality, cnv_call; scalar per cell, no per-gene or per-arm values)", "1 clonal genetics",
    "$SCCC_DATA/cnv/<study>.csv.gz and cnv_a149/<study>.csv.gz", "stored inferCNV-type calls (A149 / A388)",
    per(S.groupby("source").cnv_stored.sum().to_dict()), EX + "A401_cancer_timekeeping/output/a423/cache/split_<source>_patients.csv")
add("copy number: >= 50 called-malignant and >= 50 called-normal cells (called-normal vs malignant contrast possible)", "1 clonal genetics",
    "same", "stored calls", per(S[cm].groupby("source").size().to_dict()), EX + "A401_cancer_timekeeping/output/a423/cache/split_<source>_patients.csv")
add("copy number: A423 more- vs less-aberrant halves of cancer cells (pseudobulk of each); where no stored call, computed classic inferCNV vs the cohort's own non-epithelial cells (ranking only)",
    "1 clonal genetics", "cancer_common.cnv (smoothed expression along genome, window 101 genes)", "computed", allp,
    EX + "A401_cancer_timekeeping/output/a423/cache/split_<source>.parquet (tumour:epi_high / epi_low / epi_all genome-wide counts)")
add("copy number at clock-gene loci per patient (gene or arm)", "1 clonal genetics",
    "NOT stored; recomputable from genome-wide cancer-cell pseudobulk vs stroma baseline (expression-based, low resolution) or per cell from raw counts",
    "recomputable", allp, EX + "A486_cell_synchrony/output/cache/half_<source>.parquet")
add("somatic mutations", "1 clonal genetics", "none in any single-cell source; only cohort flags (MMR, KRAS, HBV / viral, HPV)", "absent",
    flagany(["mmr_status", "ras_status", "hbv_status", "viral_status", "hpv"]), OS + "patient_flags.csv")
add("programme scores: hypoxia (BUFFA), HALLMARK mTORC1 / MYC / Wnt, chr8q expression proxy, tumour-fibroblast TGFB", "2 programmes",
    "A495 cue_scores() on A441 cancer-cell pseudobulks; not cached", "computable", allp,
    EX + "A495_cancer_clock_cues/scripts/a495.py; A401_cancer_timekeeping/output/a441/cache/mal_<cancer>.parquet")
add("A498 broad patient-level axis (PC1 of non-clock expression)", "2 programmes", "a498.py; per-patient scores not cached (gene loadings only)", "computable", allp,
    EX + "A498_follower_genes/scripts/a498.py")
add("A526 tumour-private variation magnitude A (10 cancers)", "2 programmes", "a526.py private_magnitude(); only per-cancer medians stored", "computable, 10 cancers", ("10 cancers (A526 set, 244 patients)", 244),
    EX + "A513_cancer_classes/scripts/a526.py")
add("cell cycle / proliferation (G2M, S; CoPhaser cell-cycle phase)", "2 programmes",
    "not cached per patient or per cell (A444 B2 not assessable); G2M hallmark scoring code in A529; CoPhaser cell-cycle never run on these cohorts", "computable from pseudobulk only", allp,
    EX + "A529_cell_lines/scripts/a529.py")
add("EMT, interferon, stress / immediate-early scores", "2 programmes", "not computed; MSigDB hallmarks at $SCCC_DATA/msigdb_hallmark", "computable", allp, "$SCCC_DATA/msigdb_hallmark")
anch = pd.read_parquet(EXPD / "A401_cancer_timekeeping/output/a441/cache/anchors.parquet", columns=["donor", "compartment", "n_cells"])
a = anch[anch.donor.isin(S.donor) & (anch.compartment != "tumour:mural")]
x = S[S.donor.isin(a.donor)]
add("patient's stroma pseudobulk (fibroblast / endothelial anchors) for host state", "3 patient time", "A441 anchors.parquet (clock genes) and A486 stroma half units (fibroblast 260, endothelial 261, myeloid 291 patients with >= 50 cells per half)",
    "stored", (";".join(f"{k}:{v}" for k, v in x.groupby("cancer").size().items()), x.donor.nunique()),
    EX + "A401_cancer_timekeeping/output/a441/cache/anchors.parquet; A486_cell_synchrony/output/cache/half_<source>.parquet")
add("cohort (50 sources) and cohort x chemistry stratum", "4 technical", "A486 half_*.parquet stratum; donors.csv", "stored", allp, EX + "A486_cell_synchrony/output/cache")
add("cells per half, depth, median UMI", "4 technical", "A486 half_*.parquet", "stored", allp, OS + "set387_patients.csv")
add("chemistry (explicit obs column)", "4 technical", "geo h5ad obs", "partial", flag("chemistry"), OS + "patient_flags.csv")
add("treatment status (obs treatment == naive; unknown elsewhere; no treated patient)", "4 clinical", "geo h5ad obs", "partial", flag("treatment"), OS + "patient_flags.csv")
add("sex, age", "4 clinical", "geo h5ad obs, GSE164789 only (LUAD)", "one cohort", flag("sex"), OS + "patient_flags.csv")
add("stage / pathology / grade / Gleason / recurrence / MVI (cohort-specific, not harmonised)", "4 clinical",
    "GSE270680 stage; GSE193337 pathology; GSE181294 grade, gleason; GSE229253 recurrence; GSE242889 mvi", "sparse",
    flagany(["stage", "pathology", "grade", "gleason", "recurrence", "mvi"]), OS + "patient_flags.csv")
add("tumour site, primary vs metastasis, per patient", "4 clinical", "inventory_multisite/local_sources.csv site_class only for multi-site patients; OV (SPECTRUM) pools several sites per patient in A486; no per-patient flag",
    "mostly absent", ("multi-site patients only: 26 of 387 listed in local_sources", 26), EX + "A401_cancer_timekeeping/inventory_multisite/local_sources.csv")
add("sample type (tumour / border) and sample origin", "4 clinical", "geo h5ad obs", "partial", flag("sample_type"), OS + "patient_flags.csv")
add("sorting / processing (CD45 enrichment)", "4 technical", "geo h5ad obs sorting; GSE178341 processing_type", "partial", flag("sorting"), OS + "patient_flags.csv")
add("time of surgery / sampling, ischaemia or dissociation time", "4 clinical", "ABSENT from every stored obs / pseudobulk header (no time, date, hour, ischaemia, dissociation, surgery column); not extracted from GEO SOFT or papers", "absent", ("none", 0), "")
add("stage / treatment / sex / age for scBaseCount sources (ERP*, SRP*)", "4 clinical", "h5ad obs hold only SRX accession and cell_type; SRA sample metadata not downloaded", "absent",
    per({s: n for s, n in sn.items() if s.startswith(("ERP", "SRP"))}), "$SCCC_DATA/scbc_full")
add("cancer type (14 types); cancer-cell definition cnv_malignant vs marker_epithelial", "5 cancer type", "donors.csv; A486 build/patients.csv cancer_def", "stored",
    (";".join(f"{k}:{v}" for k, v in S.groupby("cancer").size().items()), 387), EX + "A486_cell_synchrony/output/build/patients.csv")
pd.DataFrame(rows).to_csv(O / "covariates_availability.csv", index=False)
print(pd.DataFrame(rows)[["covariate", "n_patients_of_387"]].to_string())
print(S.cancer_def.value_counts().to_dict())
