import sys
sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import bundle as B
S = B.GEO + "/series/{f}/{g}/suppl/{n}"
files = {"GSE213001": ["GSE213001_Entrez-IDs-Lung-IPF-GRCh38-p12-raw_counts.csv.gz"],
 "GSE134692": ["GSE134692_raw_counts.txt.gz", "GSE134692_gene_annotation.txt.gz", "GSE134692_design.txt.gz"],
 "GSE92592": ["GSE92592_gene.counts.txt.gz"], "GSE124685": ["GSE124685_FPKM_Matrix_84_samples.txt.gz"],
 "GSE184316": ["GSE184316_fHP_Txome_FPKM_RNAseq.csv.gz"], "GSE199949": ["GSE199949_raw.counts.txt.gz"],
 "GSE173355": ["GSE173355_PolyA_Counts.txt.gz", "GSE173355_RiboDeplete_Counts.txt.gz"],
 "GSE175457": ["GSE175457_geo_sysbio_rnaseq_data.txt.gz"], "GSE48149": ["GSE48149.xls.gz"]}
for g in sys.argv[1:]:
    for n in files[g]:
        f = B.fetch(f"ipf2_{g.lower()}", S.format(f=B.folder(g), g=g, n=n)); print(f, f.stat().st_size)
