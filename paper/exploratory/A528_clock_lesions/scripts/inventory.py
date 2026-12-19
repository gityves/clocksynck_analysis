"""A528 inventory (labels only, no expression): per TCGA project, prevalence of clock-component lesions (MC3 non-silent
mutations, GISTIC2 thresholded calls) among tumours with both data types. Output: output/inventory/{prevalence,per_gene}.csv"""
import gzip
from pathlib import Path
import pandas as pd

D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/tcga")
OUT = Path(__file__).resolve().parents[1] / "output" / "inventory"
CORE = ["ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "TEF", "CIART", "BHLHE40"]
EXTRA = ["ARNTL2", "RORA", "RORC", "NFIL3", "HLF", "BHLHE41", "CSNK1D", "CSNK1E", "FBXL3", "FBXL21", "TIMELESS"]
GENES = CORE + EXTRA
ACT, REP = ["ARNTL", "CLOCK", "NPAS2"], ["PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2"]
NONSIL = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "In_Frame_Del",
          "In_Frame_Ins", "Nonstop_Mutation", "Translation_Start_Site"}
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation"}

cols = ["Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"]
maf = pd.read_csv(D / "mc3" / "mc3.v0.2.8.PUBLIC.maf.gz", sep="\t", usecols=cols, comment="#", low_memory=False)
maf["s"] = maf.Tumor_Sample_Barcode.str[:15]
maf = maf[maf.s.str[13:15].astype(int) < 10]
seq = set(maf.s)
tmb = maf[maf.Variant_Classification.isin(NONSIL)].groupby("s").size()
mut = maf[maf.Hugo_Symbol.isin(GENES) & maf.Variant_Classification.isin(NONSIL)]
cn = pd.read_csv(D / "xena_gistic" / "Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz", sep="\t", index_col=0)
cn = cn.loc[cn.index.intersection(GENES)]
cn.columns = [c[:15] for c in cn.columns]
cn = cn.T.groupby(level=0).first()
proj = pd.read_csv(D / "cdr" / "proj.csv") if (D / "cdr" / "proj.csv").exists() else None
cdr = pd.read_excel(D / "cdr" / "TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR", usecols=["bcr_patient_barcode", "type"])
p2t = dict(zip(cdr.bcr_patient_barcode, cdr.type))
both = sorted(seq & set(cn.index))
rows, prow = [], []
for s in both:
    t = p2t.get(s[:12]);
    if t is None: continue
    m = mut[mut.s == s]
    c = cn.loc[s]
    rows.append(dict(sample=s, project=t, tmb=int(tmb.get(s, 0)),
                     mut_core=int(m.Hugo_Symbol.isin(CORE).any()), mut_trunc_core=int((m.Hugo_Symbol.isin(CORE) & m.Variant_Classification.isin(TRUNC)).any()),
                     deep_del_core=int((c[[g for g in CORE if g in c.index]] == -2).any()),
                     amp_core=int((c[[g for g in CORE if g in c.index]] == 2).any()),
                     shallow_loss_act=int((c[[g for g in ACT if g in c.index]] <= -1).sum()),
                     shallow_loss_rep=int((c[[g for g in REP if g in c.index]] <= -1).sum()),
                     n_loss_core=int((c[[g for g in CORE if g in c.index]] <= -1).sum())))
df = pd.DataFrame(rows)
df.to_parquet(OUT / "status.parquet")
g = df.groupby("project")
prev = pd.DataFrame({"n": g.size(), "median_tmb": g.tmb.median(),
                     "mut_core": g.mut_core.sum(), "mut_trunc_core": g.mut_trunc_core.sum(),
                     "deep_del_core": g.deep_del_core.sum(), "amp_core": g.amp_core.sum(),
                     "any_act_loss": g.shallow_loss_act.apply(lambda x: (x > 0).sum()),
                     "any_rep_loss": g.shallow_loss_rep.apply(lambda x: (x > 0).sum()),
                     "median_n_loss_core": g.n_loss_core.median()})
prev.to_csv(OUT / "prevalence.csv")
pg = []
for gname in GENES:
    mm = mut[mut.Hugo_Symbol == gname]
    for t, sub in df.groupby("project"):
        ss = set(sub["sample"])
        r = dict(gene=gname, project=t, n=len(ss), mut=int(mm.s.isin(ss).sum() and mm[mm.s.isin(ss)].s.nunique()))
        if gname in cn.columns.tolist() or gname in cn.T.index:
            pass
        if gname in cn.columns:
            v = cn.loc[list(ss), gname]
            r.update(deep_del=int((v == -2).sum()), shallow_loss=int((v == -1).sum()), gain=int((v == 1).sum()), amp=int((v == 2).sum()))
        pg.append(r)
pd.DataFrame(pg).to_csv(OUT / "per_gene.csv", index=False)
print(prev.to_string())
