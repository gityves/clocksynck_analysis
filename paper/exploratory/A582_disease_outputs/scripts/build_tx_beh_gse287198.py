"""Bundle: subcutaneous adipose of women after 2 weeks of early or late time-restricted eating, crossover (GSE287198; authors' counts)."""
import pandas as pd
import bundle as B

n, acc = "tx_beh_gse287198", "GSE287198"
(m, _), = B.series_matrix(n, acc).values()
f = B.fetch(n, f"{B.GEO}/series/GSE287nnn/{acc}/suppl/{acc}_gene_count_matrix.csv.gz")
x = pd.read_csv(f, index_col=0)
x.index = B._symbols(x.index.str.split("|").str[1])
pid = m.title.str.extract(r"(CF\d+)_\w+_Visit(\d)")
col = ("CF-" + pid[0].str[2:] + "-V" + pid[1]).to_numpy()
x = x[col]
x.columns = m.index
x = B._collapse(x.T.astype("float32"), "sum")
m["person"] = pid[0]
m["arm"], m["condition"], m["tissue"] = "case", "overweight/obesity (women)", "subcutaneous adipose"
m["timepoint"] = "end of 2-week intervention (visit " + pid[1] + ")"
m["treatment"] = m.treatment.map({"eTRF": "early time-restricted eating (08:00-16:00)", "lTRF": "late time-restricted eating"})
m["feeding"] = m.treatment
m["sex"] = "F"
B.save(n, x, m, acc=acc, disease_class="behaviour", kind="counts",
       title="Subcutaneous adipose after 2 weeks of early or late time-restricted eating (crossover)",
       notes="Authors' gene count matrix (no NCBI counts); gene symbol taken from the 'ENSG|SYMBOL' row names. Randomised crossover (V2 and V4 are the two intervention ends, "
             "order differs by woman); no biopsy of the 4-week baseline is deposited, so there is no untreated baseline. Late window is not stated in the GEO text I read. "
             "Time of day of the biopsy and age are not in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("both:", m.groupby("person").treatment.nunique().eq(2).sum())
