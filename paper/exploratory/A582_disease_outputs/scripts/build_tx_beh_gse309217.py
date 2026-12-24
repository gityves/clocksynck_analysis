"""Bundle: skeletal muscle of postmenopausal women after 4 nights of habitual or restricted sleep, crossover (GSE309217; authors' counts)."""
import pandas as pd
import bundle as B

n, acc = "tx_beh_gse309217", "GSE309217"
(m, _), = B.series_matrix(n, acc).values()
f = B.fetch(n, f"{B.GEO}/series/GSE309nnn/{acc}/suppl/{acc}_Raw_counts.txt.gz")
x = pd.read_csv(f, sep="\t", index_col=0)
lib = m.description.str.replace("Library name: ", "")
x = x[lib.to_numpy()]
x.columns = m.index
x.index = B._symbols(x.index)
x = B._collapse(x.T.astype("float32"), "sum")
m["person"] = m.details
m["arm"], m["condition"], m["tissue"] = "case", "overweight/obesity (postmenopausal women)", "skeletal muscle"
m["timepoint"] = m["sleep treatment"].str.lower() + " night 4"
m["treatment"] = m["sleep treatment"].map({"Habitual": "habitual sleep", "Restricted": "sleep restriction (40% shorter, 4 nights)"})
m["sex"] = "F"
m["feeding"] = m["sleep treatment"]
B.save(n, x, m, acc=acc, disease_class="sleep", kind="counts",
       title="Skeletal muscle after 4 nights of habitual or restricted sleep (crossover)",
       notes="Authors' raw count table (no NCBI counts for this series); columns matched to samples through the 'Library name' in the GEO description. "
             "Crossover: each of 8 women has both conditions. Time of day of the biopsy and age are not in GEO. race and bmi classification kept as columns. No response/batch.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("both:", m.groupby("person").treatment.nunique().eq(2).sum())
