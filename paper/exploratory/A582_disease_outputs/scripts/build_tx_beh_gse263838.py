"""Bundle: vastus lateralis of young women on day 3 and 9 of sleep restriction or control sleep, with resistance exercise (GSE263838; authors' counts)."""
import pandas as pd
import bundle as B

n, acc = "tx_beh_gse263838", "GSE263838"
(m, _), = B.series_matrix(n, acc).values()
f = B.fetch(n, f"{B.GEO}/series/GSE263nnn/{acc}/suppl/{acc}_GeneCounts_RAW_DATA.csv.gz")
x = pd.read_csv(f, index_col=1).drop(columns="ENSEMBL")
x = x[m.title.to_numpy()]
x.columns = m.index
x.index = B._symbols(x.index)
x = B._collapse(x.T.astype("float32"), "sum")
m["person"] = m.title.str[:4]
m["arm"], m["condition"], m["tissue"] = "case", "healthy young women (sleep restriction trial)", "skeletal muscle (vastus lateralis)"
m["timepoint"] = m.treatment.str.lower() + " day " + m["day of_collection"]
m["treatment"] = m.treatment.map({"SLEEP": "sleep restriction (9 nights) + resistance exercise", "CON": "control sleep + resistance exercise"})
m["feeding"] = m.treatment
m["age"] = pd.to_numeric(m["age of_donor"], errors="coerce")
m["sex"] = "F"
B.save(n, x, m, acc=acc, disease_class="sleep", kind="counts",
       title="Vastus lateralis on days 3 and 9 of sleep restriction or control sleep with resistance exercise (crossover)",
       notes="Authors' raw count table (no NCBI counts). Person = first four letters of the sample title (GEO codes). 10 women with both conditions (two lack one sample). "
             "Biopsies relate to a repeated exercise protocol, so exercise timing is a confounder; time of day of the biopsy is not in GEO. Age differs by a year between the two "
             "conditions for 2 women (as in GEO). No response/batch/severity.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("persons:", m.person.nunique(), "both:", m.groupby("person").treatment.nunique().eq(2).sum())
