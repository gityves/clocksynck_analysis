"""Bundle: skeletal muscle every 4 h over a day after 5 days of time-restricted vs unrestricted feeding, 11 men, crossover (GSE129843)."""
import numpy as np
import pandas as pd
import bundle as B

n, acc = "tx_beh_gse129843", "GSE129843"
(m, _), = B.series_matrix(n, acc).values()
m["person"] = "P" + m.title.str.extract(r"Participant: (\d+)")[0]
hh = m["time point"].str.split(":").str[0].astype(int)
m["clock_time"] = hh.astype(float)                       # hour of day of the biopsy
m["arm"], m["condition"], m["tissue"] = "case", "overweight/obesity", "skeletal muscle"
trf = m["sample type"].eq("Time restricted feeding")
m["treatment"] = np.where(trf, "time-restricted feeding 8 h (10:00-18:00)", "unrestricted feeding 15 h (07:00-22:00)")
m["feeding"] = np.where(trf, "TRF", "URF")
m["timepoint"] = m.feeding + " day 5 " + hh.astype(str).str.zfill(2) + ":00"
B.save(n, B.ncbi_counts(n, acc), m, acc=acc, disease_class="behaviour", kind="counts",
       title="Skeletal muscle over 24 h after 5 days of time-restricted or unrestricted feeding (crossover)",
       notes="Crossover: the same 11 men eat in both conditions (column feeding = TRF/URF; GEO design: unrestricted window 07:00-22:00 with meals at 07, 14, 21 h; restricted window 10:00-18:00 with meals at 10, 13, 17 h; vastus lateralis biopsies on day 5, every 4 h). Each condition has biopsies at 03, 07, 11, 15, 19, 23 h "
             "(clock_time = hour, local), up to 6 per condition and man (125 of 132 present). arm = case for both (no control group); timepoint = 'TRF|URF day 5 HH:00'. "
             "No age, sex, BMI, batch or response in GEO.")
m = pd.read_csv(B.ROOT / n / "meta.csv")
print("persons with both feedings:", (m.groupby("person").feeding.nunique() == 2).sum(), m.groupby(["person", "feeding"]).size().describe()[["min", "max"]].tolist())
