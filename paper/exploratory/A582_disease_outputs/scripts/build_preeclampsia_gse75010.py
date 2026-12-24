"""Bundle: placenta, preeclampsia against non-preeclamptic pregnancies, GSE75010 (Affymetrix Gene ST)."""
import numpy as np
import pandas as pd
import bundle as B

n = "preeclampsia_placenta_gse75010"
(plat, (m, x)), = B.series_matrix(n, "GSE75010").items()
pe = m.diagnosis == "PE"
cls = m.source_name_ch1.str.extract(r"from (\S+) pregnancy")[0]          # PE/Cont - Ter/PreT - AGA/SGA
m = m.assign(person=m.description, tissue="placenta", arm=np.where(pe, "case", "control"),
             condition=cls, age=pd.to_numeric(m["maternal age"], errors="coerce"), sex=m["infant gender"].map({"F": "female", "M": "male"}),
             batch=np.nan, maternal_bmi=pd.to_numeric(m["maternal bmi"], errors="coerce"), hellp=m["hellp diagnosis"],
             iugr=m["iugr diagnosis"], ga_bin=m["ga (day)"], mode_of_delivery=m["mode of delivery"])
B.save(n, B.array_matrix(n, plat, x), m, acc="GSE75010", disease_class="pregnancy", kind="log2",
       title="Placenta: preeclampsia and normotensive pregnancies",
       notes="Placental tissue (side not stated in GEO); sex column = infant sex, age = maternal age. condition = PE/Cont x preterm (PreT) / term (Ter) x AGA / SGA / CH (CH presumably chorioamnionitis; label as in GEO) "
             "(gestational age and subtype mix differ between arms; see crosstab condition by arm); ga_bin is a binned gestational-age code. One sample per "
             "pregnancy. No batch in GEO.")
