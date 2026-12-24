import sys
sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import bundle as B, pandas as pd
for g in sys.argv[1:]:
    (m, x), = B.series_matrix(f"ipf2_{g.lower()}", g).values()
    print("==", g); print(m[["title","source_name_ch1"]+[c for c in m.columns if c in ("disease state","disease","subject","diagnosis","tissue type","source")]].to_string(max_colwidth=60) if len(m)<=50 else m[["title","disease state" if "disease state" in m else "disease"]].iloc[::4].to_string())
