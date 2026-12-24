import sys
sys.path.insert(0, "/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A582_disease_outputs/scripts")
import pandas as pd
import bundle as B
pd.set_option("display.width", 250, "display.max_colwidth", 80, "display.max_rows", 400)
for g in sys.argv[1:]:
    n = f"ipf2_{g.lower()}"
    for gpl, (m, x) in B.series_matrix(n, g).items():
        print("=====", g, gpl, len(m), "probes", x.shape)
        cols = [c for c in m.columns if c not in ("status","submission_date","last_update_date","type","channel_count","organism_ch1","taxid_ch1","contact_name","contact_email","contact_institute","contact_address","contact_city","contact_zip/postal_code","contact_country","contact_phone","contact_department","contact_web_link","relation","supplementary_file","geo_accession","platform_id","data_row_count","molecule_ch1","label_ch1","label_protocol_ch1","hyb_protocol","scan_protocol","extract_protocol_ch1","growth_protocol_ch1","treatment_protocol_ch1","data_processing","description","library_selection","library_source","library_strategy","instrument_model") and not c.startswith("supplementary_file")]
        for c in cols:
            v = m[c]
            if v.nunique() <= 12: print(c, v.value_counts().to_dict())
            else: print(c, v.nunique(), "unique e.g.", list(v.iloc[:4]))
