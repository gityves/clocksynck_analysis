"""Bundle: lung explants and biopsies, IPF / chronic hypersensitivity pneumonitis / control, GSE150910 (authors' gene counts)."""
import numpy as np
import pandas as pd
import bundle as B

n = "ild_lung_gse150910"
(plat, (m, _)), = B.series_matrix(n, "GSE150910").items()
f = B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE150nnn/GSE150910/suppl/GSE150910_gene-level_count_file.csv.gz")
x = pd.read_csv(f).set_index("symbol")
x.index = B._symbols(x.index)
x = B._collapse(x.T.astype(np.float32), "sum")
ctl = m.diagnosis == "control"
m = m.assign(person=m.title, tissue="lung", arm=np.where(ctl, "control", "case"),
             condition=m.diagnosis.replace({"control": "control", "ipf": "IPF", "chp": "chronic HP"}),
             age=pd.to_numeric(m.age, errors="coerce"), sex=m.sex.replace({"unknown": np.nan}),
             batch=m.batch + "/" + m.institution, smoking=m.ever_smoked.replace({"NA": np.nan}), sample_type=m["sample type"])
B.save(n, x, m.set_index("title", drop=False).rename_axis(None),
       acc="GSE150910", disease_class="lung_fibrosis", kind="counts",
       title="IPF, chronic hypersensitivity pneumonitis and control lungs",
       notes="Authors' gene-level counts (no NCBI counts; PER1 and NR1D1 absent from the matrix). No severity grade. batch = sequencing date / "
             "institution; sample_type = biopsy or explant. Arms differ in institution: controls LTRC 57, PT 37, UCSF 9; cases LTRC 92, UCSF 70, "
             "NJH 8, PT 13, VU 2 (PT is control-heavy). Sample type is mixed in both arms (controls 63 explant / 40 biopsy). One lung sample per person.")
