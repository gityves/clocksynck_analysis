"""Bundles: periodontitis gingival papillae, affected and unaffected sites of the same person (GSE16134, GSE10334; local series matrices)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

for acc, name, desc in (("GSE16134", "mouth_perio_gse16134", "120 patients"), ("GSE10334", "mouth_perio_gse10334", "90 patients")):
    P = f"/mnt/max8tb/data/CoPhaser_data/cancer_circadian/paired_lesion/{acc}/{acc}_series_matrix.txt.gz"
    C.use_local(name, [P])
    (m, x), = B.series_matrix(name, acc).values()
    ph = m["gingival tissue phenotype"]
    site = m.title.str.extract(r"(Unaffected|Affected) site")[0]
    m = m.assign(person="patient_" + m.title.str.extract(r"patient (\d+)")[0], tissue="gingival papilla", arm=np.where(ph.str.startswith("Healthy"), "control", "case"),
                 condition=np.where(ph.str.startswith("Healthy"), "healthy site", "periodontitis site"), site=site)
    B.save(name, B.array_matrix(name, m.platform_id.iloc[0], x), m, acc=acc, disease_class="oral", kind="log2",
           title=f"Periodontitis gingival tissue, affected and unaffected sites ({desc})",
           notes="Paired: several papillae per person (2-4), healthy/unaffected sites are control, diseased/affected sites case, same person id from titles. "
                 "Arm follows the authors' tissue phenotype; `site` column gives the title label (check it agrees). Same surgery, one array platform; no age/sex/batch in GEO. "
                 "Some persons contribute only one arm.")
