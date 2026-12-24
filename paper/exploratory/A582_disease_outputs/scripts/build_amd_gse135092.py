"""Bundle: age-related macular degeneration, retina and RPE (macular / peripheral), GSE135092 (authors' per-sample counts)."""
import tarfile, gzip
import numpy as np
import pandas as pd
import bundle as B
from build_common import to_symbols

n = "amd_retina_rpe_gse135092"
(m, _), = B.series_matrix(n, "GSE135092").values()
tar = tarfile.open(B.fetch(n, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135092/suppl/GSE135092_RAW.tar"))
cols = {}
for mem in tar.getmembers():
    d = pd.read_csv(gzip.open(tar.extractfile(mem)), sep="\t", comment="#", index_col=0)
    cols[mem.name.split("_")[0]] = d["count"]
x = pd.DataFrame(cols).T.astype(np.float32)
x = to_symbols(x, n)
m = m.assign(person=m.samid, arm=np.where(m.amd_status == "Control", "control", "case"),
             condition=m.amd_status.replace({"Control": "control"}), age=pd.to_numeric(m.age, errors="coerce"),
             region=m.tissue.str.split(", ").str[1], tissue=m.tissue.str.split(", ").str[0])
B.save(n, x, m, acc="GSE135092", disease_class="eye", kind="counts",
       title="AMD and control donors: retina and RPE/choroid, macula and periphery",
       notes="Authors' per-sample read counts (no NCBI counts). GEO gives no donor id (samid is per sample): each sample has its own "
             "person id, so tissues of one donor cannot be matched; persons per arm are sample counts. tissue = Retina or RPE, "
             "region = Macula or non-Macula. No batch given; one study, one platform, arms processed together.")
