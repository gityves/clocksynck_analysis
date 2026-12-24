"""Bundle: abdominal aortic aneurysm, adventitia and media, thrombus-covered and -free sites, with donor aortas (GSE232911; Affymetrix HTA 2.0)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "aorta_aaa_gse232911"
(m, x), = B.series_matrix(n, "GSE232911").values()
aaa = m["disease state"] == "Abdominal aortic aneurysm"
pid = m.title.str.extract(r"^\d+_(\w+?)_")[0]
m = m.assign(person=pid, tissue=m.tunica.str.lower() + " (" + m.thrombus.str.lower() + ")", arm=np.where(aaa, "case", "control"),
             condition=np.where(aaa, "abdominal aortic aneurysm", "donor abdominal aorta"), tunica=m.tunica, thrombus=m.thrombus)
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE232911", disease_class="vascular", kind="log2",
       title="Abdominal aortic aneurysm tunica-specific transcriptome: adventitia and media, 26 donor aortas",
       notes="Paired: adventitia and media of the same aorta (person id = second field of title: 3Axxx for patients, CTRLnn for donors); patients with 4 samples contribute "
             "thrombus-covered and thrombus-free sites (tissue label = tunica + thrombus status). Controls are donor aortas (different collection from open-repair patients). "
             "Affymetrix HTA 2.0 transcript-cluster probes mapped through gene_assignment. No age/sex/batch in GEO.")
