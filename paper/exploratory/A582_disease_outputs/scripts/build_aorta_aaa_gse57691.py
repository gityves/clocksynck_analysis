"""Bundle: abdominal aortic aneurysm wall (small, large), occlusive disease and brain-dead donor aorta (GSE57691; Illumina HT-12)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "aorta_aaa_gse57691"
(m, x), = B.series_matrix(n, "GSE57691").values()
st = m["disease state"]
m = m.assign(person=m.title, tissue="aortic wall (full thickness)", arm=np.where(st == "control", "control", np.where(st.isin(["small AAA", "large AAA"]), "case", None)),
             condition=st.map({"control": "donor aorta", "small AAA": "small AAA", "large AAA": "large AAA", "AOD": "aortic occlusive disease"}),
             severity=st.map({"control": 0, "small AAA": 1, "large AAA": 2}))
B.save(n, B.array_matrix(n, m.platform_id.iloc[0], x), m, acc="GSE57691", disease_class="vascular", kind="log2",
       title="AAA (small 20, large 29), aortic occlusive disease (9), donor aortas (10)",
       notes="Only 10 donor controls (brain-dead organ donors, different collection from open-surgery patients), so read AAA by severity (control 0, small 1, large 2); occlusive "
             "disease (9) has arm NaN and serves as a disease comparator. One sample per person (running ids); no age/sex/batch in GEO.")
