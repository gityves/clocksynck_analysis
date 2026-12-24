"""Bundle: LGRC lung tissue, COPD / ILD / control, GSE47460 (re-bundled from disk; two Agilent platforms, batch = platform)."""
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
import bundle as B
from build_common import array_with_probe_map, record_local

n = "copd_ild_lung_gse47460"
src = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/gse47460")
for f in sorted(src.glob("*series_matrix.txt.gz")) + [src / "GPL14550.txt", src / "GPL6480.txt"]:
    shutil.copy(f, B.raw(n) / f.name)          # series_matrix() then finds them and does not download
    record_local(n, B.raw(n) / f.name, f"local:{f}")
d = B.series_matrix(n, "GSE47460")
parts, metas = [], []
for gpl, (m, x) in d.items():
    head = next(i for i, l in enumerate(open(src / f"{gpl}.txt", errors="replace")) if l.startswith("ID\t"))
    t = pd.read_csv(src / f"{gpl}.txt", sep="\t", skiprows=head, dtype=str, low_memory=False)
    s = t.drop_duplicates("ID").set_index("ID").GENE_SYMBOL.fillna("")
    parts.append(array_with_probe_map(n, gpl, x, s))
    metas.append(m.assign(batch=gpl))
m = pd.concat(metas)
common = parts[0].columns.intersection(parts[1].columns)
x = pd.concat([p[common] for p in parts])
num = lambda c: pd.to_numeric(m[c].str.extract(r"^(-?[\d.]+)")[0], errors="coerce") if c in m else np.nan
ds = m["disease state"]
m = m.assign(person=m.title.str.extract(r"^(LT\d+)")[0], tissue="lung", arm=np.where(ds == "Control", "control", "case"),
             condition=ds.replace({"Control": "control", "Interstitial lung disease": "ILD",
                                   "Chronic Obstructive Lung Disease": "COPD"}),
             severity=num("gold stage"), age=pd.to_numeric(m.age, errors="coerce"),
             sex=m.sex.str.extract(r"(Male|Female)")[0].str.lower(), smoking=m["smoker?"], ild_subtype=m.get("ild subtype"),
             fev1_pct_pre=num("%predicted fev1 (pre-bd)"), fvc_pct_pre=num("%predicted fvc (pre-bd)"), dlco_pct=num("%predicted dlco"),
             emphysema_pct=num("%emphysema (f-950)"))
B.save(n, x, m, acc="GSE47460", disease_class="lung_copd_ild", kind="log2",
       title="LGRC lung tissue: COPD, ILD and control",
       notes="Re-bundled from disk, no new download. Two Agilent platforms (batch = GPL14550 / GPL6480), different samples on each; only genes on both "
             "are kept. severity = GOLD stage where given (0 = at risk, includes controls and some ILD). See crosstab batch by arm in meta.csv.")
