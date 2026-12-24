"""Bundle: ERCB kidney biopsies, glomeruli and tubulointerstitium (GSE104948 + GSE104954), several diseases, living donors / tumour-nephrectomy controls."""
import numpy as np, pandas as pd
import bundle as B
import build_common  # noqa: F401  (Entrez-id platforms)

n = "kidney_ercb_gse104948_54"
parts = []
for acc, tissue in (("GSE104948", "glomerulus"), ("GSE104954", "tubulointerstitium")):
    for gpl, (m, x) in B.series_matrix(n, acc).items():
        e = B.array_matrix(n, gpl, x)
        m = m.copy(); m["tissue"] = tissue; m["platform"] = gpl; m["acc"] = acc
        parts.append((m, e))
genes = sorted(set.intersection(*[set(e.columns) for _, e in parts]))
expr = pd.concat([e[genes] for _, e in parts]); meta = pd.concat([m for m, _ in parts])
code = meta.title.str.extract(r"^(H\d+)-(?:Glom|Tub)-([A-Za-z&_]+?)_?(\d+)$")
meta["batch"] = code[0] + "_" + meta.platform
pre = code[1].fillna("")
names = {"DN": "diabetic nephropathy", "FSGS": "FSGS", "HT": "hypertensive nephropathy", "IgA": "IgA nephropathy", "LD": "living donor",
         "MCD": "minimal change disease", "MGN": "membranous nephropathy", "SLE": "lupus nephritis", "TMD": "thin membrane disease",
         "TN": "tumour nephrectomy (uninvolved)", "ANCA": "ANCA vasculitis", "FSGS&MCD": "FSGS/MCD"}
meta["condition"] = pre.map(names).fillna(pre)
meta["arm"] = np.where(pre.isin(["LD", "TN"]), "control", "case")
# same title number in glomerular and tubulointerstitial series of the same centre batch = same patient (H1-H4: tub is a superset, gaps agree)
matched = {b for b in meta.batch.unique() if b.split("_")[0] in ("H1", "H2", "H3", "H4")}
pid = meta.title.str.replace(r"-(Glom|Tub)-", "-", regex=True)
meta["person"] = np.where(meta.batch.isin(matched), pid, meta.title)
meta["severity"] = np.nan
B.save(n, expr, meta.set_index(meta.index), acc="GSE104948+GSE104954", disease_class="kidney", kind="log2",
       title="ERCB kidney biopsies: glomerular and tubulointerstitial compartments",
       notes="Two tissues per person only where the same title number occurs in both series (centre batches H1-H4, inferred from titles, "
             "not stated by GEO; per-diagnosis numbering cannot be excluded though gaps agree); H5 and H7 samples carry their own ids. "
             "Arms differ in centre batch (batch = centre_platform): most controls (living donors, tumour nephrectomy) sit in H7 (GPL22945) with FSGS, DN, MCD, RPGN cases only; other centres have few or no controls, "
             "so arm is strongly confounded with centre for IgA, lupus, membranous, hypertensive; compare within H7 (or H5 6 LD). Two Affymetrix platforms merged on common genes. "
             "No age/sex in GEO.")
