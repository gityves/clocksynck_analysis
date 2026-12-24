"""Bundle: Mount Sinai brain bank, 19 regions of the same donors, three Affymetrix platforms (GSE84422)."""
import numpy as np, pandas as pd
import bundle as B
import build_tx_clockfix  # noqa: F401

n = "brain_ad_gse84422"
d = B.series_matrix(n, "GSE84422")
ms, es = [], []
for gpl, (m, x) in d.items():
    e = B.array_matrix(n, gpl, x)
    m = m.copy(); m["gpl"] = gpl
    ms.append(m); es.append(e)
m = pd.concat(ms)
m["person"] = "subj_" + m["subject id"].astype(str)
m["tissue"] = m["brain region"]
# U133A (GPL96) and U133B (GPL97) are two chips of the same sample: one row, genes side by side (A first)
key = m.person + "|" + m.tissue
rows, meta = [], []
a, b = es[list(d).index("GPL96")], es[list(d).index("GPL97")]
ma, mb = ms[list(d).index("GPL96")], ms[list(d).index("GPL97")]
ka = (ma["subject id"].astype(str) + "|" + ma["brain region"]); kb = (mb["subject id"].astype(str) + "|" + mb["brain region"])
bb = b.copy(); bb.index = kb.values
bb = bb.loc[~bb.index.duplicated()]
aa = a.copy(); aa.index = ka.values
aa = aa.loc[~aa.index.duplicated()]
common = aa.index.intersection(bb.index)
ab = pd.concat([aa.loc[common], bb.loc[common, [c for c in bb.columns if c not in aa.columns]]], axis=1)
ab.index = [ma.index[list(ka.values).index(k)] for k in common]       # GSM of the U133A chip
mab = ma.loc[ab.index].assign(gpl="GPL96+GPL97")
e570 = es[list(d).index("GPL570")]; m570 = ms[list(d).index("GPL570")]
expr = pd.concat([ab, e570], axis=0)                                   # union of genes, NaN where a chip lacks the gene
meta = pd.concat([mab, m570.assign(gpl="GPL570")])
meta["person"] = "subj_" + meta["subject id"].astype(str)
g = lambda c: pd.to_numeric(meta[c], errors="coerce")
cat = meta["neuropathological category"]
braak = g("braak neurofibrillary tangle score").where(lambda s: s <= 6)
meta = meta.assign(tissue=meta["brain region"], arm=np.where(cat == "Normal", "control", np.where(cat.isin(["definite AD", "Probable AD"]), "case", None)),
                   condition=cat.replace({"Normal": "control"}), age=g("age"), sex=meta.sex, batch=meta.gpl, severity=braak, braak=braak,
                   cdr=g("clinical dementia rating"), plaque_density=g("average neuritic plaque density"), cerad_sum=g("sum of cerad rating scores in multiple brain regions"),
                   nft_sum=g("sum of neurofibrillary tangles density in multiple brain regions"), pmi_minutes=g("postmortem interval minutes"), ph=g("ph"), race=meta.race)
expr = expr.loc[meta.index]
nan = expr.isna().mean()
expr = expr.loc[:, nan < 0.5]
B.save(n, expr, meta, acc="GSE84422", disease_class="neurodegeneration", kind="log2",
       title="Mount Sinai brain bank: 19 regions of the same donors, Alzheimer's neuropathology",
       notes="Same donor (subject id) over regions. GPL96 (U133A) and GPL97 (U133B) chips of one sample are joined into one row (genes side by side, A first); amygdala and "
             "nucleus accumbens were run on GPL570 (batch column = platform; platform is confounded with region there). Genes absent from a platform are NaN in its rows; genes "
             "NaN in >50 % of samples dropped. arm: Normal = control; definite and probable AD = case; possible AD arm NaN (condition kept). Severity = Braak NFT score "
             "(value 9 = unknown set NaN); cdr, plaque_density, cerad_sum, nft_sum, pmi_minutes, ph, race, age, sex are columns. Mount Sinai/J.J. Peters VA cohort; donor overlap with "
             "other bundles cannot be checked from GEO ids. Women 84 % in the GPL570 part.")
