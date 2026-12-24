"""Bundle: six brain regions of depressed suicide and control donors (GSE102556; FPKM, local files)."""
import numpy as np, pandas as pd
import bundle as B, build_common as C

n = "psych_mdd_gse102556"
P = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/psych_multiregion/GSE102556/"
C.use_local(n, [P + "GSE102556-GPL11154_series_matrix.txt.gz", P + "GSE102556_HumanMDD_fpkmtab.txt.gz"])
m = B.series_matrix(n, "GSE102556")["GPL11154"][0]
f = pd.read_csv(P + "GSE102556_HumanMDD_fpkmtab.txt.gz", sep="\t", index_col=0)
sym = f.pop("gene_name"); f = f.drop(columns=["biotype", "length"]).T.astype(np.float32)
f.columns = B._symbols(sym.reindex(f.columns).fillna(""))
f = B._collapse(f, "sum")
reg = {"AntIns": "Anterior Insula", "BA11": "Orbitofrontal", "BA25": "Cingulate gyrus 25", "BA8_9": "Dorsolateral prefrontal", "Nac": "Nucleus Accumbens", "Subic": "Subiculum"}
m["pid"] = m.title.str.split(":").str[0]
m["rk"] = [next(k for k, v in reg.items() if v.lower() in t.lower()) for t in m.tissue]
key = m.pid + "." + m.rk
assert key.isin(f.index).all(), key[~key.isin(f.index)].head()
f.index = f.index.map(dict(zip(key, m.index)))
f = f[f.index.notna()]
g = lambda c: pd.to_numeric(m[c], errors="coerce")
m = m.assign(person="donor_" + m.pid, tissue=m.tissue, arm=np.where(m.phenotype == "CTRL", "control", "case"), condition=m.phenotype.map({"CTRL": "control", "MDD": "major depression"}),
             age=g("age"), sex=m.gender.str.lower(), pmi=g("pmi"), ph=g("ph"), rin=g("rin"), cause_of_death=m["cause of death"], smoking=m.smoking,
             medication=m.medication, alcohol=m.alcool)
B.save(n, f, m, acc="GSE102556", disease_class="psychiatric", kind="tpm",
       title="Six brain regions in major depression (suicide) and controls",
       notes="Authors' FPKM table (local; linear values, kind tpm). Samples matched by donor number and region abbreviation (BA11, BA25, BA8_9, AntIns, Nac, Subic); "
             "same donor id over regions. MDD donors are mostly suicides (cause of death) against natural/accident controls, and medication/alcohol/smoking differ by arm. "
             "No sequencing batch in GEO.")
