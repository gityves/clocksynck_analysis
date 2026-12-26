"""A624: levels of every gene in the cell types of healthy adult organs, from public single-cell and single-nucleus atlases.

    levels(organ, atlas) -> genes x cell types, mean over donors of counts per million UMI (molecules only; Smart-seq2 left out)
    ORGANS: atlases of every organ, the GTEx tissues they stand for, and the rules that turn cell labels into cell types

No clock state, no rhythm and no hour is read here. Donor-level counts stay in memory.
"""
import re
import sys
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.genes import canonical  # noqa: E402
from common.paths import DATA  # noqa: E402

CACHE = DATA / "a624_cache"
HEAD = ["#donor", "#cell", "#cells", "#depth"]
MIN_CELLS, MIN_DEPTH, MIN_GROUP = 20, 5e4, 1e5                                        # cells and molecules of a donor's cell type; molecules of a cell type kept

GENERIC = [("erythroid cell", r"eryth"), ("lymphatic endothelium", r"lymphatic"), ("endothelium", r"endotheli|\bEC\b"), ("Schwann cell", r"schwann|neuron associated"),
           ("mast cell", r"\bmast\b"), ("B / plasma cell", r"\bB cell|plasma cell|plasmablast|germinal center B|:B$|:plasma$|^B cells"),
           ("T / NK cell", r"T cell|natural killer|innate lymphoid|lymphocyte|\bNK\b|:T\b|:NK"), ("granulocyte", r"neutrophil|basophil|granulocyte|eosinophil"),
           ("macrophage", r"macrophage|monocyte|dendritic|myeloid|microgl|langerhans|antigen presenting|phagocyte|kupffer|:DC\b"), ("mesothelium", r"mesotheli"), ("melanocyte", r"melanocyte"),
           ("mural cell", r"pericyte|mural|smooth muscle|contractile|perivascular"), ("fibroblast", r"fibroblast|preadipocyte|adipogenic|mesenchymal|stromal|adventitial|tendon cell|stellate"),
           ("adipocyte", r"adipocyte"), ("neuron", r"neuron")]
VISCERAL = [("smooth muscle", r"smooth muscle"), ("interstitial cell of Cajal", r"cajal")]
TS, ERASLAN = "atlas/tabula_sapiens", "atlas_wg/gtex_eraslan"

ORGANS = {                                                                             # GTEx tissues; atlases: name -> (folder, column, pattern); rules before the generic ones; labels left out
    "skin": dict(gtex=["Skin - Sun Exposed (Lower leg)", "Skin - Not Sun Exposed (Suprapubic)"],
                 atlases={"Reynolds": ("atlas_wg/skin_reynolds", "tissue", "."), "Sole-Boldo": ("a624_cache/skin_soleboldo", None, None), "GTEx nuclei": (ERASLAN, "tissue", "skin of leg"), "Tabula Sapiens": (TS, "tissue_general", "skin of body")},
                 rules=[("gland", r"sweat|sebaceous|sebocyte"), ("keratinocyte", r"keratinocyte|basal cell|epidermal cell|epidermis")], drop=r"chondrocyte|skeletal|^cell$"),   # not atlas_wg/skin_ganier: its gene names are shifted against its counts at the source (check_names.py)
    "artery": dict(gtex=["Artery - Tibial", "Artery - Aorta", "Artery - Coronary"],
                   atlases={"Hu": ("atlas_wg/artery_hu", "tissue", "."), "Tabula Sapiens": (TS, "tissue_general", "vasculature")},
                   rules=[("smooth muscle", r"smooth muscle"), ("pericyte", r"pericyte")], drop=r"vein"),
    "muscle": dict(gtex=["Muscle - Skeletal"],
                   atlases={"HCA muscle": ("atlas_wg/muscle", "tissue", "vertebrate"), "GTEx nuclei": (ERASLAN, "tissue", "gastrocnemius"), "Ageing atlas": ("atlas_wg/muscle_ageing", "tissue", ".")},
                   rules=[("satellite cell", r"satellite"), ("muscle fibre", r"fast muscle|slow muscle|muscle fiber|cell of skeletal muscle|skeletal muscle cell|type I|muscle cell of")], drop=r"epithelial"),
    "heart": dict(gtex=["Heart - Atrial Appendage", "Heart - Left Ventricle"],
                  atlases={"Global heart": ("atlas_wg/heart_global", "tissue", "."), "GTEx nuclei": (ERASLAN, "tissue", "left ventricle"), "Tabula Sapiens": (TS, "tissue", "atrium|ventricle|^heart$")},
                  rules=[("cardiomyocyte", r"cardiac muscle|cardiac myocyte")], drop=None),
    "liver": dict(gtex=["Liver"], atlases={"Xu": ("atlas_wg/liver_xu", "tissue", "."), "MASLD controls": ("a610_cache/liver_MASLD", None, None), "Tabula Sapiens": (TS, "tissue_general", "^liver$")},
                  rules=[("hepatocyte", r"hepatocyte"), ("cholangiocyte", r"cholangiocyte")], drop=r"^leukocyte$"),
    "subcutaneous fat": dict(gtex=["Adipose - Subcutaneous"], atlases={"Emont": ("atlas_wg/adipose_emont", "tissue", "subcutaneous"), "Nuclei": ("atlas_wg/adipose_sn", "tissue", "subcutaneous"), "Tabula Sapiens": (TS, "tissue", "^subcutaneous adipose|^adipose tissue$")},
                             rules=[], drop=r"endometrium|muscle cell$(?<!smooth muscle cell)|^leukocyte$"),
    "visceral fat": dict(gtex=["Adipose - Visceral (Omentum)"], atlases={"Emont": ("atlas_wg/adipose_emont", "tissue", "omental"), "Nuclei": ("atlas_wg/adipose_sn", "tissue", "visceral")}, rules=[], drop=r"endometrium"),
    "thyroid": dict(gtex=["Thyroid"], atlases={"Hong": ("a624_cache/thyroid_gse182416", None, None), "Human Cell Landscape": ("atlas_wg/hcl_thyroid", "tissue", ".")},
                    rules=[("thyrocyte", r"epithelial|thyro|follicular cell")], drop=None),
    "lung": dict(gtex=["Lung"], atlases={"HLCA": ("a610_cache/lung_HLCA", None, None), "Natri": ("a610_cache/lung_Natri", None, None), "Tabula Sapiens": (TS, "tissue_general", "^lung$")},
                 rules=[("alveolar type 2", r"AT2|type 2 cell"), ("alveolar type 1", r"AT1|type 1 cell"), ("airway epithelium", r"basal|secretory|club|goblet|ciliated|serous|ionocyte")], drop=None),
    "gullet mucosa": dict(gtex=["Esophagus - Mucosa"], atlases={"GTEx nuclei": (ERASLAN, "tissue", "^mucosa$"), "Epithelium atlas": ("atlas_wg/oesophagus_epithelium", "tissue", ".")},
                          rules=[("gland", r"glandular|gland duct|mucous"), ("squamous epithelium", r"basal|squamous|epitheli(?!.*vascular)|suprabasal|keratinocyte")], drop=None),
    "gut wall": dict(gtex=["Esophagus - Muscularis", "Esophagus - Gastroesophageal Junction", "Colon - Sigmoid"], atlases={"GTEx nuclei": (ERASLAN, "tissue", "esophagus muscularis")}, rules=VISCERAL, drop=None),
    "cortex": dict(gtex=["Brain - Cortex", "Brain - Frontal Cortex (BA9)", "Brain - Anterior cingulate cortex (BA24)"], atlases={"MSSM": ("a610_cache/brain_MSSM", None, None), "HBCC": ("a610_cache/brain_HBCC", None, None)},
                   rules=[("excitatory neuron", r"excitatory"), ("inhibitory neuron", r"inhibitory"), ("astrocyte", r"astrocyte"), ("oligodendrocyte precursor", r"OPC"), ("oligodendrocyte", r"oligodendrocyte"), ("microglia", r"microglia"), ("vascular cell", r"vascular")], drop=None),
    "striatum": dict(gtex=["Brain - Caudate (basal ganglia)", "Brain - Putamen (basal ganglia)", "Brain - Nucleus accumbens (basal ganglia)"], atlases={"Striatum": ("atlas_wg/striatum", "tissue", ".")},
                     rules=[("medium spiny neuron", r"medium spiny"), ("interneuron", r"interneuron"), ("astrocyte", r"astrocyte"), ("oligodendrocyte precursor", r"precursor"), ("oligodendrocyte", r"oligodendrocyte"), ("microglia", r"microgl|macrophage"), ("vascular cell", r"endotheli|mural|pericyte|fibroblast")], drop=None),
    "cerebellum": dict(gtex=["Brain - Cerebellum", "Brain - Cerebellar Hemisphere"], atlases={"Vermis": ("atlas_wg/cerebellum_vermis", "tissue", "."), "Hemisphere": ("atlas_wg/cerebellum_lateral", "tissue", ".")},                    # same three persons
                       rules=[("neuron", r"neuron"), ("Bergmann glia", r"bergmann"), ("astrocyte", r"astrocyte"), ("oligodendrocyte precursor", r"precursor"), ("oligodendrocyte", r"oligodendrocyte"), ("microglia", r"microgl|macrophage"), ("vascular cell", r"endotheli|mural|pericyte|fibroblast")], drop=r"leukocyte"),
    "breast": dict(gtex=["Breast - Mammary Tissue"], atlases={"Kumar": ("atlas_wg/breast_kumar", "tissue", "."), "HBCA": ("atlas_wg/breast_hbca", "tissue", "."), "GTEx nuclei": (ERASLAN, "tissue", "^breast$")},
                   rules=[("basal epithelium", r"basal"), ("luminal epithelium", r"luminal|epithelial cell")], drop=r"^leukocyte$"),
    "prostate": dict(gtex=["Prostate"], atlases={"GTEx nuclei": (ERASLAN, "tissue", "prostate"), "Tabula Sapiens": (TS, "tissue_general", "prostate")},
                     rules=[("smooth muscle", r"smooth muscle"), ("basal epithelium", r"basal"), ("luminal epithelium", r"luminal|epithelial cell of prostate")], drop=r"neuroendocrine"),
}


def cell_type(labels, organ):
    """Cell label -> cell type of the map (None: left out)."""
    o, out = ORGANS[organ], {}
    for v in pd.unique(np.asarray(labels, str)):
        out[v] = None if o["drop"] and re.search(o["drop"], v, re.I) else next((k for k, p in o["rules"] + GENERIC if re.search(p, v, re.I)), None)
    return pd.Series(labels, dtype=str).map(out)


def _groups(organ, atlas):
    """(rows: donor, label, cells, depth; counts, rows x genes; gene symbols)."""
    folder, col, pattern = ORGANS[organ]["atlases"][atlas]
    if col is None:                                                                    # donor x cell type tables of A610, thyroid
        t = pd.read_parquet(DATA / f"{folder}.parquet")
        meta = [c for c in ("donor", "compartment", "stratum", "n_cells", "depth") if c in t] + [c for c in t if c.startswith("cov_")]
        genes = [c for c in t.columns if c not in meta]
        return pd.DataFrame(dict(donor=t.donor.astype(str), label=t.compartment.astype(str).str.replace("_", " "), cells=t.n_cells, depth=t.depth)), t[genes].to_numpy(np.float32), genes
    import anndata as ad
    a = ad.read_h5ad(DATA / folder / "pseudobulk.h5ad", backed="r")
    o = a.obs
    keep = o[col].astype(str).str.contains(pattern, regex=True) & ~o.assay.astype(str).str.contains("Smart|Quartz|CEL", regex=True)
    X = a[np.flatnonzero(keep.to_numpy())].to_memory()
    x, o = X.X, X.obs
    return pd.DataFrame(dict(donor=o.donor_id.astype(str).to_numpy(), label=o.cell_type.astype(str).to_numpy(), cells=o.n_cells.to_numpy(), depth=o.depth.to_numpy(float))), x, X.var.feature_name.astype(str).tolist()


@lru_cache(None)
def donors(organ, atlas):
    """(table: donor, cell type, cells, depth; counts, rows x genes; cells left out by label): one row per donor and cell type, symbols in one spelling."""
    import json

    import scipy.sparse as sp
    f = CACHE / "donors" / f"{organ}_{atlas}.parquet".replace(" ", "_")
    if f.exists():
        t = pd.read_parquet(f)
        return t[HEAD], t.drop(columns=HEAD), json.loads(f.with_suffix(".left.json").read_text())
    r, X, genes = _groups(organ, atlas)
    lab = cell_type(r.label, organ)
    left = r[lab.isna().to_numpy()].groupby("label").cells.sum().sort_values(ascending=False)
    r = r.assign(cell=lab.to_numpy())
    k = r.cell.notna().to_numpy()
    r, X = r[k].reset_index(drop=True), X[np.flatnonzero(k)]
    g = r.groupby(["donor", "cell"], sort=True).ngroup().to_numpy()
    M = sp.csr_matrix((np.ones(len(g)), (g, np.arange(len(g)))), shape=(g.max() + 1, len(g)))
    names = pd.Index([canonical(v) for v in genes])
    code, uniq = pd.factorize(names)
    G = sp.csr_matrix((np.ones(len(code)), (np.arange(len(code)), code)), shape=(len(code), len(uniq)))
    counts = (M @ sp.csr_matrix(X) @ G).toarray().astype(np.float32)
    t = r.groupby(["donor", "cell"], sort=True).agg(cells=("cells", "sum"), depth=("depth", "sum")).reset_index()
    f.parent.mkdir(parents=True, exist_ok=True)
    pd.concat([t.rename(columns=dict(zip(("donor", "cell", "cells", "depth"), HEAD))), pd.DataFrame(counts, columns=uniq)], axis=1).to_parquet(f)
    f.with_suffix(".left.json").write_text(json.dumps({k: int(v) for k, v in left.items()}))
    return donors.__wrapped__(organ, atlas)


def levels(organ, atlas, only=None):
    """(genes x cell types: mean CPM over donors; per cell type: donors, cells, molecules). `only`: donors used."""
    t, X, _ = donors(organ, atlas)
    t = t.rename(columns=dict(zip(HEAD, ("donor", "cell", "cells", "depth"))))
    L, info = {}, []
    for k, q in t.groupby("cell"):
        if only is not None:
            q = q[q.donor.isin(only)]
        x = X.to_numpy()[q.index]
        if q.depth.sum() < MIN_GROUP or q.cells.sum() < 50:
            continue
        ok = ((q.cells >= MIN_CELLS) & (q.depth >= MIN_DEPTH)).to_numpy()
        cpm = x[ok] / q.depth.to_numpy()[ok, None] * 1e6 if ok.sum() >= 3 else x.sum(0, keepdims=True) / q.depth.sum() * 1e6
        L[k] = cpm.mean(0)
        info.append(dict(organ=organ, atlas=atlas, cell=k, donors=int(ok.sum()) or 1, donors_any=q.donor.nunique(), cells=int(q.cells.sum()), molecules=float(q.depth.sum())))
    return pd.DataFrame(L, index=X.columns), pd.DataFrame(info)


def there(organ):
    """Atlases of an organ whose files are on disk."""
    out = []
    for a, (folder, col, _) in ORGANS[organ]["atlases"].items():
        f = DATA / f"{folder}.parquet" if col is None else DATA / folder / "pseudobulk.h5ad"
        if f.exists():
            out.append(a)
    return out


def thyroid():
    """GSE182416 (7 persons, cell counts and labels) -> donor x cell type table."""
    f = CACHE / "thyroid_gse182416.parquet"
    if f.exists():
        return
    d = DATA / "thyroid_gse182416"
    m = pd.read_csv(d / "GSE182416_Thyroid_normal_7samples_metadata.txt.gz", sep="\t", dtype=str)
    m = m.set_index(m.columns[0]) if m.columns[0] == "Index" else m
    it = pd.read_csv(d / "GSE182416_Thyroid_normal_7samples_54726cells_raw_count.txt.gz", sep="\t", chunksize=2000)
    parts, key = [], None
    for c in it:                                                                       # the header lacks the first of the two name columns
        c = c.drop(columns="Index")
        if key is None:
            c0 = c.columns
            m = m.reindex(c0)
            key = (m["orig.ident"] + "|" + m["celltype_global"]).fillna("NA").to_numpy()
            code, uniq = pd.factorize(key)
        parts.append(pd.DataFrame(np.stack([np.bincount(code, weights=v, minlength=len(uniq)) for v in c.to_numpy(float)]), index=c.index, columns=uniq))
    x = pd.concat(parts).T
    x = x[x.index != "NA"]
    t = pd.DataFrame(dict(donor=[i.split("|")[0] for i in x.index], compartment=[i.split("|")[1] for i in x.index], stratum="", n_cells=[int((key == i).sum()) for i in x.index], depth=x.sum(1).to_numpy()))
    f.parent.mkdir(exist_ok=True)
    pd.concat([t, x.reset_index(drop=True).T.groupby(level=0).sum().T], axis=1).to_parquet(f)


def soleboldo():
    """Whole sun-protected skin of 5 persons (GSE130973, Census extraction of `healthy_skin`): cells -> donor x cell type table."""
    import anndata as ad
    import scipy.sparse as sp
    f = CACHE / "skin_soleboldo.parquet"
    if f.exists():
        return
    a = ad.read_h5ad(DATA / "healthy_skin/census_soleboldo/soleboldo.h5ad")
    key = a.obs.donor_id.astype(str) + "|" + a.obs.cell_type.astype(str)
    code, uniq = pd.factorize(key)
    X = np.asarray((sp.csr_matrix((np.ones(len(code)), (code, np.arange(len(code)))), shape=(len(uniq), len(code))) @ sp.csr_matrix(a.X)).todense())
    t = pd.DataFrame(dict(donor=[u.split("|")[0] for u in uniq], compartment=[u.split("|")[1] for u in uniq], stratum="", n_cells=np.bincount(code), depth=X.sum(1)))
    x = pd.DataFrame(X, columns=a.var.feature_name.astype(str)).T.groupby(level=0).sum().T
    pd.concat([t, x], axis=1).to_parquet(f)


if __name__ == "__main__":
    thyroid()
    soleboldo()
    rows = []
    for o in ORGANS:
        for a in there(o):
            L, i = levels(o, a)
            left = donors(o, a)[2]
            rows.append(i)
            print(f"{o} | {a}:", "; ".join(f"{r.cell} {r.cells}/{r.donors_any}" for r in i.sort_values('cells', ascending=False).itertuples()), "| left out:", dict(list(left.items())[:5]), flush=True)
    pd.concat(rows).to_csv(HERE.parents[1] / "output/inventory.csv", index=False)
