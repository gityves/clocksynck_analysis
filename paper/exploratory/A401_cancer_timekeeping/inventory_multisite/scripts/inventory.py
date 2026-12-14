"""Multi-site inventory of the local A401 tumour sources (metadata and cell-type counts only; expression is never read).

Cell types: author labels (obs) where the source has them, pseudobulk meta (n_cells by compartment) for the Census / GEO
builds. Sources without per-cell labels (obs only has sample / site fields) get total cells per site, n_cancer = n_stroma =
NA: they would need marker-based cell typing (expression), left for the caller to approve. Output: local_sources.csv.
"""
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq, anndata

HERE = Path(__file__).resolve().parent
OUT = HERE.parent
PAPER = HERE.parents[3]
D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
dons = pd.read_csv(PAPER / "exploratory/A401_cancer_timekeeping/output/a441/cache/donors.csv")
POOL = set(zip(dons.source, dons.id.astype(str)))
CANCER = dons.groupby("source").cancer.agg(lambda x: x.mode().iloc[0]).to_dict()
ALIAS = {"mskspectrumallcell_b252b015": "SRP329496"}  # same patients; the pool keeps the scBaseCount copy
dump = pd.read_pickle(OUT / "scratch/obs_dump.pkl")
rows = []


def add(source, patient, site, site_class, n_cancer, n_stroma, n_cells, note=""):
    rows.append(dict(source=source, cancer=CANCER.get(source, CANCER.get(ALIAS.get(source, ""), "")), patient=str(patient), site=str(site),
                     site_class=site_class, n_cancer=n_cancer, n_stroma=n_stroma, n_cells_total=n_cells, note=note,
                     in_pool=(source, str(patient)) in POOL or (ALIAS.get(source), str(patient)) in POOL))


CAN = ("epithelial", "malignant", "epi", "carcinoma", "neoplas", "tubule", "cancer")
STR = ("fibroblast", "endothelial", "strom", "frc", "caf", "tec")
def is_can(x): return any(k in str(x).lower() for k in CAN)
def is_str(x): return any(k in str(x).lower() for k in STR) and "epithel" not in str(x).lower()


def emit(source, df, site_col, cls, ct_col="ct", n_col="n", note="", labelled=True):
    g = df.assign(can=[is_can(c) for c in df[ct_col]], st=[is_str(c) for c in df[ct_col]])
    g = g.assign(nc=g[n_col] * g.can, ns=g[n_col] * g.st).groupby(["patient", site_col], observed=True).agg(
        nc=("nc", "sum"), ns=("st" if False else "ns", "sum"), n=(n_col, "sum")).reset_index()
    k = g.groupby("patient", observed=True)[site_col].transform("nunique")
    for r in g[k >= 2].itertuples():
        s_ = getattr(r, site_col)
        add(source, r.patient, s_, cls(s_) if callable(cls) else cls, int(r.nc) if labelled else np.nan, int(r.ns) if labelled else np.nan, int(r.n), note)


# 1. GEO h5ad with author labels
g = dump[dump.kind.eq("geo_h5ad")].copy()
g["patient"] = g.patient.astype(str); g["ct"] = g.celltype.astype(str)
s = g[(g.source == "GSE131907") & ~g.sample_origin.astype(str).str.startswith("n")]
emit("GSE131907", s, "sample_origin", lambda x: "primary" if x in ("tLung", "tL/B") else "metastasis", note="sample_origin: tLung / tL/B primary; mLN, mBrain, PE (pleural effusion) metastatic")
s = g[(g.source == "GSE144735") & g.sample_type.isin(["tumour", "border"])]
emit("GSE144735", s, "sample_type", "region", note="tumour core vs tumour border (border epithelium mostly non-malignant); cell types: Epithelial / Stromal")
s = g[(g.source == "GSE181919") & ~g.sample_type.eq("adjacent_normal")]
emit("GSE181919", s, "tissue_label", lambda x: {"CA": "primary", "LN": "metastasis"}.get(x, "region"), note="CA carcinoma, LN lymph node, LP leukoplakia (premalignant)")
s = g[(g.source == "GSE178341") & g.sample_type.eq("tumour")]
emit("GSE178341", s.assign(site=s.specimen.astype(str)), "site", "region", note="2 specimens of one patient; sorted fractions of one specimen are not sites")

# 2. GEO h5ad without cell labels (obs has no cell type): total cells per site only
H, A = D / "geo", D / "a226"
def nolabel(src, f, keep, sitefn, cls, note):
    o = anndata.read_h5ad(f, backed="r").obs
    o = o[keep(o)]
    x = pd.DataFrame(dict(patient=o.patient.astype(str).to_numpy(), site=np.asarray(sitefn(o)), ct="NA", n=1))
    emit(src, x, "site", cls, note=note + " [no per-cell label: n_cancer / n_stroma not available without marker typing]", labelled=False)
for src, keep, sitefn, cls, note in [
    ("GSE164789", lambda o: o.sample_type.eq("tumour"), lambda o: o["sample"].astype(str), "region", "synchronous lesions (lesion column IAC / MIA)"),
    ("GSE167297", lambda o: o.sample_type.eq("tumour"), lambda o: o.tumour_layer.astype(str), "region", "superficial vs deep layer"),
    ("GSE183904", lambda o: o.tissue_label.astype(str).str.contains("Tumor"), lambda o: np.where(o.tissue_label.astype(str).str.contains("Primary"), "primary gastric", "peritoneum metastasis"), lambda x: "primary" if x == "primary gastric" else "metastasis", ""),
    ("GSE184362", lambda o: o.sample_type.isin(["tumour", "lymph_node", "metastasis"]), lambda o: o["sample"].astype(str).str.split("_", n=1).str[1], lambda x: "primary" if x == "T" else "metastasis", "T thyroid tumour; LN / SC metastasis"),
    ("GSE200972", lambda o: o.sample_type.eq("tumour"), lambda o: o["sample"].astype(str), "region", "lesion regions I / M / S"),
    ("GSE293189", lambda o: o.sample_type.eq("tumour"), lambda o: o.tissue_label.astype(str), "region", "Tumor1/2/3 (libraries of one tumour merged)"),
]:
    nolabel(src, H / src / f"{src}.h5ad", keep, sitefn, cls, note)
nolabel("GSE308103", A / "GSE308103/GSE308103.h5ad", lambda o: o.sample_type.eq("tumour"), lambda o: o["sample"].astype(str), "region", "P7: two LUAD samples")
o = anndata.read_h5ad(A / "RCC_5af90777/RCC_5af90777.h5ad", backed="r").obs
o = o[o.sample_type.eq("tumour")].assign(patient=lambda x: x.patient.astype(str), ct=lambda x: x.author_cell_type.astype(str), site=lambda x: x.region.astype(str), n=1)
print("RCC labels with epithelial / carcinoma:", sorted({c for c in o.ct.unique() if is_can(c)}))
emit("RCC_5af90777", o, "site", "region", note="multi-region ccRCC (region a-e); cancer = Cell Ontology labels containing epithelial / carcinoma (proximal-tubule epithelium = ccRCC cells in this atlas; unverified)")

# 3. GEO pseudobulk meta
g = dump[dump.kind.eq("geo_pb")].copy()
g = g[g.compartment.astype(str).str.startswith("tumour:")]
g["patient"] = g.donor.str.split("|", n=1).str[1]; g["ct"] = g.compartment.str.replace("tumour:", "", regex=False); g["n"] = g.n_cells
NOTE = {"GSE125449": "two samples per patient from different sequencing sets (Set1/Set2); nature of the second sample not stated: region or lesion ambiguous",
        "GSE155698": "11A / 11B = two samples of patient 11", "GSE191288": "T1L / T1R = left / right lobe (bilateral)", "GSE212527": "biceps vs pectoralis (distinct muscle sites)"}
for s_, x in g.groupby("source"):
    emit(s_, x.assign(site=x["sample"].astype(str)), "site", "region", note=NOTE.get(s_, ""))

# 4. Census
PRIMARY = {"BRCA": {"breast"}, "LUAD": {"lung"}, "lung_mixed": {"lung"}, "LUSC": {"lung"}, "SCLC": {"lung"}, "OV": {"ovary"}, "PRAD": {"prostate gland"}}
c = dump[dump.kind.eq("census_pb")].copy()
c = c[c.compartment.astype(str).str.startswith("tumour:")]
c["patient"] = c.donor.str.split("|", n=1).str[1]; c["ct"] = c.compartment.str.replace("tumour:", "", regex=False); c["n"] = c.n_cells
for s_, x in c.groupby("source"):
    canc = "OV" if s_ == "mskspectrumallcell_b252b015" else CANCER.get(s_, "")
    x = x.assign(site=x.tissue_general.astype(str))
    emit(s_, x, "site", (lambda t, p=PRIMARY.get(canc, set()): "primary" if t in p else "metastasis"),
         note="organ of the sample (tissue_general); metastasis = organ other than the cancer's organ" + ("; HGSOC peritoneal / omental / bowel sites = disseminated disease" if canc == "OV" else ""))

# 5. Bassez: pre vs on anti-PD1
t = pq.read_table(D / "bassez2021_3ca/pseudobulk.parquet", columns=["donor", "sample", "timepoint", "compartment", "n_cells"]).to_pandas()
t["patient"] = t.donor.str.split("|", n=1).str[1]; t["ct"] = t.compartment.str.replace("tumour:", "", regex=False); t["n"] = t.n_cells
emit("bassez2021", t, "timepoint", "timepoint", note="Pre vs On anti-PD1 biopsy of the same tumour; A401 used Pre only")

# 6. scBaseCount: multi-sample patients with distinct sample titles; total cells (inventory)
inv = pd.read_csv(D / "inventory/inventory_samples.csv", low_memory=False)
for st in ["ERP156718", "ERP149257"]:
    x = inv[(inv.study == st) & inv.sample_type.isin(["tumour", "metastasis"]) & inv.patient.astype(str).isin([i for s_, i in POOL if s_ == st])]
    x = x[x.groupby("patient").srx.transform("nunique") >= 2]
    m = pd.DataFrame(dict(patient=x.patient.astype(str).to_numpy(), site=x.sample_title.astype(str).to_numpy(), ct="NA", n=x.n_cells.to_numpy()))
    emit(st, m, "site", "region", note="scBaseCount samples with distinct titles; arc_tissue e.g. " + "; ".join(sorted(set(x.arc_tissue.astype(str)))[:3])[:120] + " [no cell labels: n_cancer NA]", labelled=False)

df = pd.DataFrame(rows)
df["usable"] = df.n_cancer >= 50
df["stroma_ok"] = df.n_stroma >= 20
df.to_csv(OUT / "local_sources.csv", index=False)
print(df.groupby(["source", "cancer"]).agg(pts=("patient", "nunique"), pool=("in_pool", "sum")))
