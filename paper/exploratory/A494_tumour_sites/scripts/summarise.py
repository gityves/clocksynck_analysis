"""A494: collect output/cache/sites_*.parquet (metadata columns only) into output/build/patients.csv and summary.md.

    python paper/exploratory/A494_tumour_sites/scripts/summarise.py
"""
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve()
OUT = HERE.parents[1] / "output"
A401 = HERE.parents[2] / "A401_cancer_timekeeping"
META = ["donor", "source", "patient", "site", "site_class", "unit", "stratum", "n_cells", "depth", "median_umi", "treated", "fluid",
        "cancer_def", "n_samples", "cancer"]
ALIAS = {"mskspectrumallcell_b252b015": "SRP329496"}
MIN_CANCER, MIN_STROMA = 50, 20

d = pd.read_csv(A401 / "output/a441/cache/donors.csv")
pool = set(zip(d.source, d.id.astype(str)))
tabs = []
for f in sorted((OUT / "cache").glob("sites_*.parquet")):
    t = pq.read_table(f, columns=META).to_pandas()
    t["n_genes"] = len(pq.read_schema(f).names) - len(META)
    tabs.append(t)
T = pd.concat(tabs, ignore_index=True)
T["in_A441_pool"] = [(s, p) in pool or (ALIAS.get(s), p) in pool for s, p in zip(T.source, T.patient)]
T[["source", "cancer", "patient", "site", "site_class", "unit", "n_cells", "in_A441_pool", "fluid", "treated", "cancer_def",
   "median_umi", "stratum", "n_genes"]].to_csv(OUT / "build/patients.csv", index=False)

rows = []
for (src, canc), g in T.groupby(["source", "cancer"]):
    w = g.pivot_table(index=["patient", "site", "fluid", "treated"], columns="unit", values="n_cells", aggfunc="sum", fill_value=0).reset_index()
    for u in ("cancer", "fibroblast", "endothelial", "myeloid"):
        if u not in w:
            w[u] = 0
    w["stroma"] = w.fibroblast + w.endothelial
    w["use"] = w.cancer >= MIN_CANCER
    w["use_s"] = w.use & (w.stroma >= MIN_STROMA)
    pat = w.groupby("patient")
    nu, ns = pat.use.sum(), pat.use_s.sum()
    wn = w[~w.fluid]
    nu_nf, ns_nf = wn.groupby("patient").use.sum(), wn.groupby("patient").use_s.sum()
    pl = g.drop_duplicates("patient").set_index("patient").in_A441_pool
    ok = nu[nu >= 2].index
    rows.append(dict(source=src, cancer=canc, patients_ge2_sites_any=int(w.patient.nunique()), pts_ge2_usable=int((nu >= 2).sum()),
                     pts_ge2_usable_stroma=int((ns >= 2).sum()), pts_ge2_usable_nofluid=int((nu_nf >= 2).sum()),
                     pts_ge2_usable_stroma_nofluid=int((ns_nf >= 2).sum()),
                     in_pool=int(pl.reindex(ok).sum()), median_cancer_cells_per_usable_site=float(w[w.use].cancer.median()),
                     sites=", ".join(sorted(w.site.unique()))[:90], cancer_def="+".join(sorted(g[g.unit == "cancer"].cancer_def.unique())),
                     n_genes=int(g.n_genes.iloc[0])))
S = pd.DataFrame(rows)
S.to_csv(OUT / "build/summary_table.csv", index=False)
print(S.drop(columns=["sites"]).to_string())

# ---- summary.md -----------------------------------------------------------------------------------------------------------
def md(df):
    cols = list(df.columns)
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] +
                     ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)])


tab = S.drop(columns=["sites"]).rename(columns={
    "patients_ge2_sites_any": "pts >=2 sites (>=20 cancer cells)", "pts_ge2_usable": "pts >=2 sites >=50 cancer",
    "pts_ge2_usable_stroma": "+ stroma >=20 (fib+endo) at those sites", "pts_ge2_usable_nofluid": "no-fluid: pts >=2 usable",
    "pts_ge2_usable_stroma_nofluid": "no-fluid: + stroma", "in_pool": "of which in A441 pool",
    "median_cancer_cells_per_usable_site": "median cancer cells / usable site"})
tab["median cancer cells / usable site"] = tab["median cancer cells / usable site"].round(0).astype(int)
tot = S.groupby("cancer")[["pts_ge2_usable", "pts_ge2_usable_stroma"]].sum()
(OUT / "build/summary.md").write_text(f"""# A494 data build: patients x tumour site x unit pseudobulks (BLIND, no clock statistic)

Script `scripts/build.py` (run log `paper/results/logs/a494_build.log`), collected by `scripts/summarise.py`. One parquet per source,
`output/cache/sites_<source>.parquet`: donor x site x unit (cancer / fibroblast / endothelial / myeloid), genome-wide summed raw UMI
(float32, canonical symbols), rows with >= 20 cells, only for patients with >= 2 sites having >= 20 cancer cells. `output/build/patients.csv`
lists every row (extra columns: fluid, treated, cancer_def, median_umi, stratum, n_genes). Usable site = >= 50 cancer cells; stroma = >= 20
fibroblast + endothelial cells at the site; patients are counted when >= 2 sites meet the criterion. "no-fluid" drops sites flagged as fluid
(GSE239676 peritoneal ascites, GSE131907 pleural effusion; SPECTRUM ascites rows were removed in the build).

{md(tab)}

Patients with >= 2 usable sites by cancer, summed over sources (`summary_table.csv`; a patient appears in one source only).

{md(tot.reset_index().rename(columns={"pts_ge2_usable": "pts >=2 usable", "pts_ge2_usable_stroma": "+ stroma"}))}

## How cells were typed
- Marker rule (`cancer_common.compartments.marker_compartments`, as A441 / A486 / `a423.geo_samples` / `studies.units`): epithelial -> cancer,
  fibroblast, endothelial, myeloid units. Cancer = marker-epithelial cells; where stored copy-number calls exist (`a423.stored_calls`) AND every
  sample of the patient has calls, only the cells called malignant (so that all sites of a patient share one definition). `cancer_def` per row:
  `cnv_malignant`, `marker_epithelial`, `author_epithelial`. The pool filters of `studies.units` (treated, sample median UMI < 1,500,
  CD45+-sorted) are NOT applied: treated and low-depth samples are kept and flagged (`treated`, `median_umi`), sorted fractions are merged.
  Where a patient has a sample without stored calls (lymph-node, border, effusion, newer cohorts) the whole patient falls back to marker epithelium:
  GSE144735 (border samples have no calls), GSE131907, GSE184362 and the cohorts without calls (RCC, GSE191288, GSE155698, GSE308103, GSE293189 partly).
- Author labels: SPECTRUM and the other Census copies (`cellxgene_tumour_a401/<source>.parquet`, rows donor x sample tissue x compartment,
  summed per organ `tissue_general`; epithelial = cancer; rows whose tissue lists ascitic fluid dropped); GSE167036 (main_label: Epithelial Cells
  = cancer, CAFs, TECs = endothelial, Macrophage + DCs = myeloid; lymph-node "Epithelial Cells" assumed metastatic carcinoma).
- Sites: obs-derived (see `H5` / `GEO_RAW` / `SCBC` in build.py): organ (Census, GSE183904, GSE184362, GSE181919, GSE131907, GSE239676), region /
  layer / lesion / specimen / sample (GSE167297, GSE200972, GSE164789, RCC regions a, c, d, e, GSE144735 tumour vs border, GSE178341 specimens
  TA / TB, GSE293189 histology + Tumor1-3, GSE191288 L / R lobe, GSE155698 11A / 11B, ERP149257 sample a / b, ERP156718 central / subpleural margin).
  Library replicates of one site are merged (GSE293189 T1-1 / T1-2; RCC two region-c samples).

## Problems and caveats
- GSE239676: the deposited matrix has only 8,630 genes and lacks all fibroblast, mural and mast markers and 5 of 6 endothelial markers, so only
  epithelial (cancer), T_NK, B_plasma and myeloid groups were used for typing; there are NO fibroblast / endothelial units (stroma impossible);
  the "As" tissue code is peritoneal ascites (GEO title PC), flagged fluid. Raw counts, integer; no CNV calls.
- SPECTRUM: ascites rows removed; "colon", "large intestine", "intestine" (and "abdomen", "uterus" = adnexa) are Census organ labels kept as
  distinct sites (not verified to be distinct specimens); sites are organs, so omentum sites of one patient from several samples are merged.
  Census depth is the table's own UMI sum; median_umi is the UMI-count-weighted median of the per-row medians (approximate).
- GSE184362: treated patients kept and flagged (PTC11 has two treated sites); the stored calls of the thyroid cohort are mostly "normal", and
  lymph-node samples have no calls, so cancer = marker epithelial for all multi-site patients.
- GSE144735: border epithelium is largely non-malignant and uncalled, so border 'cancer' = all marker epithelium (upper bound; contamination likely).
- GSE164789 and the LuCA / frozensamples Census copies: no patient with >= 2 sites with >= 20 cancer cells (no parquet).
- GSE131907: sites need the pleural effusion (flagged fluid) to give pairs; without it no patient qualifies.
- GSE308103: the two P7 samples (P7_LUAD, P7_LUAD-1) may be library replicates; kept as two "sites"; GSE293189: 2-histology patients (FG) have
  sites named by histology + tumour label. GSE181919: LP = leukoplakia (pre-malignant, site_class lesion); GSE181919 matrix has 20,000 genes.
  ERP149257 "b" samples may include adjacent non-malignant tissue.
- GSE167036 (breast, primary + LN) and GSE239676 are not in the A441 pool (`in_A441_pool` False); cancer-cell counts there are the authors' /
  marker epithelium without CNV filter.
- ccRCC Li 2022: the CELLxGENE collection f7cecffa has one scRNA dataset (5af90777) = the local RCC_5af90777, so nothing was downloaded; its
  other 18 datasets are Visium. Cancer = marker epithelium (no stored calls); region n (normal) excluded.
- Build rules not applied: median-UMI >= 1,500 sample filter and the treated filter of the pool (flags kept); CD45+ fractions are merged.
""")
print(tot)
