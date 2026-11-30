"""T3 inventory (ledger gap 11): lung single-cell tumour datasets on disk, patients, cell counts, which amendment saw them.

COUNTS AND LABELS ONLY. No clock statistic, no clock-gene value is computed or written. Compartments of the datasets that
were never in the A401 pool come from `cancer_common.compartments.marker_compartments` (epithelial / fibroblast /
endothelial / mural markers, none of them clock genes); malignant = tumour-sample epithelium (class E), as the A401 / A423
entry rule (`tumour:epithelial` renamed malignant). No copy-number call is made here.

Entry rule (a401.finish, a423): in the tumour sample, >= 50 malignant (or tumour-epithelial) cells and >= 50 cells in at
least one stromal-vascular anchor (fibroblast / endothelial / mural).

"Seen" = the patient is in the A401 pool (`output/a441/cache/donors.csv`: the A401 pool after deduplication, also the
A441 and A447 pool; A447's lung_mixed unit counts as seen) or in the A388 cache, A423 split set or A440 set. A patient
re-published in another dataset (same study, same id) is flagged `same_patient_as` and inherits `seen`.

    python -I t3_luad_inventory.py        (conda env sccc; reads obs / counts only; <= 4 threads, < 20 GB)
"""
from __future__ import annotations

import os
import sys
import time
import warnings
from pathlib import Path

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "4"

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER / "common" / "datasets"), str(PAPER)]
A401 = HERE.parents[1] / "output"
A388 = EXP / "A388_malignant_tumour_host" / "output"
OUT = A401 / "t3_luad_inventory"
DATA = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian"))
CEN = DATA / "cellxgene_tumour_a401"
GEO_B = DATA / "geo_tumour_a401"
MIN = 50
STROMA = ("fibroblast", "endothelial", "mural")
LUNG_CANCERS = {"LUAD", "lung_mixed", "LUSC", "SCLC", "lung_other"}
warnings.filterwarnings("ignore")


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- seen sets -----------------------------------------------------------------------------------------------------------

def seen_sets():
    pool = pd.read_csv(A401 / "a441" / "cache" / "donors.csv")
    pool = pool[pool.cancer.isin(LUNG_CANCERS)].copy()
    a388 = set()
    for p in (A388 / "cache").glob("genome_*.parquet"):
        d = pd.read_parquet(p, columns=["donor"]).donor.astype(str)
        a388 |= set(d if d.str.contains(r"\|").all() else p.stem[7:] + "|" + d)
    a423 = pd.read_csv(A401 / "a423" / "power" / "patients.csv", dtype={"patient": str})
    a423["split"] = a423.n_high.fillna(0).ge(MIN) & a423.n_low.fillna(0).ge(MIN)
    n_split = a423[a423.split].groupby("cancer").donor.nunique()
    a440_cancers = set(n_split.index[n_split >= 5])  # a440_sc.py: cancers with >= 5 split patients
    s423 = set(a423[a423.split].donor)
    s440 = set(a423[a423.split & a423.cancer.isin(a440_cancers)].donor)
    return pool, a388, s423, s440


# ---- counts of the patients in the A401 pool -----------------------------------------------------------------------------

def _counts(df, donor="donor"):
    """donor x {n_malignant, n_fibroblast, n_endothelial, n_mural} from rows (compartment, n_cells) of tumour compartments."""
    c = df[df.compartment.str.startswith("tumour:")].copy()
    c["k"] = c.compartment.str.replace("tumour:", "", regex=False).replace({"epithelial": "malignant"})
    t = c.groupby([donor, "k"]).n_cells.sum().unstack(fill_value=0)
    for k in ("malignant", *STROMA):
        if k not in t:
            t[k] = 0
    return t[["malignant", *STROMA]].astype(int)


def pool_counts(pool):
    """Counts of every pool patient: donor, compartment and n_cells columns only of the A401 pool frames (A423 cache
    `pool_slim.pkl`; rows with < 50 cells were dropped when the pool was built, so 0 means < 50 or absent)."""
    frames = pd.read_pickle(A401 / "a423" / "cache" / "pool_slim.pkl")[0]
    labs = pd.read_csv(A401 / "a423" / "power" / "label_classes.csv").set_index("source")
    rows = []
    for src, g in pool.groupby("source"):
        want = set(g.donor)
        df = frames[src][["donor", "compartment", "n_cells"]]
        t = _counts(df[df.donor.isin(want)])
        lab = f"{labs.label_class.get(src, '?')}: {labs.basis.get(src, '')}"
        for d in want:
            r = t.loc[d] if d in t.index else pd.Series(0, index=t.columns)
            rows.append(dict(dataset=src, donor=d, **r.to_dict(), label_source=lab.replace("(", "").replace(")", "").replace("'", ""), source_path="A401 pool (a423/cache/pool_slim.pkl)"))
        log(f"pool {src}: {len(want)} patients")
    return pd.DataFrame(rows)


# ---- datasets never in the pool --------------------------------------------------------------------------------------------

def census_unseen(src, drop_diseases=()):
    """Tumour donors of a dropped / unused Census dataset (counts from its prepared parquet)."""
    df = pd.read_parquet(CEN / f"{src}.parquet", columns=["donor", "compartment", "n_cells", "tissue_general", "disease"])
    df = df[df.compartment.str.startswith("tumour:") & df.disease.str.contains("lung|pulmon", case=False, na=False)]
    dis = df.groupby("donor").disease.agg(lambda x: x.value_counts().index[0])
    t = _counts(df)
    lab = "author label (Census malignant)" if (df.compartment == "tumour:malignant").any() else \
        "tumour-sample epithelium (class E, dataset label)"
    import pyarrow.parquet as pq
    nclock = n_clock_present(pq.ParquetFile(CEN / f"{src}.parquet").schema.names)
    out = t.reset_index().assign(n_clock_genes=nclock, dataset=src, histology=dis.reindex(t.index).to_numpy(), label_source=lab,
                                 source_path=str(CEN / f"{src}.parquet"))
    return out


CLOCK14 = ("ARNTL", "CLOCK", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "RORA", "TEF", "CIART")


def n_clock_present(names):
    """How many of the 14 clock genes are columns / variables of a matrix (names only; no values are read)."""
    v = {str(x).upper() for x in names}
    return sum(g in v for g in CLOCK14) + (("BMAL1" in v and "ARNTL" not in v) + 0)


def panel_markers(var_names):
    """MARKERS restricted to the genes of a (gene-filtered) matrix; compartments left without a marker are dropped."""
    from cancer_common.compartments import MARKERS
    v = set(map(str, var_names))
    m = {k: [g for g in genes if g in v] for k, genes in MARKERS.items()}
    return {k: g for k, g in m.items() if g}


def marker_counts(study, h5ad=None):
    """Marker-rule counts per patient of a GEO / scBaseCount study on disk (tumour samples only; units() filters)."""
    import cancer_common.studies as ST
    from clocksync.genes import read_counts
    from cancer_common.compartments import marker_compartments
    if h5ad is None:
        us, _ = ST.units(study)
        us = [u for u in us if u[2] == "tumour"]
        rows = []
        for smp, pat, kind, ld, chem, n in us:
            comp = ld()[3]
            vc = pd.Series(comp).value_counts()
            rows.append(dict(patient=pat, sample=smp, malignant=int(vc.get("epithelial", 0)),
                             **{k: int(vc.get(k, 0)) for k in STROMA}, n_cells=n))
        path = str(ST.GEO / study / f"{study}.h5ad") if study.startswith("GSE") else f"scbc_full/{study}"
    else:  # a226 build (no units() entry): same filters
        a = read_counts(h5ad)
        o = a.obs
        ok = (o.sample_type == "tumour") & (o.treatment != "treated") & ~o.sorting.astype(str).str.contains(r"CD45\+|CD45p", regex=True) \
            & o.patient.astype(str).ne("")  # the filters of studies.units (stromal sorts are CD45-depleted, kept)
        a = a[ok.to_numpy()].copy()
        depth = a.obs.groupby("sample", observed=True).total_umi.median()
        a = a[a.obs["sample"].isin(depth[depth >= 1500].index).to_numpy()].copy()
        comp = marker_compartments(a.X, a.var_names.astype(str).to_numpy(), a.obs.total_umi.to_numpy(float),
                                   markers=panel_markers(a.var_names.astype(str)))
        nclock = n_clock_present(a.var_names)
        d = pd.DataFrame(dict(patient=a.obs.patient.astype(str).to_numpy(), sample=a.obs["sample"].astype(str).to_numpy(), comp=comp))
        rows = [dict(patient=p, sample=s, malignant=int((g.comp == "epithelial").sum()),
                     **{k: int((g.comp == k).sum()) for k in STROMA}, n_cells=len(g)) for (p, s), g in d.groupby(["patient", "sample"])]
        path = str(h5ad)
    if h5ad is None:
        import anndata as ad
        nclock = n_clock_present(ad.read_h5ad(ST.GEO / study / f"{study}.h5ad", backed="r").var_names) if study.startswith("GSE") else 14
    r = pd.DataFrame(rows)
    if r.empty:
        return r
    r = r.groupby("patient")[["malignant", *STROMA, "n_cells"]].sum().reset_index().rename(columns={"patient": "donor"})
    return r.assign(dataset=study, label_source="tumour-sample epithelium (marker rule, class E; no CNV call)", source_path=path,
                    n_clock_genes=nclock)


# ---- same-patient keys across publications ---------------------------------------------------------------------------------------

def patient_key(dataset, donor):
    """Canonical (study, id) of a patient re-published in an atlas; None when the id cannot be matched."""
    pid = str(donor).split("|", 1)[-1]
    if dataset == "GSE131907":
        return f"Kim2020:{pid}"
    if dataset == "GSE148071":
        return f"WuZhou2021:{pid}"
    if dataset.startswith("thesinglecelllungc"):
        for pre, key in (("Kim_Lee_2020_", "Kim2020"), ("Wu_Zhou_2021_", "WuZhou2021")):
            if pid.startswith(pre):
                return f"{key}:{pid[len(pre):]}"
        return f"LuCA:{pid}"
    return f"{dataset}:{pid}"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pool, a388, s423, s440 = seen_sets()
    log(f"pool lung patients {len(pool)}")
    pc = pool_counts(pool).merge(pool[["donor", "source", "cancer"]].rename(columns={"source": "dataset", "cancer": "pool_cancer"}),
                                 on=["dataset", "donor"])
    pc["histology"] = pc.pool_cancer
    # Census histology as labelled
    for src in pc.dataset.unique():
        f = CEN / f"{src.split('|')[0]}_donors.csv"
        if f.exists():
            d = pd.read_csv(f)
            m = d.set_index("donor").disease
            sel = pc.dataset == src
            pc.loc[sel, "histology"] = pc.loc[sel, "donor"].map(m).fillna(pc.loc[sel, "histology"])
    pc["in_pool"] = True

    new = []
    for src in ("anintegratedcellat_9f222629", "amultitissuesingle_b617ee1b"):
        new.append(census_unseen(src))
        log("census", src)
    hist148 = None
    for g in ("GSE333596", "GSE153935", "SRP335254"):
        try:
            new.append(marker_counts(g)); log("marker", g)
        except Exception as e:  # noqa: BLE001
            log(g, "FAILED", repr(e)[:200])
    for g, f in (("GSE183219", DATA / "a226" / "GSE183219" / "GSE183219.h5ad"), ("GSE117570", DATA / "geo" / "GSE117570" / "GSE117570.h5ad")):
        try:
            new.append(marker_counts(g, f)); log("marker", g)
        except Exception as e:  # noqa: BLE001
            log(g, "FAILED", repr(e)[:200])
    nw = pd.concat([n for n in new if len(n)], ignore_index=True)
    nw = nw.rename(columns={"malignant": "malignant"})
    nw["in_pool"] = False
    # histology as labelled by the dataset
    import anndata as ad
    h = {"GSE333596": "lung adenocarcinoma (PROVENANCE title)", "GSE153935": "NSCLC (histology not stated)",
         "GSE183219": "NSCLC (sorted stromal, histology not stated)", "SRP335254": "lung cancer (scBaseCount, histology not stated)"}
    nw["histology"] = nw.apply(lambda r: r.histology if isinstance(r.get("histology"), str) else h.get(r.dataset, ""), axis=1)
    o = ad.read_h5ad(DATA / "geo" / "GSE117570" / "GSE117570.h5ad", backed="r").obs
    dx = o.drop_duplicates("patient").set_index("patient").diagnosis.astype(str)
    sel = nw.dataset == "GSE117570"
    nw.loc[sel, "histology"] = nw.loc[sel, "donor"].map(dx)

    P = pd.concat([pc, nw], ignore_index=True, sort=False)
    P = P.rename(columns={"malignant": "n_malignant", "fibroblast": "n_fibroblast", "endothelial": "n_endothelial", "mural": "n_mural",
                          "donor": "patient_id"})
    P["patient_id"] = P.patient_id.astype(str)
    key = lambda r: r.patient_id if "|" in r.patient_id else f"{r.dataset}|{r.patient_id}"  # noqa: E731
    P["_k"] = P.apply(key, axis=1)
    P["entered_A388"] = P._k.isin(a388)
    P["entered_A401"] = P.in_pool
    P["entered_A423"] = P._k.isin(s423)
    P["entered_A440"] = P._k.isin(s440)
    P["entered_A441"] = P.in_pool & (P.n_malignant >= MIN)
    P["entered_A447"] = P.in_pool
    P["patient_key"] = [patient_key(d, p) for d, p in zip(P.dataset, P.patient_id)]
    seen_keys = set(P.loc[P.in_pool, "patient_key"])
    P["same_patient_as"] = P.groupby("patient_key").dataset.transform(lambda x: ";".join(sorted(set(x))) if x.nunique() > 1 else "")
    P["seen"] = P[[c for c in P if c.startswith("entered_")]].any(axis=1) | P.patient_key.isin(seen_keys)
    P["eligible"] = (P.n_malignant >= MIN) & (P[list(f"n_{k}" for k in STROMA)].max(axis=1) >= MIN)
    hs = P.histology.astype(str)
    nsclc = hs.str.contains("non-small|NSCLC", case=False)
    luad = hs.str.contains("adenocarcinoma|LUAD", case=False) & ~hs.str.contains("squamous", case=False)
    luad |= P.patient_id.str.contains("QianLUAD")  # Qian 2020 LUAD donors (id prefix; Census disease label is 'lung cancer')
    P["histology_group"] = np.select(
        [luad, hs.str.contains("squamous|LUSC", case=False),
         hs.str.contains("small cell lung|SCLC", case=False) & ~nsclc], ["LUAD", "LUSC", "SCLC"], "NSCLC unspecified / mixed / other")
    P.loc[(P.dataset == "GSE148071"), "histology_group"] = "NSCLC unspecified / mixed / other"
    P["note"] = ""
    P.loc[P.dataset.isin(["amultitissuesingle_b617ee1b"]), "note"] = "Qian 2020 donors (LUAD by id prefix), entered A226, not in the six listed amendments; "
    P.loc[P.dataset == "anintegratedcellat_9f222629", "note"] = "HLCA tumour donors (Lambrechts 2018), dropped from A401 as HLCA"
    P.loc[P.dataset == "GSE183219", "note"] = "sorted stromal fraction (CD45-depleted stromal sort): epithelial cells are carry-over, not a tumour sample of cancer cells; "
    P["n_clock_genes"] = P.n_clock_genes.fillna(14).astype(int)  # pool patients: all 14 by construction (A401 drops others)
    P["eligible_strict"] = P.eligible & (P.dataset != "GSE183219") & (P.n_clock_genes == 14)
    P.loc[(P.n_clock_genes < 14), "note"] += "clock genes in matrix: " + P.n_clock_genes.astype(str) + "/14 (gene-filtered matrix; A401 drops such sources); "
    P.loc[P.same_patient_as != "", "note"] += "same patient in " + P.same_patient_as + "; "
    cols = ["dataset", "source_path", "patient_id", "histology", "histology_group", "n_malignant", "n_fibroblast", "n_endothelial",
            "n_mural", "label_source", "entered_A388", "entered_A401", "entered_A423", "entered_A440", "entered_A441", "entered_A447",
            "seen", "eligible", "eligible_strict", "n_clock_genes", "patient_key", "same_patient_as", "note"]
    P = P[cols].sort_values(["dataset", "patient_id"])
    P.to_csv(OUT / "patients.csv", index=False)

    # one row per dataset (unique patients: a patient re-published in an atlas counts once, in the pooled row below)
    def agg(g):
        return pd.Series(dict(n_patients=len(g), n_with_malignant=int((g.n_malignant >= MIN).sum()),
                              n_with_stroma=int((g[["n_fibroblast", "n_endothelial", "n_mural"]].max(axis=1) >= MIN).sum()),
                              n_seen=int(g.seen.sum()), n_unseen=int((~g.seen).sum()),
                              n_unseen_eligible=int((~g.seen & g.eligible).sum()),
                              n_unseen_eligible_strict=int((~g.seen & g.eligible_strict).sum()),
                              n_unseen_eligible_LUAD=int((~g.seen & g.eligible & (g.histology_group == "LUAD")).sum()),
                              n_unseen_eligible_NSCLC_other=int((~g.seen & g.eligible & (g.histology_group == "NSCLC unspecified / mixed / other")).sum()),
                              n_seen_LUAD_label=int((g.seen & (g.histology_group == "LUAD")).sum()),
                              histologies="; ".join(f"{k}:{v}" for k, v in g.histology_group.value_counts().items()),
                              malignancy_label=g.label_source.iloc[0]))
    D = P.groupby("dataset").apply(agg).reset_index()
    D.to_csv(OUT / "datasets.csv", index=False)
    log("\n" + D.to_string(index=False))
    u = P[~P.seen & P.eligible]
    log(f"unseen eligible patients: {len(u)} (LUAD-labelled {int((u.histology_group == 'LUAD').sum())}); unique keys {u.patient_key.nunique()}")
    log(f"seen unique patients (patient_key): {P[P.seen].patient_key.nunique()} of {int(P.seen.sum())} rows")


if __name__ == "__main__":
    main()
