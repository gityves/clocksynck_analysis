"""A527 inventory: which local sources hold, per donor, healthy epithelium + fibroblast + endothelium + mural cells.

Counts and metadata only (donor, compartment, n_cells, disease flags): no gene column is ever read. Run with
`python -I inventory.py`. Writes ../sources_long.csv (one row per source x epithelial label) and ../a524_patients.csv.
Thresholds as A524 / A513 inputs: pseudobulk >= 50 cells (A401 MIN_CELLS); a design needs >= 10 donors with both arms.
"""
import glob
import os
import re
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

REPO = Path("/home/maxine/Documents/paychere/scCircadianOverview")
EXP = REPO / "paper/exploratory"
DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
LEG = Path("/home/maxine/Documents/paychere/scCircadianCancer/outputs/studies")
OUT = EXP / "A527_cell_of_origin/inventory"
MIN_CELLS = 50
E3 = EXP / "A470_compass_port_check/output/e3_frames"
SPLIT = EXP / "A401_cancer_timekeeping/output/a423/cache"


def norm(x):
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


def rd(f, cols):
    s = pq.read_schema(f).names
    return pq.read_table(f, columns=[c for c in cols if c in s]).to_pandas()


# ---------------- A524 cancer cohort patients (epi_high + fibroblast), key (source, nid) ---------------------
def a524_patients():
    hi = pd.concat([rd(f, ["donor", "compartment"]) for f in sorted(SPLIT.glob("split_*.parquet"))])
    hi = set(hi[hi.compartment == "tumour:epi_high"].donor)
    out = []
    for f in sorted(E3.glob("*.parquet")):
        t = rd(f, ["donor", "compartment", "n_cells"])
        fib = set(t[t.compartment == "tumour:fibroblast"].donor)
        for d in hi & set(t.donor):
            out.append(dict(cancer=f.stem, donor=d, fib=d in fib))
    o = pd.DataFrame(out)
    o["source"] = o.donor.str.split("|").str[0]
    o["nid"] = o.donor.str.split("|", n=1).str[1].map(norm)
    return o


A = a524_patients()
A.to_csv(OUT / "a524_patients.csv", index=False)
A524 = {(r.source, r.nid): r.cancer for r in A[A.fib].itertuples()}
print("A524 patients (epi_high + fibroblast) per cancer:", A[A.fib].groupby("cancer").size().to_dict())

FAM = ["epi", "fib", "endo", "mural"]


def summarise(cnt: pd.DataFrame, meta: dict, rows: list, epi_label="epithelial"):
    """cnt: donor-indexed, columns FAM = cells in the family (0 / NaN = absent). One row per call."""
    ok = {f: cnt[f].fillna(0) >= MIN_CELLS for f in FAM}
    all4 = ok["epi"] & ok["fib"] & ok["endo"] & ok["mural"]
    r = dict(meta, epithelial_label=epi_label,
             n_donors_epi=int(ok["epi"].sum()), n_donors_fib=int(ok["fib"].sum()),
             n_donors_endo=int(ok["endo"].sum()), n_donors_mural=int(ok["mural"].sum()),
             n_donors_with_all_four=int(all4.sum()),
             n_epi_fib_endo=int((ok["epi"] & ok["fib"] & ok["endo"]).sum()),
             n_epi_fib_mural=int((ok["epi"] & ok["fib"] & ok["mural"]).sum()),
             n_donors_epi_fib_only=int((ok["epi"] & ok["fib"]).sum()),
             **{f"median_cells_{f}": (float(cnt.loc[ok[f], f].median()) if ok[f].any() else float("nan")) for f in FAM})
    if "keys" in meta:
        pass
    rows.append(r)
    return all4, ok


rows = []

# ---------------- 1. adjacent normal of cancer cohorts ----------------------------------------------------------
def legacy_tables():
    """(study, kind, df[donor, compartment, n_cells]) of every tumour cohort with adjacent-normal rows."""
    out = {}
    for f in sorted(LEG.glob("*_pseudobulk.csv")):
        st = f.name.replace("_pseudobulk.csv", "")
        if "_cnv" in st:
            continue
        d = pd.read_csv(f, usecols=lambda c: c in ("resection", "donor", "compartment", "n_cells", "stratum"))
        d = d.rename(columns={d.columns[0]: "donor"})
        out[st] = ("legacy csv " + str(f), d)
    for f in sorted((EXP / "A149_paired_tumour_normal/output/pb").glob("*.parquet")):
        out[f.stem] = ("A149 pb " + str(f), rd(f, ["donor", "compartment", "n_cells", "stratum"]))
    for f in sorted((EXP / "A226_stroma_pairing_confirm/output/pb").glob("*.parquet")):
        if not f.stem.endswith("_sens"):
            out[f.stem] = ("A226 pb " + str(f), rd(f, ["donor", "compartment", "n_cells", "stratum"]))
    return out


E3D = pd.read_csv(E3 / "donors.csv")
S2C = E3D.groupby("source").cancer.agg(lambda x: x.mode().iloc[0]).to_dict()
U = pd.read_csv(EXP / "A149_paired_tumour_normal/output/units.csv")
NAME2C = {"breast": "BRCA", "colorectal": "COAD", "liver": "LIHC", "prostate": "PRAD", "thyroid": "THCA", "bladder": "BLCA",
          "esophageal": "ESCA", "gastric": "STAD", "pancreatic": "PAAD", "ovarian": "OV", "cervical": "CESC",
          "head and neck": "HNSC", "kidney": "KIRC", "lung": "lung", "skin": "SKCM"}
U2C = {r.study: NAME2C.get(r.cancer, r.cancer) for r in U.itertuples()}
U2C.update({"GSE155109": "BRCA", "GSE183219": "COAD", "GSE308103": "LUAD", "OPSCC_b6b5ea88": "HNSC", "RCC_5af90777": "KIRC",
            "Qian2020_CRC": "COAD", "Qian2020_LUAD": "LUAD"})
SKIP = {"GSE178341_x"}
long_adj = []
for st, (path, d) in legacy_tables().items():
    d = d[d.n_cells >= MIN_CELLS]
    a = d[d.compartment.str.startswith("adjacent_normal:")].copy()
    if a.empty:
        continue
    a["fam"] = a.compartment.str.split(":").str[1].map({"epithelial": "epi", "fibroblast": "fib", "endothelial": "endo", "mural": "mural"})
    a = a.dropna(subset=["fam"])
    cnt = a.pivot_table(index="donor", columns="fam", values="n_cells", aggfunc="sum").reindex(columns=FAM)
    canc = S2C.get(st) or U2C.get(st, "unknown")
    keys = [(st, norm(x)) for x in cnt.index]
    cnt["same"] = [k in A524 for k in keys]
    meta = dict(cancer=canc, organ=canc, source=f"{st} [{path}]", sample_type="adjacent normal", assay="strata: " + ";".join(sorted(map(str, set(d.stratum))))[:80] if "stratum" in d else "see source",
                src=st)
    all4, ok = summarise(cnt, meta, rows)
    rows[-1]["n_same_patients_as_A524_all_four"] = int((all4 & cnt.same).sum())
    rows[-1]["n_same_patients_as_A524_epi_fib"] = int((ok["epi"] & ok["fib"] & cnt.same).sum())
    rows[-1]["epithelial_label"] = "adjacent_normal:epithelial (A149 class label: Census/author epithelial types, not malignant)"
    rows[-1]["family_key"] = "adj"

# Census tumour datasets with an adjacent-normal sample (donor tables with per-compartment cell counts)
excl = set(pd.read_csv(E3 / "pool/excluded.csv").source)
CXG = DATA / "cellxgene_tumour_a401"
for f in sorted(CXG.glob("*_donors.csv")):
    src = f.name[:-len("_donors.csv")]
    d0 = pd.read_csv(f)
    d0 = d0[d0.has_normal]
    for tc, d in d0.groupby(d0.tcga.fillna("?")):
        g = lambda k: d[f"n_adjacent_normal:{k}"] if f"n_adjacent_normal:{k}" in d else pd.Series(float("nan"), index=d.index)  # noqa: E731
        cnt = pd.DataFrame({"epi": g("epithelial"), "fib": g("fibroblast"), "endo": g("endothelial"), "mural": g("mural")})
        cnt.index = d.donor.values
        keys = [(src, norm(x)) for x in d.donor_id]
        cnt["same"] = [k in A524 for k in keys]
        ex = dict(pd.read_csv(E3 / "pool/excluded.csv").values).get(src)
        meta = dict(cancer=str(tc), organ=";".join(sorted(set(d.tissue)))[:60], source=f"{src} [{f}]" + (f" EXCLUDED from A524 pool: {ex}" if ex else ""),
                    sample_type="adjacent normal (Census tumour dataset)", assay=";".join(sorted(set(d.assay)))[:50], src=src)
        all4, ok = summarise(cnt, meta, rows)
        rows[-1]["n_same_patients_as_A524_all_four"] = int((all4 & cnt.same).sum())
        rows[-1]["n_same_patients_as_A524_epi_fib"] = int((ok["epi"] & ok["fib"] & cnt.same).sum())
        rows[-1]["family_key"] = "adj"

# ---------------- 2. healthy donors: Census pulls (A429 / A442) -------------------------------------------------
EPI = {
    "colon": ["goblet", "transit amplifying", "epithelial cell", "crypt stem", "absorptive", "enterocyte", "stem cell", "colonocyte",
              "BEST4+ enterocyte", "BEST4+ colonocyte", "paneth cell"],
    "kidney": ["proximal tubule", "CD principal", "TAL", "CD intercalated", "DCT", "connecting tubule", "podocyte"],
    "liver": ["hepatocyte CL", "hepatocyte PP", "hepatocyte MZ"],
    "lung": ["AT2", "AT1", "ciliated", "club cell", "basal", "secretory", "epithelial cell of lower respiratory tract", "epithelial cell"],
    "breast": ["luminal epithelial cell of mammary gland", "luminal adaptive secretory precursor cell of mammary gland",
               "luminal hormone-sensing cell of mammary gland", "mammary gland epithelial cell", "basal-myoepithelial"],
    "pancreas": ["pancreatic ductal cell", "pancreatic acinar cell"],
    "small_intestine": ["enterocyte", "goblet", "stem cell", "epithelial cell", "paneth cell"],
    "heart": [], "adipose": [], "muscle": [],
}
FIBS = ["fibroblast", "alveolar adventitial fibroblast", "alveolar type 1 fibroblast cell", "pancreatic stellate cell"]
MURALS = ["pericyte", "smooth muscle cell", "mural cell", "vascular associated smooth muscle cell", "perivascular cell"]
ENDO = lambda c: (("endothelial" in c) or c.endswith(" EC") or c == "EC") and "lymph" not in c  # noqa: E731
ORG_TIS = {"colon": ("colorectum / colon", ["COAD"]), "lung": ("lung", ["LUAD", "lung_mixed"]), "breast": ("breast", ["BRCA"]),
           "pancreas": ("pancreas", ["PAAD"]), "kidney": ("kidney", ["KIRC"]), "liver": ("liver", ["LIHC"]),
           "small_intestine": ("small intestine", []), "heart": ("heart", []), "adipose": ("adipose", []), "muscle": ("muscle", [])}


def assays(b):
    r = rd(DATA / "cells" / f"{b}_celltype_map" / "request.parquet", ["dataset_id", "donor_id", "assay", "organ"]).drop_duplicates(
        ["dataset_id", "donor_id", "organ"])
    return {o: "; ".join(f"{a}: {n}" for a, n in g.assay.value_counts().items()) + " donors" for o, g in r.groupby("organ")}


def census():
    for b in ("a429", "a442"):
        AS = assays(b)
        for f in sorted((DATA / "cells" / f"{b}_celltype_map").glob("pseudobulk_*.parquet")):
            if "_a437" in f.name:
                continue
            org = f.stem.replace("pseudobulk_", "")
            t = rd(f, ["donor", "compartment", "n_cells"])
            t = t[t.n_cells >= MIN_CELLS]
            c = t.compartment

            def fam(names=None, fn=None):
                m = c.isin(names) if names is not None else c.map(fn)
                return t[m].groupby("donor").n_cells.sum()
            fib, mur, end = fam(FIBS), fam(MURALS), fam(fn=ENDO)
            labs = {"ANY epithelial label": EPI[org]}
            for l in EPI[org]:
                labs[l] = [l]
            for lab, names in labs.items():
                if not names:
                    continue
                epi = fam(names)
                if lab != "ANY epithelial label" and epi.size < 10:
                    continue
                cnt = pd.DataFrame({"epi": epi, "fib": fib, "endo": end, "mural": mur}).reindex(
                    sorted(set(t.donor)))
                meta = dict(cancer="/".join(ORG_TIS[org][1]) or "-", organ=ORG_TIS[org][0],
                            source=f"CELLxGENE Census 2025-11-08 normal adult, {b} pseudobulk [{f}]",
                            sample_type="healthy donor", assay="Census, majority assay per donor: " + AS.get(org, ""), src=f"census_{b}")
                all4, _ = summarise(cnt, meta, rows, epi_label=lab)
                rows[-1]["n_all_four_pooled_ids"] = int((all4 & pd.Series(cnt.index.str.contains("pooled"), index=cnt.index)).sum())
                rows[-1]["family_key"] = "healthy"
                rows[-1]["n_same_patients_as_A524_all_four"] = 0
                rows[-1]["n_same_patients_as_A524_epi_fib"] = 0


census()

# ---------------- 3. other healthy standard tables --------------------------------------------------------------
STD = {  # file: (organ, cancers, epi names, fib names, endo names, mural names)
    "organ_breast": ("breast", "BRCA", ["breast:epithelial"], ["breast:fibroblast_stromal"], ["breast:endothelial"], ["breast:mural_smooth_muscle"]),
    "organ_colon": ("colon", "COAD", ["colon:epithelial"], ["colon:fibroblast_stromal"], ["colon:endothelial"], []),
    "kong_colon": ("colon", "COAD", ["colon:epithelial"], ["colon:fibroblast_stromal"], ["colon:endothelial"], []),
    "organ_ileum": ("ileum", "-", ["ileum:epithelial"], ["ileum:fibroblast_stromal"], ["ileum:endothelial"], ["ileum:mural_smooth_muscle"]),
    "organ_adipose": ("adipose", "-", [], ["adipose:fibroblast_stromal"], ["adipose:endothelial"], ["adipose:mural_smooth_muscle"]),
    "lung_hlca": ("lung", "LUAD/lung_mixed", ["lung:AT2"], ["lung:fibroblast"], ["lung:EC_capillary", "lung:EC_arterial", "lung:EC_venous"], ["lung:smooth_muscle"]),
    "lung_natri_control": ("lung", "LUAD/lung_mixed", ["lung:AT2"], ["lung:fibroblast"], ["lung:EC_capillary", "lung:EC_arterial", "lung:EC_venous"], ["lung:smooth_muscle"]),
    "kidney_sc": ("kidney", "KIRC", ["kidney:proximal_tubule"], ["kidney:interstitial"], ["kidney:endothelial"], []),
    "ibd_rectum": ("rectum", "COAD/READ", ["rectum:colonocyte", "rectum:enterocyte", "rectum:stem", "rectum:secretory"], ["rectum:stromal"], ["rectum:endothelial"], []),
    "tabula_sapiens": ("multi-organ (14 donors)", "-", [], [], [], []),
}
for fn, (org, canc, epi, fib, endo, mur) in STD.items():
    f = DATA / "pseudobulk" / f"{fn}.parquet"
    dn = pd.read_parquet(DATA / "pseudobulk" / f"{fn}_donors.parquet")
    t = rd(f, ["donor", "compartment", "n_cells"])
    t["donor"] = t.donor.astype(str)
    dn.index = dn.index.astype(str)
    t = t[t.n_cells >= MIN_CELLS]
    if fn == "tabula_sapiens":
        for o in ["bladder organ", "exocrine gland", "respiratory system", "small intestine", "heart", "musculature", "adipose tissue", "endocrine gland"]:
            g = lambda s: [f"{o}:{x}" for x in s]  # noqa: E731
            e_, f_, n_, m_ = g(["epithelial"]), g(["fibroblast_stromal"]), g(["endothelial"]), g(["mural_smooth_muscle"])
            cnt = pd.DataFrame({k: t[t.compartment.isin(v)].groupby("donor").n_cells.sum() for k, v in
                                zip(FAM, (e_, f_, n_, m_))}).reindex(sorted(set(t.donor)))
            if cnt.fillna(0).max().max() == 0:
                continue
            meta = dict(cancer="-", organ=f"Tabula Sapiens: {o}", source=f"pseudobulk/tabula_sapiens.parquet [{f}]", sample_type="healthy donor (all healthy)",
                        assay="10x + Smart-seq2", src="tabula_sapiens")
            summarise(cnt, meta, rows, epi_label="epithelial"); rows[-1]["family_key"] = "healthy"
            rows[-1]["n_same_patients_as_A524_all_four"] = 0; rows[-1]["n_same_patients_as_A524_epi_fib"] = 0
        continue
    healthy = dn.index[dn.healthy.astype(bool)] if "healthy" in dn else dn.index
    dis = ";".join(sorted(set(dn.disease.astype(str)))) if "disease" in dn else ""
    for label, keep, st_ in (("healthy donors only", set(healthy), "healthy donor"), ("all donors in table", set(dn.index), f"donors with disease field: {dis}")):
        if label == "all donors in table" and set(healthy) == set(dn.index):
            continue
        tt = t[t.donor.isin(keep)]
        cnt = pd.DataFrame({k: tt[tt.compartment.isin(v)].groupby("donor").n_cells.sum() for k, v in zip(FAM, (epi, fib, endo, mur))}).reindex(
            sorted(set(tt.donor)))
        meta = dict(cancer=canc, organ=org, source=f"pseudobulk/{fn}.parquet [{f}] ({label})", sample_type=st_, assay="see source table", src=fn)
        summarise(cnt, meta, rows, epi_label=",".join(epi) or "none")
        rows[-1]["family_key"] = "healthy"
        rows[-1]["n_same_patients_as_A524_all_four"] = 0; rows[-1]["n_same_patients_as_A524_epi_fib"] = 0

R = pd.DataFrame(rows)
R.to_csv(OUT / "sources_long.csv", index=False)
print(R.groupby("family_key").size())
