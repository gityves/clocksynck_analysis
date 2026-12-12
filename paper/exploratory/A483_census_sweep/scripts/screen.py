"""Census sweep, steps 2-3 (metadata only, BLIND: no expression is read): eligible disease designs of the CELLxGENE
Census and their predicted coupling detection limit.

Step 2, eligibility (within one dataset and each donor's majority assay):
- cell types -> Census-wide classes (`organ.COARSE`), compartment = tissue_general:class; classes that compass `auto`
  never uses as anchors (progenitor, erythroid, melanocyte) are dropped;
- a donor's arm = its disease label(s); donors carrying both a disease and "normal" are counted as paired;
- a compartment is readable in an arm with >= 15 donors of >= 50 cells; a design needs >= 3 readable compartments
  (two anchors and a target);
- cancer labels and datasets already used in the project are excluded (listed, not dropped silently).
Step 3, rank: coupling limit at the A479 scan level ~ k_class / sqrt(harmonic donors per arm), k_class the median of
mde_coupling_scan * sqrt(n_h) over A479 compartments of that class (2.82 overall); volume and offset are flagged
reachable only when n_h >= 76 (the 5 % most favourable A479 constants, 5.5 and 8.9, against 0.63 and 1.0 h).
Cross-dataset tier (descriptive): disease arms without >= 15 in-dataset controls, with the healthy donors of the same
tissue_general and assay elsewhere in Census.

    python screen.py      (env sccc; reads output/census_groups.parquet)
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "common/datasets/_atlas"))
sys.path.insert(0, str(ROOT))
import census as C  # noqa: E402
from organ import COARSE  # noqa: E402

DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
A479 = ROOT / "exploratory/A479_disease_scan/output/power.csv"
MIN_CELLS, MIN_DONORS, MIN_COMP, NH_SLOW = 50, 15, 3, 76
YARD = 0.32
NO_ANCHOR = {"progenitor", "erythroid", "melanocyte"}
CANCER = re.compile(r"carcinoma|cancer|tumou?r|neoplasm|leukemia|lymphoma|melanoma|glioma|blastoma|sarcoma|adenoma|"
                    r"myeloma|mesothelioma|malignant", re.I)
UUID = re.compile(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}")
# A479 classes -> Census-wide classes (k constants)
K_MAP = {"plasma": ["plasma"], "B": ["B"], "CD4_T": ["CD4_T"], "CD8_T": ["CD8_T"], "Treg": ["Treg"],
         "T_other": ["T_other", "T"], "NK": ["NK"], "ILC": ["NK_ILC"], "monocyte": ["monocyte"],
         "macrophage_DC": ["macrophage_DC", "myeloid", "macrophage", "DC"], "mast": ["mast"],
         "granulocyte": ["neutrophil"], "endothelial": ["endothelial", "EC_capillary", "EC_venous"],
         "mural_smooth_muscle": ["mural", "pericyte", "smooth_muscle"],
         "fibroblast_stromal": ["fibroblast", "fibroblast_stromal", "stromal", "stellate"],
         "muscle": ["cardiomyocyte"], "adipocyte": ["adipocyte"], "glia_neuron": ["neuron"],
         "epithelial": ["epithelial", "enterocyte", "colonocyte", "secretory", "stem", "keratinocyte", "AT2", "basal",
                        "hepatocyte", "acinar", "ductal", "cholangiocyte"]}


def used_ids() -> set:
    """Census dataset ids already read by the project: ids in code and provenance, plus atlas pseudobulk obs."""
    ids = set()
    for root in (ROOT / "common", ROOT / "exploratory"):
        for p in root.rglob("*.py"):
            ids |= set(UUID.findall(p.read_text(errors="ignore")))
    for p in DATA.glob("*/PROVENANCE.md"):
        ids |= set(UUID.findall(p.read_text(errors="ignore")))
    for p in DATA.glob("*/*/PROVENANCE.md"):
        ids |= set(UUID.findall(p.read_text(errors="ignore")))
    for p in DATA.glob("atlas/*/pseudobulk.h5ad"):
        with h5py.File(p, "r") as f:
            o = f["obs"]
            for key in ("dataset_id", "dataset"):
                if key in o:
                    g = o[key]
                    vals = g["categories"][:] if isinstance(g, h5py.Group) else g[:]
                    ids |= {v.decode() if isinstance(v, bytes) else str(v) for v in vals if UUID.fullmatch(
                        v.decode() if isinstance(v, bytes) else str(v))}
    return ids


def k_constants() -> dict:
    p = pd.read_csv(A479)
    p = p[p.route == "groups"].copy()
    ab = p.n.str.split("/", expand=True).astype(float)
    p["k"] = p.mde_coupling_scan * np.sqrt(2 / (1 / ab[0] + 1 / ab[1]))
    p["cls"] = p.compartment.str.split(":").str[-1]
    overall = float(p.k.median())
    return {c: float(p[p.cls.isin(v)].k.median()) if p.cls.isin(v).any() else overall for c, v in K_MAP.items()}, overall


def main():
    G = pd.read_parquet(OUT / "census_groups.parquet")
    ds = pd.read_csv(OUT / "census_datasets.csv")
    G["cls"] = C.classify(G.cell_type.astype(str), COARSE)
    G = G[G.cls.notna() & ~G.cls.isin(NO_ANCHOR)].copy()
    G["donor"] = G.dataset_id.astype(str) + ":" + G.donor_id.astype(str)
    G["comp"] = G.tissue_general.astype(str) + ":" + G.cls
    # majority assay per donor (cells over all its groups)
    a = G.groupby(["donor", "assay"], observed=True).n_cells.sum().reset_index()
    maj = a.sort_values("n_cells").groupby("donor").tail(1).set_index("donor").assay
    G = G[G.assay.astype(str).to_numpy() == maj.reindex(G.donor).astype(str).to_numpy()]
    used = used_ids()
    kc, k0 = k_constants()

    # donor x disease x compartment cell counts
    P = G.groupby(["dataset_id", "donor", "disease", "comp"], observed=True).n_cells.sum().reset_index()
    P["dataset_id"] = P.dataset_id.astype(str)
    P["disease"] = P.disease.astype(str)
    lab = P.groupby("donor").disease.agg(lambda s: frozenset(s))
    rows, cross = [], []
    for did, D in P.groupby("dataset_id"):
        dis = sorted(set(D.disease) - {"normal"})
        R = D[D.n_cells >= MIN_CELLS]
        ctrl = R[R.disease == "normal"].groupby("comp").donor.nunique()
        for d in dis:
            case = R[R.disease == d].groupby("comp").donor.nunique()
            both = pd.concat([ctrl.rename("control"), case.rename("case")], axis=1).fillna(0)
            ok = both[(both.control >= MIN_DONORS) & (both.case >= MIN_DONORS)]
            n_case = D[D.disease == d].donor.nunique()
            paired = int(sum(1 for x in D[D.disease == d].donor.unique() if "normal" in lab[x]))
            base = dict(dataset_id=did, disease=d, cancer=bool(CANCER.search(d)), used=did in used,
                        donors_case=n_case, donors_control=int(D[D.disease == "normal"].donor.nunique()),
                        paired_donors=paired)
            if len(ok) >= MIN_COMP:
                nh = 2 / (1 / ok.control + 1 / ok.case)
                cls = ok.index.str.split(":").str[-1]
                lim = pd.Series([kc.get(c, k0) for c in cls], index=ok.index) / np.sqrt(nh)
                best = lim.idxmin()
                rows.append(dict(base, compartments=len(ok), tissues=",".join(sorted({c.split(":")[0] for c in ok.index})),
                                 nh_median=float(nh.median()), nh_max=float(nh.max()),
                                 best_compartment=best, best_coupling_limit=float(lim.min()),
                                 n_meeting_coupling=int((lim <= YARD).sum()),
                                 volume_offset_reachable=bool(nh.max() >= NH_SLOW),
                                 readable=";".join(f"{c}({int(ok.control[c])}/{int(ok.case[c])})" for c in ok.index)))
            elif case.ge(MIN_DONORS).sum() >= MIN_COMP and not CANCER.search(d):
                cross.append(dict(base, case_compartments=int(case.ge(MIN_DONORS).sum()),
                                  tissues=",".join(sorted({c.split(":")[0] for c in case.index[case >= MIN_DONORS]}))))
    E = pd.DataFrame(rows)
    meta = ds.set_index("dataset_id")[["collection_name", "dataset_title"]]
    E = E.join(meta, on="dataset_id").sort_values("best_coupling_limit")
    E.to_csv(OUT / "eligible_designs.csv", index=False)
    X = pd.DataFrame(cross)
    if len(X):
        X = X.join(meta, on="dataset_id")
        hc = (P[(P.disease == "normal") & (P.n_cells >= MIN_CELLS)].assign(t=lambda x: x.comp.str.split(":").str[0])
              .groupby("t").donor.nunique())
        X["healthy_elsewhere_same_tissue"] = X.tissues.map(lambda s: int(min(hc.get(t, 0) for t in s.split(","))))
        X.sort_values("donors_case", ascending=False).to_csv(OUT / "cross_dataset_tier.csv", index=False)
    new = E[~E.cancer & ~E.used]
    pd.set_option("display.width", 250, "display.max_colwidth", 60)
    print(f"eligible designs: {len(E)} (cancer {int(E.cancer.sum())}, already used {int(E.used.sum())}, new {len(new)})")
    print(f"meeting the coupling yardstick (predicted, median k): {int((new.best_coupling_limit <= YARD).sum())} new")
    print(new[["collection_name", "disease", "donors_control", "donors_case", "paired_donors", "compartments",
               "best_compartment", "best_coupling_limit", "n_meeting_coupling", "volume_offset_reachable"]]
          .head(40).round(3).to_string(index=False))
    print(f"cross-dataset tier: {len(X)} disease arms")


if __name__ == "__main__":
    main()
