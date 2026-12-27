"""Scout (2026-12-28): people per organ, GTEx (the human part of A628) against the untimed single-cell atlases and patient series.

Single cell: people with at least one supporting cell type (fibroblasts and relatives, endothelium, smooth muscle and mural cells, macrophages) of >= 30 cells and
>= 1e5 molecules. Overlapping studies are matched by donor name, so a person in two collections under two names counts twice. Bulk biopsies: `A619_sharper_reading/output/
subpools.csv` (6,332 patients + 4,498 controls in 120 cohorts, 980 of them the same person twice).

    python people.py      # ../output/people_per_organ.csv (counts only)
"""
import re
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "A628_louder_organs/scripts"))
import loud  # noqa: E402, F401  (sets the paths)
import pandas as pd  # noqa: E402
import power628 as P  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATA  # noqa: E402

FILES = {"breast": ["a610_cache/breast_HBCA", "a610_cache/breast_Kumar"], "colon": ["a610_cache/colon_CRC", "a610_cache/colon_Kong"], "endometrium": ["pseudobulk/endometrium_genome"],
         "eye": ["a610_cache/eye"], "optic nerve": ["a610_cache/optic_nerve"], "heart": ["pseudobulk/heart_dcm_healthy_genome", "pseudobulk/heart_myocarditis_genome"],
         "ileum": ["pseudobulk/ibd_ileum_genome", "a610_cache/ileum_Kong"], "kidney": ["pseudobulk/kidney_sc_genome"], "liver": ["pseudobulk/masld_pooled_genome", "a610_cache/liver_Xu"],
         "lung": ["pseudobulk/hlca_fibrotic_genome", "pseudobulk/lung_natri_genome"], "muscle": ["a626_cache/muscle"], "fat": ["a626_cache/subcutaneous_fat", "a626_cache/visceral_fat"],
         "skin": ["a626_cache/skin"], "artery": ["a626_cache/artery"], "islets": ["pseudobulk/islets_genome"]}
SUPPORTING = re.compile(r"fibro|stromal|stellate|interstitial|endotheli|EC_|vascular|mural|smooth|pericyte|macroph|myeloid|kupffer", re.I)


def single_cell(files):
    people = set()
    for f in files:
        cell = "cell" if f.startswith("a626") else "compartment"
        t = pd.read_parquet(DATA / f"{f}.parquet", columns=["donor", cell, "n_cells", "depth"])
        t = t[(t.n_cells >= 30) & (t.depth >= 1e5) & t[cell].astype(str).str.contains(SUPPORTING)]
        people |= set(t.donor.astype(str).str.split(r"483747|:|\|", regex=True).str[-1])
    return len(people)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(4)
    G, _ = P.load("gtex")
    n = pd.DataFrame([dict(group=k, organ=o, tissue=t.info["tissue"], people=len(set(t.person))) for k, g in G.items() for t, o in zip(g.P.t, g.organ)])
    gtex = n.groupby(["organ", "tissue"]).people.sum().groupby("organ").max()          # largest tissue of the organ, both manners of death
    r = pd.concat([pd.DataFrame(dict(source="GTEx", organ=gtex.index, people=gtex.to_numpy())),
                   pd.DataFrame([dict(source="single cell", organ=o, people=single_cell(f)) for o, f in FILES.items()])])
    r.to_csv(HERE.parents[1] / "output/people_per_organ.csv", index=False)
    print(r.to_string(index=False))
    print("GTEx donors in all:", len({p for g in G.values() for t in g.P.t for p in t.person}))
    print(r.groupby("source").people.agg(["size", "sum", "median", "min", "max"]).to_string())
