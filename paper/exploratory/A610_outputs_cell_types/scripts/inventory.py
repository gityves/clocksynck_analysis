"""A610, before registration: healthy donors per organ and cell type in every genome-wide atlas, and persons present in two atlases.
No clock state, no rhythm, no gene-gene relation is read. Donor-level output stays in the scratch cache.

    python inventory.py      # ../output/{inventory,overlap}.csv, tables cached in $SCCC_DATA/a610_cache
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER / "exploratory/A607_own_or_other_cells/scripts"), str(PAPER / "results/figure_2/scripts/gene_rhythms"), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import _shared as S  # noqa: E402
import a607 as M  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import data  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT, CACHE = HERE.parents[1] / "output", DATA / "a610_cache"
META = {"donor", "compartment", "stratum", "n_cells", "depth"}
healthy = lambda d: d.healthy.astype(bool) if "healthy" in d else pd.Series(True, d.index)      # noqa: E731
ATLAS = {                                                                            # name: (organ, table, healthy donors)
    "lung HLCA": ("lung", "lung_hlca_genome", healthy), "lung Natri": ("lung", "lung_natri_genome", M.ATLASES["lung"][2]),
    "heart global": ("heart", "heart_global_genome", healthy), "heart DCM": ("heart", "heart_dcm_healthy_genome", M.ATLASES["heart"][2]),
    "breast Kumar": ("breast", "organ_breast_genome", healthy), "breast HBCA": ("breast", "breast_hbca_genome", healthy),
    "liver Xu": ("liver", "liver_xu_genome", healthy), "liver MASLD": ("liver", "masld_pooled_genome", M.ATLASES["liver"][2]),
    "colon CRC": ("colon", "organ_colon_genome", healthy), "colon Kong": ("colon", "kong_colon_genome", healthy),
    "ileum Kong": ("ileum", "kong_ileum_genome", healthy), "ileum IBD": ("ileum", "ibd_ileum_genome", M.ATLASES["ileum"][2]),
    "kidney": ("kidney", "kidney_sc_genome", M.ATLASES["kidney"][2]), "muscle": ("muscle", "organ_muscle_genome", healthy),
    "fat": ("fat", "organ_adipose_genome", healthy), "skin": ("skin", "skin_ganier_genome", healthy),
    "endometrium": ("endometrium", "endometrium_genome", M.ATLASES["endometrium"][2]), "eye": ("eye", "organ_eye_anterior_genome", healthy),
    "optic nerve": ("optic nerve", "organ_optic_nerve_genome", healthy),
    "brain MSSM": ("brain", "psychad_mssm_genome", healthy), "brain HBCC": ("brain", "psychad_hbcc_genome", healthy),
}


def table(name):
    """Healthy donors x cell type, all genes; cached."""
    f = CACHE / f"{name.replace(' ', '_')}.parquet"
    if not f.exists():
        CACHE.mkdir(exist_ok=True)
        _, t, keep = ATLAS[name]
        try:
            pb, d = data.load(t)
        except Exception:                                                              # not stored: build from the public group pseudobulks
            S._patch_census()
            pb, d = data._builder(t).build()
        d.index = d.index.astype(str)
        pb = pb[pb.donor.astype(str).isin(d.index[keep(d)])].copy()
        pb["donor"], pb["compartment"] = pb.donor.astype(str), pb.compartment.astype(str)
        if "stratum" not in pb:
            pb["stratum"] = ""
        for c, v in (("age", pd.to_numeric(d.age, errors="coerce") if "age" in d else None), ("sex", d.sex.astype(str).str[0].str.lower().map({"m": 1.0, "f": 0.0}) if "sex" in d else None)):
            if v is not None:
                pb["cov_" + c] = pb.donor.map(v[~v.index.duplicated()]).astype(float)
        pb = pb.reset_index(drop=True)
        pb["stratum"] = pb.stratum.astype(str)
        pb.to_parquet(f)
    return pd.read_parquet(f)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    limit_threads(4)
    OUT.mkdir(exist_ok=True)
    rows, prof = [], {}
    for a, (organ, *_) in ATLAS.items():
        try:
            t = table(a)
        except Exception as e:                                                        # reported, not hidden
            print(a, "FAILED", type(e).__name__, str(e)[:200], flush=True)
            continue
        t = t[(t.n_cells >= 50) & (t.depth >= 2e5)]
        for k, q in t.groupby("compartment"):
            rows.append(dict(atlas=a, organ=organ, cell=k, donors=q.donor.nunique(), rows=len(q), strata=q.stratum.nunique(), median_depth=q.depth.median(), median_cells=q.n_cells.median()))
        genes = [c for c in t.columns if c not in META and not c.startswith("cov_")]
        k = t.compartment.value_counts().index[0]
        q = t[t.compartment == k].drop_duplicates("donor")
        prof[a] = {kk: (qq.donor.to_numpy(), np.log((qq[genes].to_numpy(float) + .5) / qq.depth.to_numpy(float)[:, None]).astype(np.float32), genes) for kk, qq in t.drop_duplicates(["donor", "compartment"]).groupby("compartment") if len(qq) >= 10}
        print(a, len(t), t.donor.nunique(), len(genes), flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "inventory.csv", index=False)
    ov = []
    names = list(prof)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            ids = len(set().union(*[set(v[0]) for v in prof[a].values()]) & set().union(*[set(v[0]) for v in prof[b].values()]))
            top, cell = np.nan, ""
            if ATLAS[a][0] == ATLAS[b][0]:                                            # same organ: correlation of donors' profiles (centred per gene)
                for ka, (da, ya, ga) in prof[a].items():
                    for kb, (db, yb, gb) in prof[b].items():
                        if ka.split(":")[-1][:5] != kb.split(":")[-1][:5]:
                            continue
                        ia, ib = pd.Index(ga).get_indexer(sorted(set(ga) & set(gb))), pd.Index(gb).get_indexer(sorted(set(ga) & set(gb)))
                        A, B = ya[:, ia], yb[:, ib]
                        v = np.minimum(A.mean(0), B.mean(0)) > np.log(2e-5)
                        A, B = A[:, v] - A[:, v].mean(0), B[:, v] - B[:, v].mean(0)
                        A, B = A - A.mean(1, keepdims=True), B - B.mean(1, keepdims=True)
                        r = (A @ B.T) / np.linalg.norm(A, axis=1)[:, None] / np.linalg.norm(B, axis=1)
                        if not r.max() <= top:
                            top, cell = float(r.max()), f"{ka} / {kb}: {int((r > .7).any(1).sum())} donors above 0.7"
            if ids or np.isfinite(top):
                ov.append(dict(a=a, b=b, same_ids=ids, highest_correlation=top, where=cell))
    O = pd.DataFrame(ov)
    O.to_csv(OUT / "overlap.csv", index=False)
    print(R[R.donors >= 15].to_string(index=False), O.to_string(index=False), sep="\n")
