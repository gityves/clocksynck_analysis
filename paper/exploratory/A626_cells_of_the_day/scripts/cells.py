"""A626: single cells and nuclei of healthy organs, one table per atlas, one unit per cell type of the maker map (A624).

    table(atlas)       donor x cell type counts with stratum, age, sex (cached in $SCCC_DATA/a626_cache)
    units(atlas)       list of Unit: expression of one cell type, and the clock state h of its donors read in their OTHER cell types

A Unit knows nothing about the bulk; what the genes should do comes from `reference.py`. No hour of the day is used here.
"""
import re
import sys
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A624_makers/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlases as AT  # noqa: E402
import contexts as X  # noqa: E402
import makers as K  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from common.paths import DATA  # noqa: E402

CACHE = DATA / "a626_cache"
META = ["donor", "cell", "stratum", "n_cells", "depth", "age", "male", "study"]
MIN_CELLS, MIN_DEPTH, AXES, MIN_DONORS = 30, 1e5, 10, 8

# atlas -> organ of the map, parts (atlas of A624, where the donors' stratum, age and sex come from)
ATLASES = {
    "lung HLCA": ("lung", [("HLCA", "a610:lung_HLCA")]), "lung Natri": ("lung", [("Natri", "a610:lung_Natri")]),
    "heart": ("heart", [("Global heart", "wg:heart_global")]),
    "liver MASLD controls": ("liver", [("MASLD controls", "a610:liver_MASLD")]), "liver Xu": ("liver", [("Xu", "wg:liver_xu")]),
    "breast Kumar": ("breast", [("Kumar", "wg:breast_kumar")]), "breast HBCA": ("breast", [("HBCA", "wg:breast_hbca")]),
    "cortex HBCC": ("cortex", [("HBCC", "a610:brain_HBCC")]), "cortex MSSM": ("cortex", [("MSSM", "a610:brain_MSSM")]),
    "muscle": ("muscle", [("HCA muscle", "wg:muscle"), ("Ageing atlas", "wg:muscle_ageing")]),
    "subcutaneous fat": ("subcutaneous fat", [("Emont", "wg:adipose_emont"), ("Nuclei", "wg:adipose_sn"), ("Tabula Sapiens", "ts")]),
    "visceral fat": ("visceral fat", [("Emont", "wg:adipose_emont"), ("Nuclei", "wg:adipose_sn")]),
    "skin": ("skin", [("Reynolds", "wg:skin_reynolds"), ("Sole-Boldo", None), ("Tabula Sapiens", "ts")]),
    "thyroid": ("thyroid", [("Hong", None), ("Human Cell Landscape", "wg:hcl_thyroid")]),
    "artery": ("artery", [("Hu", "wg:artery_hu"), ("Tabula Sapiens", "ts")]),
    "gullet mucosa": ("gullet mucosa", [("Epithelium atlas", "wg:oesophagus_epithelium")]),
    "striatum": ("striatum", [("Striatum", "wg:striatum")]),
}
DECADE = dict(first=5, second=15, third=25, fourth=35, fifth=45, sixth=55, seventh=65, eighth=75, ninth=85, tenth=95)


def years(stage):
    m = re.search(r"(\d+)-year", str(stage))
    if m:
        return float(m[1])
    m = re.search(r"(\w+) decade", str(stage))
    return float(DECADE.get(m[1], np.nan)) if m else np.nan


def _donor_info(source, donors):
    """stratum, age, male, study of every donor."""
    out = pd.DataFrame(index=pd.Index(donors, name="donor"), columns=["stratum", "age", "male", "study"], dtype=object)
    out["stratum"], out["study"] = "", ""
    if source is None:
        return out
    kind, _, name = source.partition(":")
    if kind == "a610":
        import pyarrow.parquet as pq
        f = DATA / "a610_cache" / f"{name}.parquet"
        cols = [c for c in ("donor", "stratum", "depth", "cov_age", "cov_sex") if c in pq.ParquetFile(f).schema_arrow.names]
        t = pd.read_parquet(f, columns=cols)
        t["donor"] = t.donor.astype(str)
        best = t.groupby(["donor", "stratum"]).depth.sum().reset_index().sort_values("depth").drop_duplicates("donor", keep="last").set_index("donor")
        out["stratum"] = best.stratum.reindex(out.index).astype(str)
        out["study"] = out.stratum
        for c, k in (("cov_age", "age"), ("cov_sex", "male")):
            if c in t:
                out[k] = t.drop_duplicates("donor").set_index("donor")[c].reindex(out.index)
        return out
    d = pd.read_csv(DATA / ("atlas/tabula_sapiens" if kind == "ts" else f"atlas_wg/{name}") / "donors.csv", dtype=str).drop_duplicates("donor_id").set_index("donor_id")
    d = d.reindex(out.index)
    out["age"] = d.development_stage.map(years)
    out["male"] = d.sex.map(dict(male=1.0, female=0.0))
    out["study"] = d["Dataset"].fillna("") if "Dataset" in d else ""
    if kind == "wg":
        import anndata as ad
        a = ad.read_h5ad(DATA / f"atlas_wg/{name}/pseudobulk.h5ad", backed="r")
        o = a.obs[["donor_id", "assay", "depth"]].astype(dict(donor_id=str, assay=str))
        a.file.close()
        o = o.groupby(["donor_id", "assay"]).depth.sum().reset_index().sort_values("depth").drop_duplicates("donor_id", keep="last").set_index("donor_id")
        out["stratum"] = o.assay.reindex(out.index).fillna("") + "|" + out.study.astype(str)
    return out


@lru_cache(None)
def table(atlas):
    f = CACHE / f"{atlas.replace(' ', '_')}.parquet"
    if f.exists():
        return pd.read_parquet(f)
    organ, parts = ATLASES[atlas]
    out = []
    for name, source in parts:
        t, G, _ = AT.donors(organ, name)
        d = _donor_info(source, sorted(set(t["#donor"].astype(str))))
        m = pd.DataFrame(dict(donor=t["#donor"].astype(str).to_numpy(), cell=t["#cell"].astype(str).to_numpy(), n_cells=t["#cells"].to_numpy(float), depth=t["#depth"].to_numpy(float)))
        for c in ("stratum", "age", "male", "study"):
            m[c] = d[c].reindex(m.donor).to_numpy()
        m["stratum"] = name + "|" + m.stratum.astype(str)
        for c in ("age", "male"):
            m[c] = pd.to_numeric(m[c], errors="coerce")
        out.append(pd.concat([m[META], G.reset_index(drop=True)], axis=1))
    t = pd.concat(out, ignore_index=True)
    g = [c for c in t if c not in META]
    t[g] = t[g].fillna(0).astype(np.float32)
    CACHE.mkdir(exist_ok=True)
    t.to_parquet(f)
    return t


class Unit:
    """One cell type of one atlas. y: donors x genes, design and main axes taken out; state(h): the same for a clock state."""

    def __init__(self, atlas, organ, cell, tissue: L.Tissue, stratum, level):
        self.atlas, self.organ, self.cell, self.stratum, self.level = atlas, organ, cell, stratum, level
        self.c = L.Context(tissue, None, C.EXCLUDED)
        self.donor, self.genes = self.c.person, self.c.genes
        self.raw, self.noise = L.two(tissue.states[0][0]), np.asarray(tissue.states[0][1], float)
        self.y = self.c.y.astype(np.float64)
        self.var = (self.y**2).sum(0) / self.c.q.sum()

    def __repr__(self):
        return f"{self.atlas} | {self.cell}: {len(self.donor)} donors"

    def order(self, key):
        """Donors exchanged within strata; `key`: donor -> random number, the same for all cell types of an atlas."""
        at, k = np.arange(len(self.donor)), np.array([key[d] for d in self.donor])
        for s in np.unique(self.stratum):
            j = np.flatnonzero(self.stratum == s)
            at[j] = j[np.argsort(k[j], kind="stable")]
        return at

    def S(self, h, keep=None):
        k = np.ones(len(h), bool) if keep is None else keep
        S = h[k].T @ h[k] - self.c.q[k].sum() * self.noise
        e, w = np.linalg.eigh(S)
        return (w * np.maximum(e, .05 * np.trace(h[k].T @ h[k]))) @ w.T


def design(q):
    """Stratum, age, sex, depth, number of cells of the donors of a unit; what is constant or unknown is left out, missing values at the mean."""
    lab = pd.factorize(q.stratum.to_numpy())[0]
    D = pd.DataFrame(dict(depth=np.log(q.depth.to_numpy(float)), cells=np.log(q.n_cells.to_numpy(float)), age=q.age.to_numpy(float), male=q.male.to_numpy(float)))
    if len(q) < 25:                                                                    # few donors: no more than depth and stratum
        D = D[["depth"]]
    D = D.loc[:, D.notna().mean() > .5]
    D = D.fillna(D.mean())
    D = D.loc[:, D.std() > 1e-9]
    return np.c_[((D - D.mean()) / D.std()).to_numpy(), np.eye(lab.max() + 1)[lab][:, 1:]]


def units(atlas, axes=AXES, min_donors=MIN_DONORS, donors=None, min_stratum=3, name=None):
    """Every cell type of an atlas with at least `min_donors` donors. `donors`: use only these."""
    organ, t = ATLASES[atlas][0], table(atlas)
    t = t[(t.n_cells >= MIN_CELLS) & (t.depth >= MIN_DEPTH) & (t.cell != "erythroid cell")]
    if donors is not None:
        t = t[t.donor.isin(donors)]
    genes = [c for c in t.columns if c not in META]
    U = {}
    for k, q in t.groupby("cell"):
        q = q[q.stratum.map(q.stratum.value_counts()) >= min_stratum].drop_duplicates("donor")
        if len(q) < min_donors:
            continue
        E = C.Expression.from_counts(q[genes].reset_index(drop=True), q.depth.to_numpy(float), min_cpm=5)
        D = design(q)
        clock = C.restrict(C.CLOCK, set(E.counts.index[E.counts >= 3]))
        U[k] = dict(q=q, E=E, D=D, x=None)
        if len(clock.genes) < 10:
            continue
        B = L.basis(np.c_[np.ones(len(q)), D])
        z = E.y[list(clock.genes)].to_numpy(float)
        x, s = C._set_terms(C.Expression(pd.DataFrame(z - B @ (B.T @ z), columns=list(clock.genes)), None, E.counts), clock, pd.factorize(q.stratum.to_numpy())[0])
        U[k].update(x=pd.Series(x, index=q.donor.to_numpy()), rel=float(max(s.mean(), 0) / np.mean(np.abs(x) ** 2)))
    read = {k: v for k, v in U.items() if v["x"] is not None}
    out = []
    for k, u in U.items():
        O = X.Others({j: v["x"] for j, v in read.items()} | ({} if k in read else {k: pd.Series(dtype=complex)}), {j: v["rel"] for j, v in read.items()} | ({} if k in read else {k: 0.0}), {j: j for j in [*read, k]}, 2)
        h, noise = O.outside(k)
        who = u["q"].donor.to_numpy()
        ok = np.isin(who, h.index)
        s = u["q"].stratum.to_numpy()
        ok &= pd.Series(s).map(pd.Series(s[ok]).value_counts()).fillna(0).to_numpy() >= min_stratum
        if ok.sum() < min_donors or not np.isfinite(noise).all():
            continue
        D = design(u["q"][ok])
        T = L.Tissue(f"{name or atlas}|{k}", organ, who[ok], u["E"].y[ok].reset_index(drop=True), [(h.loc[who[ok]].to_numpy(), noise)], D, axes)
        out.append(Unit(name or atlas, organ, k, T, s[ok], u["E"].level))
        out[-1].reliability = u.get("rel", np.nan)
        out[-1].study = u["q"].study.to_numpy()[ok]
    return out


if __name__ == "__main__":
    import warnings
    from clocksync.config import limit_threads
    warnings.filterwarnings("ignore")
    limit_threads(6)
    rows = []
    for a in ATLASES:
        for u in units(a):
            h = u.c.h[0]
            raw = u.raw - u.raw.mean(0)
            rows.append(dict(atlas=a, organ=u.organ, cell=u.cell, donors=len(u.donor), strata=len(set(u.stratum)), genes=len(u.genes), df=u.c.q.sum(), spread_raw=np.trace(raw.T @ raw) / len(raw), noise=np.trace(u.noise),
                             spread_clean=np.trace(u.S(h)) / u.c.q.sum(), own_clock_reliability=u.reliability))
        print(a, "done", flush=True)
    r = pd.DataFrame(rows)
    pd.set_option("display.width", 220), pd.set_option("display.max_rows", 300)
    print(r.round(2).to_string())
    r.to_csv(HERE.parents[1] / "output/inventory.csv", index=False)
