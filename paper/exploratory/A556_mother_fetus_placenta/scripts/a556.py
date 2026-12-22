"""A556 (registered 2026-12-22): do fetal trophoblasts share the clock state of the mother's decidual cells?

GSE342598: 20 pooled scRNA-seq libraries of placental villi and basal plate at delivery; cells assigned to a pregnancy and to mother
or fetus by genotype. Pseudobulks (>= 20 cells) per pregnancy and compartment; states centred within library.

Stages: build (pseudobulks; prints depths only) | power (simulation at the real library sizes; reads no expression) | score.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A556_mother_fetus_placenta/scripts/a556.py --stage build | power | score
Outputs: $SCCC_DATA/gse342598/pseudobulk.pkl; `../output/<stage>/`: depth.csv | power.csv | tests.csv, companions.csv, foreign_rna.csv.
"""
import argparse
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

import clocksync as cs
from clocksync._core.pattern import likelihood_test
from clocksync.config import limit_threads
from clocksync.paired import projector, pseudo_waveforms, states

DATA = Path(os.environ.get("SCCC_DATA", "/mnt/max8tb/data/CoPhaser_data/cancer_circadian")) / "gse342598"
OUT = Path(__file__).resolve().parents[1] / "output"
SEED, N_PERM, N_BOOT, N_SETS, MIN_CELLS = 556, 10000, 2000, 200, 20
COMPARTMENTS = dict(cyto_F=((1, 3, 4), "F"), evt_F=((5, 19), "F"), stromal_F=((9, 13), "F"), macro_F=((7, 8, 18, 21), "F"),
                    decidual_M=((6,), "M"), myeloid_M=((7, 8, 10, 18, 21), "M"))
PRIMARY = ("cyto_F", "decidual_M")
PAIRS = [PRIMARY, ("evt_F", "decidual_M"), ("stromal_F", "decidual_M"), ("cyto_F", "myeloid_M"), ("macro_F", "myeloid_M"),
         ("decidual_M", "myeloid_M"), ("cyto_F", "stromal_F")]
MARKERS, MALE = ["PRL", "IGFBP1", "LAMA2", "DKK1"], ["RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D"]


def labels():
    d = pd.read_pickle(DATA / "labels/cell_labels.pkl")
    return d.assign(cluster=d.seurat_clusters.astype(int), pregnancy=d.Sample_ID.str[:-2])


def build():
    d, parts = labels(), []
    for f in sorted((DATA / "h5").glob("*.h5")):
        library = f.name.split("_", 1)[1].split(".")[0]
        with h5py.File(f) as h:
            m = h["matrix"]
            x = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
            genes, cells = m["features/name"][:].astype(str), pd.Index(m["barcodes"][:].astype(str))
        c = d[d.Library == library]
        at = cells.get_indexer(c.NEW_BARCODE.str[len(library) + 1:])
        assert (at >= 0).all(), (library, int((at < 0).sum()))
        for name, (clusters, origin) in COMPARTMENTS.items():
            for pregnancy, g in c[c.cluster.isin(clusters) & (c.Origin2 == origin)].groupby("pregnancy"):
                if len(g) >= MIN_CELLS:
                    y = pd.Series(np.asarray(x[:, at[c.index.get_indexer(g.index)]].sum(1)).ravel(), index=genes).groupby(level=0).sum()
                    y.name = (pregnancy, name, library, g.Preeclampsia.iloc[0], len(g))
                    parts.append(y)
        print(library, len(c), "cells", flush=True)
    t = pd.concat(parts, axis=1).fillna(0).T
    t.index.names = ["pregnancy", "compartment", "library", "status", "cells"]
    t = t.reset_index()
    t.insert(5, "depth", t.iloc[:, 5:].sum(1).astype(float))
    t.to_pickle(DATA / "pseudobulk.pkl")
    out = OUT / "build"
    out.mkdir(parents=True, exist_ok=True)
    q = t.groupby("compartment").agg(pregnancies=("cells", "size"), cells=("cells", "median"), depth=("depth", "median"))
    q.to_csv(out / "depth.csv")
    print(q, "\nclock genes absent:", [g for g in cs.gtex().genes if g not in t])


# ---- statistic -------------------------------------------------------------------------------------------------------------
class Pairs:
    """Two compartments of the same pregnancies, in libraries with at least two of them."""

    def __init__(self, t, a, b, keep=None):
        A, B = (t[t.compartment == c].set_index("pregnancy") for c in (a, b))
        ids = A.index.intersection(B.index)
        ids = ids if keep is None else ids[ids.isin(keep)]
        size = A.library[ids].value_counts()
        ids = ids[A.library[ids].map(size) >= 2]
        self.ids, self.A, self.B = ids, A.loc[ids], B.loc[ids]
        self.library = pd.factorize(self.A.library)[0]
        n = len(ids)
        self.design = np.column_stack([np.eye(self.library.max() + 1)[self.library], (self.A.status == "Case").to_numpy(float)]) if n else None
        self.orders = None

    def z(self, x, w):
        s = states(x, projector(x, w), w, x.depth.to_numpy(float))[0]
        s = s - self.design @ np.linalg.lstsq(self.design, s, rcond=None)[0]
        return s[:, 0] + 1j * s[:, 1]

    def permutations(self, n, rng):
        out = np.tile(np.arange(len(self.ids)), (n, 1))
        for l in np.unique(self.library):
            rows = np.flatnonzero(self.library == l)
            out[:, rows] = rng.permuted(np.tile(rows, (n, 1)), axis=1)
        return out


def coherence(a, b):
    return np.abs((a * np.conj(b)).sum(-1)) / np.sqrt((np.abs(a) ** 2).sum(-1) * (np.abs(b) ** 2).sum(-1))


def test(p, w, rng):
    a, b = p.z(p.A, w), p.z(p.B, w)
    r, null = coherence(a, b), coherence(a, b[p.permutations(N_PERM, rng)])
    return a, b, dict(n=len(a), libraries=p.library.max() + 1, r=r, null_q95=np.quantile(null, 0.95), p=(1 + (null >= r).sum()) / (1 + N_PERM))


def bootstrap(p, a, b, rng):
    """90 % intervals of r and of the offset (h, first compartment minus second), pregnancies resampled within library."""
    draws = np.tile(np.arange(len(a)), (N_BOOT, 1))
    for l in np.unique(p.library):
        rows = np.flatnonzero(p.library == l)
        draws[:, rows] = rng.choice(rows, (N_BOOT, len(rows)))
    m, m0 = (a[draws] * np.conj(b[draws])).sum(1), (a * np.conj(b)).sum()
    offset = np.angle(m0) + np.angle(m / m0)
    return dict(zip(("r_lo90", "r_hi90"), np.quantile(coherence(a[draws], b[draws]), [0.05, 0.95]))) | dict(
        offset_h=np.angle(m0) * 12 / np.pi, offset_lo90=np.quantile(offset, 0.05) * 12 / np.pi, offset_hi90=np.quantile(offset, 0.95) * 12 / np.pi)


# ---- stages ----------------------------------------------------------------------------------------------------------------
def power(n_sim=1000, n_perm=999):
    t = pd.read_pickle(DATA / "pseudobulk.pkl")[["pregnancy", "compartment", "library", "status", "cells", "depth"]]
    rows = []
    for a, b in PAIRS:
        p, rng = Pairs(t, a, b), np.random.default_rng([SEED, 0])
        n = len(p.ids)
        H = np.eye(n) - p.design @ np.linalg.pinv(p.design)
        normal = lambda: (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2)
        for rho in (0, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
            hits = 0
            for _ in range(n_sim):
                f, e = normal(), normal()
                x, y = H @ f, H @ (rho * f + np.sqrt(1 - rho ** 2) * e)
                null = coherence(x, y[p.permutations(n_perm, rng)])
                hits += (1 + (null >= coherence(x, y)).sum()) / (1 + n_perm) < 0.05
            rows.append(dict(pair=f"{a} x {b}", n=n, libraries=p.library.max() + 1, true_correlation=rho, power=hits / n_sim))
        print(a, b, "done", flush=True)
    T = pd.DataFrame(rows).pivot(index=["pair", "n", "libraries"], columns="true_correlation", values="power")
    (OUT / "power").mkdir(parents=True, exist_ok=True)
    T.to_csv(OUT / "power/power.csv")
    print(T.to_string())


def foreign_rna(t):
    """Maternal RNA in cytotrophoblast pseudobulks: decidual markers (all), XIST (male fetuses), as shares of the mother's level."""
    f, m = (t[t.compartment == c].set_index("pregnancy") for c in PRIMARY)
    ids = f.index.intersection(m.index)
    cpm = lambda x, g: x.loc[ids, g].sum(1) / x.loc[ids].depth * 1e6
    y, xist = cpm(f, [g for g in MALE if g in f]), cpm(f, ["XIST"]) / cpm(m, ["XIST"])
    out = pd.DataFrame(dict(marker_share=cpm(f, MARKERS) / cpm(m, MARKERS), y_cpm=y, xist_share=xist))
    out["male"] = out.y_cpm > 0.25 * out.y_cpm.quantile(0.9)
    return out


def score():
    t = pd.read_pickle(DATA / "pseudobulk.pkl")
    full = cs.gtex()
    w = full.drop([g for g in full.genes if g not in t])
    core = w.drop(["PER1", "PER2", "NR1D1"])
    out = OUT / "score"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for c in COMPARTMENTS:
        x = t[t.compartment == c].copy()
        x["stratum"] = x.library
        x = x[x.groupby("library").library.transform("size") >= 2]
        rows.append(dict(compartment=c, n=len(x), **likelihood_test(x, w, 2000, np.random.default_rng([SEED, 1]))))
    G = pd.DataFrame(rows)
    G.to_csv(out / "gate.csv", index=False)
    print(G.round(4).to_string(index=False), flush=True)

    F = foreign_rna(t)
    F.describe().to_csv(out / "foreign_rna.csv")
    print("marker share", F.marker_share.quantile([0.1, 0.5, 0.9]).round(3).to_dict(), "| XIST share, male fetuses", F.xist_share[F.male].quantile([0.1, 0.5, 0.9]).round(3).to_dict(), "n", int(F.male.sum()))
    status = t.drop_duplicates("pregnancy").set_index("pregnancy").status
    designs = [("primary", *PRIMARY, w, None), ("core loop", *PRIMARY, core, None),
               ("least foreign RNA", *PRIMARY, w, F.index[F.marker_share <= F.marker_share.quantile(2 / 3)]),
               ("cases", *PRIMARY, w, status.index[status == "Case"]), ("controls", *PRIMARY, w, status.index[status == "Control"])]
    designs += [("other pair", a, b, w, None) for a, b in PAIRS[1:]]
    rows = []
    for i, (name, a, b, wave, keep) in enumerate(designs):
        p, rng = Pairs(t, a, b, keep), np.random.default_rng([SEED, 2, i])
        za, zb, r = test(p, wave, rng)
        rows.append(dict(design=name, pair=f"{a} x {b}", **r, **bootstrap(p, za, zb, rng)))
    T = pd.DataFrame(rows)

    p, rows = Pairs(t, *PRIMARY), []
    genes = [g for g in t.columns[6:] if (t[g].groupby(t.compartment).mean()[list(PRIMARY)] >= 1).all()]
    x = t[t.compartment.isin(PRIMARY)]
    mean = np.log((x[genes].to_numpy(float) / x.depth.to_numpy(float)[:, None]).mean(0))
    for tag, kind in enumerate(("matched", "responsive_broad")):
        for j, s in enumerate(pseudo_waveforms(pd.Series(mean, index=genes), N_SETS, np.random.default_rng([SEED, 3, tag]), w, kind=kind)):
            rows.append(dict(kind=kind, set=j, r=coherence(p.z(p.A, s), p.z(p.B, s))))
    C = pd.DataFrame(rows)
    C.to_csv(out / "companions.csv", index=False)
    q = C.groupby("kind").r.quantile([0.5, 0.95]).unstack()
    for kind in q.index:
        T.loc[0, f"{kind}_median"], T.loc[0, f"{kind}_q95"] = q.loc[kind, 0.5], q.loc[kind, 0.95]
    gate = G.set_index("compartment").p["decidual_M"] < 0.05
    T.loc[0, "gate"], T.loc[0, "H556_1"] = str(gate), str(bool(gate and T.p[0] < 0.05 and T.r[0] > q[0.95].max()))
    T.to_csv(out / "tests.csv", index=False)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["build", "power", "score"], required=True)
    limit_threads(4)
    {"build": build, "power": power, "score": score}[ap.parse_args().stage]()
