"""Contexts of the gene atlas (`common/gene_link.Tissue`): GTEx organs by manner of death, clock state read in the donor's OTHER organs; living
tissue, dishes, baboons and mice with known hours; single cell types.

Hours of death are used in memory only (`hours=True`), never cached or printed. The cache ($SCCC_DATA/a612_cache/gtex) holds open expression data.

    python contexts.py       # fills the cache
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A583_own_or_body/scripts"), str(HERE.parents[3])]
sys.path += [str(EXP / d) for d in ("A592_mouse_disease/scripts", "A580_outputs_calibration/scripts", "A582_disease_outputs/scripts", "A395_baboon_timed_gain/scripts", "A610_outputs_cell_types/scripts")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a583 as G  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from common import gtex  # noqa: E402
from common.paths import DATA  # noqa: E402

CACHE = DATA / "a612_cache"
GROUPS = {"sudden": (1, 2), "icu": (0,), "slow": (3, 4)}
AXES, MIN_ORGANS, MIN_N = 10, 4, 30
SHORT = {"Adrenal Gland": "adrenal", "Breast - Mammary Tissue": "breast", "Kidney - Cortex": "kidney", "Muscle - Skeletal": "muscle", "Nerve - Tibial": "nerve", "Minor Salivary Gland": "salivary gland"}


def organ(tissue):
    """Organ of a GTEx tissue; the brain's regions are one organ."""
    return "brain" if tissue.startswith("Brain") else SHORT.get(tissue, G.organ(tissue).lower())


def meta():
    """One row per sample kept: donor, tissue and covariates. In memory only (hour of death is controlled)."""
    import anndata as ad
    a = ad.read_h5ad(gtex.LABELLED, backed="r")
    o = a.obs.copy()
    a.file.close()
    m = pd.DataFrame(dict(row=np.arange(len(o)), donor=o.subject.astype(str).to_numpy(), tissue=o.tissue.astype(str).to_numpy(), hardy=pd.to_numeric(o.DTHHRDY).to_numpy(), rin=pd.to_numeric(o.rin, errors="coerce").to_numpy(),
                          center=o.center.astype(str).to_numpy(), age=o.age_bracket.astype(str).map(gtex.AGE).to_numpy(float), male=(o.sex.astype(str) == "male").to_numpy(float),
                          ischaemic=pd.to_numeric(o.ischemic_time, errors="coerce").to_numpy(), hour=pd.to_numeric(o.tod, errors="coerce").to_numpy() % 24))
    m = m[~m.tissue.str.startswith("Cells") & m.hardy.isin([0, 1, 2, 3, 4])].drop_duplicates(["donor", "tissue"])
    n = m.groupby("tissue").donor.nunique()
    return m[m.tissue.isin(n.index[n >= 60])].reset_index(drop=True)


def expression(tissue, m=None):
    """Natural-log expression (donors x genes with a median of 5 CPM over all groups), from the cache or the count matrix."""
    f = CACHE / "gtex" / f"{tissue.replace(' ', '_').replace('/', '_')}.parquet"
    if not f.exists():
        import anndata as ad
        a = ad.read_h5ad(gtex.LABELLED, backed="r")
        r = m[m.tissue == tissue]
        x = a.X[np.sort(r.row.to_numpy())]
        x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
        t = pd.DataFrame(x, index=r.sort_values("row").donor.to_numpy(), columns=a.var_names.astype(str))
        a.file.close()
        depth = t.sum(1).to_numpy(float)
        t = t.loc[:, ~t.columns.duplicated(keep=False)]
        X = C.Expression.from_counts(t, depth, min_cpm=5)
        f.parent.mkdir(parents=True, exist_ok=True)
        X.y.assign(**{"#depth": depth}).to_parquet(f)
        X.counts.rename("counts").to_frame().to_parquet(f.with_suffix(".counts.parquet"))
    y = pd.read_parquet(f)
    return y.drop(columns="#depth"), pd.read_parquet(f.with_suffix(".counts.parquet")).counts


def design(r):
    """Covariates of one organ and group: age, sex, ischaemic time, RNA quality, class of death, centre."""
    D = r[["age", "male", "ischaemic", "rin", "hardy"]].astype(float)
    D = D.fillna(D.mean())
    for c, n in r.center.value_counts().items():
        if 5 <= n < len(r):
            D[f"c_{c}"] = (r.center == c).to_numpy(float)
    D = D.loc[:, D.std() > 0]
    return ((D - D.mean()) / D.std()).to_numpy()


class Others:
    """The clock state of a person seen from outside one compartment (organ, cell type): mean over the person's other compartments, weights:
    how well each clock is read; covariance of its error from random halves of the compartments."""

    def __init__(self, x: dict, rel: dict, group: dict, min_groups: int):
        self.x, self.rel, self.group, self.least = x, rel, group, min_groups

    def outside(self, name, seed=0, halves=20):
        T = [t for t in self.x if self.group[t] != self.group[name] and self.rel[t] > .1]
        if len(T) < 2:
            return pd.Series(dtype=complex), np.eye(2) * np.nan
        V = pd.concat([self.x[t].rename(t) for t in T], axis=1)
        w = np.array([self.rel[t] for t in T])
        have = V.notna().to_numpy()
        v = V.fillna(0).to_numpy()
        mean = lambda k: (v * w * k).sum(1) / np.maximum((w * k).sum(1), 1e-9)          # noqa: E731
        groups = np.array([self.group[t] for t in T])
        ok = np.array([len(set(groups[k])) for k in have]) >= self.least
        rng, N, names = np.random.default_rng([612, seed]), [], np.unique(groups)
        for _ in range(halves):
            half = np.isin(groups, rng.permutation(names)[: len(names) // 2])
            p, q = have & half, have & ~half
            k = ok & p.any(1) & q.any(1)
            d = L.two(mean(p) - mean(q))[k]
            wp, wq = ((w * m[k]).sum(1) for m in (p, q))
            f = wp * wq / (wp + wq) ** 2                                               # error of the full mean from the difference of its halves
            N.append((d * f[:, None]).T @ d / max(len(d), 1))
        return pd.Series(mean(have), index=V.index)[ok], np.mean(N, 0)


class Body(Others):
    """Clock states of every organ of a group of donors."""

    def __init__(self, group, m, genes=C.CLOCK):
        self.death, self.m, self.error = group, m[m.hardy.isin(GROUPS[group])], {}
        x, rel = {}, {}
        for t, r in self.m.groupby("tissue"):
            if t.startswith(G.SKIP) or len(r) < MIN_N:
                continue
            y, counts = expression(t, m)
            r = r.set_index("donor")
            y = y.loc[r.index]
            w = C.restrict(genes, y.columns)
            q = np.linalg.qr(np.c_[np.ones(len(r)), design(r)])[0]
            z = y[list(w.genes)].to_numpy(float)
            v, s = C._set_terms(C.Expression(pd.DataFrame(z - q @ (q.T @ z), index=r.index, columns=list(w.genes)), None, counts), w, np.zeros(len(r)))
            x[t], rel[t] = pd.Series(v, index=r.index), float(max(s.mean(), 0) / np.mean(np.abs(v) ** 2))
            self.error[t] = float(np.mean(np.abs(v) ** 2) - max(s.mean(), 0)) / 2      # error variance of the organ's own clock, per axis
        super().__init__(x, rel, {t: organ(t) for t in m.tissue.unique()}, MIN_ORGANS)


def organ_tissue(body: Body, tissue, axes=AXES, hours=False, own_state=False):
    """An organ of the donors of one manner of death; state 0: the body's clock outside it, state 1: the recorded hour (`hours`, in memory only) or the
    organ's own clock, read in the same library (`own_state`; zeros where it is not read).
    info["own"]: product of the organ's own clock with the body's (angle: how far it runs ahead)."""
    r = body.m[body.m.tissue == tissue].set_index("donor")
    h, noise = body.outside(tissue)
    if not len(h):
        return None
    r = r.loc[[d for d in r.index if d in h.index and (not hours or np.isfinite(r.hour[d]))]]
    if len(r) < MIN_N:
        return None
    D = design(r)
    states = [(h.loc[r.index].to_numpy(), noise)]
    if hours:
        states.append((np.exp(1j * r.hour.to_numpy(float) * C.W24), None))
    own = 0j
    if own_state:
        states.append((body.x[tissue].loc[r.index].to_numpy() if tissue in body.x else np.zeros(len(r), complex), np.eye(2) * body.error.get(tissue, 0)))
    if tissue in body.x:
        Q = L.basis(np.c_[np.ones(len(r)), D])
        a, b = (v - Q @ (Q.T @ v) for v in (h.loc[r.index].to_numpy(), body.x[tissue].loc[r.index].to_numpy()))
        own = complex(np.vdot(a, b))
    return L.Tissue(f"{tissue}|{body.death}", organ(tissue), r.index.to_numpy(), expression(tissue)[0].loc[r.index], states, D, axes, dict(tissue=tissue, set=body.death, own=own, raw=(h, noise)))


def turned(t: L.Tissue, angle):
    """A state that is the tissue's own clock, put into the time of the body (`angle`: how far the organ's clock runs ahead of the body)."""
    if t.info.get("own_clock"):
        t.states = [(L.two(h) @ L.turn(np.exp(-1j * angle)).T, e) for h, e in t.states]
        t.info["own_clock"] = False
    return t


# ---- contexts with known hours: the state is the tissue's own clock, fitted on the hour ------------------------------------------------


def timed(name, X, hours, person, organ_, set_, labels=None, axes=0, fallback=None, **info):
    """h = clock state fitted on the hour (x = a e^iwt), in the frame of the human clock genes. `fallback`: complex a used when the tissue's own clock is not
    readable (|a| < 3 SE); None: tissue left out."""
    lab = np.zeros(len(X.y), int) if labels is None else pd.factorize(np.asarray(labels))[0]
    clock = C.restrict(C.CLOCK, X.level.index)
    if len(clock.genes) < 9:
        return None
    x = C._set_terms(X, clock, lab)[0]
    q = C.cosinor(np.c_[x.real, x.imag], hours)
    a = complex(((q.re[0] + 1j * q.re[1]) - 1j * (q.im[0] + 1j * q.im[1])) / 2)
    var = float((q.se**2).sum())                                                       # E|error of a|^2
    readable = abs(a) > 3 * np.sqrt(var / 2)
    if not readable:
        if fallback is None:
            return None
        a, var = fallback, 0.0
    D = np.eye(lab.max() + 1)[lab][:, 1:] if lab.max() else None
    return L.Tissue(name, organ_, np.asarray(person).astype(str), X.y, [(a * np.exp(1j * np.asarray(hours, float) * C.W24), np.eye(2) * var / 2)], D, axes, dict(set=set_, readable=bool(readable), clock=a, own_clock=True, **info))


LIVING = [("skin_dermis_gse205155", "dermis", "skin"), ("skin_epidermis_gse205155", "epidermis", "skin"), ("skin_photoexposed_gse326530", "photoprotected", "skin"), ("skin_photoexposed_gse326530", "photoexposed", "skin"),
          ("muscle_gse108539", "hourly-feeding routine", "muscle"), ("adipose_sc_gse87761", "constant routine", "fat"), ("adipose_t2d_gse104674", "lean healthy", "fat")]
DISH = [("myotube_t2d_gse182117", "NGT_CTL", "muscle", 12), ("myotube_sync_gse109825", "siControl", "muscle", 12), ("myotube_palmitate_gse205677", "NGT_CTL", "muscle", 12),
        ("fibroblast_dex_gse263713", "Dexamethasone", "skin", 12), ("hepatocyte_sync_gse218242", "WT synchronised", "liver", 24)]
BABOON = dict(ADC="adrenal", AOR="artery", ASC="colon", HEA="heart", LIV="liver", LUN="lung", MUA="muscle", MUG="muscle", OMF="fat", WAS="fat", PRO="prostate", SKI="skin", THR="thyroid",
              PRC="brain", PUT="brain", HIP="brain", CER="brain", AMY="brain", SUN="brain", PIT="pituitary")
MOUSE = dict(Adrenal="adrenal", Heart="heart", Liver="liver", Lung="lung", Muscle="muscle", eWAT="fat", iWAT="fat", Hypothalamus="brain", Amygdala="brain")


def human(series, set_, axes=0):
    import a592 as M
    out = []
    for bundle, arm, where, *first in series:
        x, m, kind = M.expression("human", bundle)
        h = pd.to_numeric(m.hour, errors="coerce")
        k = ((m.arm == arm) & (h >= (first[0] if first else -1e9))).to_numpy()
        person = m.person[k].astype(str).to_numpy()
        out.append(timed(f"{bundle}|{arm}", M.build(x[k], kind), h[k].to_numpy(float), person, where, set_, labels=person, axes=axes))
    return [c for c in out if c is not None]


def baboon():
    import a407 as A
    pb = A.A.table("baboon")
    donors = A.B.data.load("baboon")[1]
    zt = donors.zt.astype(float).set_axis(donors.index.astype(str))
    out = {}
    for final in (False, True):                                                        # first the readable clocks; their mean angle then stands in for the others
        mean = None if not final else np.mean([c.info["clock"] for c in out.values()])
        for t, where in BABOON.items():
            if t in out:
                continue
            r = pb[pb.compartment == t].set_index(pb[pb.compartment == t].donor.astype(str))
            X = C.Expression.from_counts(r.drop(columns=[c for c in ("donor", "compartment", "depth", "stratum") if c in r]), r.depth.to_numpy(float), min_cpm=5)
            c = timed(f"baboon {t}", X, zt.loc[r.index].to_numpy(), r.index.to_numpy(), where, "baboon", fallback=mean)
            if c is not None:
                out[t] = c
    return list(out.values())


def mouse(axes=0):
    import mouse as D
    out = {}
    for final in (False, True):
        mean = None if not final else np.mean([c.info["clock"] for c in out.values()])
        for t, where in MOUSE.items():
            if t in out:
                continue
            X, d = D.load("deota", t)
            c = timed(f"mouse {t}", X, d.zt.to_numpy(float), np.array([f"{i}" for i in d.index]), where, "mouse", labels=d.arm.to_numpy(), axes=axes, fallback=mean)
            if c is not None:
                out[t] = c
    return list(out.values())


ATLAS_ORGAN = {"heart": "heart", "lung": "lung", "liver": "liver", "skin": "skin", "colon": "colon", "fat": "fat", "breast": "breast", "brain": "brain", "muscle": "muscle", "thyroid": "thyroid"}


def cells(axes=AXES):
    """Donor x cell type tables of healthy organs (A610): genes against the clock of the donor's other cell types."""
    import a610 as A
    out = []
    for a in A.ATLASES:
        t = A.I.table(a)
        t = t[(t.n_cells >= 50) & (t.depth >= 2e5)]
        genes = [c for c in t.columns if c not in A.I.META and not c.startswith("cov_")]
        U = {}
        for k, q in t.groupby("compartment"):
            q = q[q.stratum.map(q.stratum.value_counts()) >= 3].drop_duplicates("donor")
            if len(q) < A.MIN_DONORS:
                continue
            X = C.Expression.from_counts(q[genes].reset_index(drop=True), q.depth.to_numpy(float), min_cpm=5)
            cov = q[[c for c in q if c.startswith("cov_")]].reset_index(drop=True).assign(depth=np.log(q.depth.to_numpy(float)), cells=np.log(q.n_cells.to_numpy(float))).dropna(axis=1, how="all")
            cov = cov.fillna(cov.mean())
            cov = cov.loc[:, cov.std() > 0]
            lab = pd.factorize(q.stratum.to_numpy())[0]
            design_ = np.c_[((cov - cov.mean()) / cov.std()).to_numpy(), np.eye(lab.max() + 1)[lab][:, 1:]]
            clock = C.restrict(C.CLOCK, set(X.counts.index[X.counts >= 3]))
            if len(clock.genes) < 10:
                continue
            B = L.basis(np.c_[np.ones(len(q)), design_])
            z = X.y[list(clock.genes)].to_numpy(float)
            x, s = C._set_terms(C.Expression(pd.DataFrame(z - B @ (B.T @ z), columns=list(clock.genes)), None, X.counts), clock, lab)
            U[k] = dict(donor=q.donor.astype(str).to_numpy(), X=X, design=design_, x=pd.Series(x, index=q.donor.astype(str).to_numpy()), rel=float(max(s.mean(), 0) / np.mean(np.abs(x) ** 2)))
        region = (lambda k: k.split(":")[1].split("_")[0]) if a in ("eye", "optic nerve") else (lambda k: "")
        for k, u in U.items():
            near = {j: v for j, v in U.items() if region(j) == region(k)}
            h, noise = Others({j: v["x"] for j, v in near.items()}, {j: v["rel"] for j, v in near.items()}, {j: j for j in near}, 2).outside(k)
            ok = np.isin(u["donor"], h.index)
            if ok.sum() < A.MIN_DONORS:
                continue
            where = ATLAS_ORGAN.get(A.I.ATLAS[a][0])
            out.append(L.Tissue(f"{a}|{k}", where, u["donor"][ok], u["X"].y[ok].reset_index(drop=True), [(h.loc[u["donor"][ok]].to_numpy(), noise)], u["design"][ok], axes, dict(atlas=a, set="cells", cell=A.family(k))))
    return out


def organs(m, group="sudden", least=50, axes=AXES, hours=False, body=None, skip=("Whole Blood", "Testis"), own_state=False):
    """Tissues of one manner of death with at least `least` donors, outside blood and testis."""
    body = body or Body(group, m)
    T = [organ_tissue(body, t, axes, hours, own_state) for t in sorted(m.tissue.unique()) if not t.startswith(skip) and (body.m.tissue == t).sum() >= least]
    return [t for t in T if t is not None and len(t.person) >= least]


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    from clocksync.config import limit_threads
    limit_threads(4)
    m = meta()
    for t in sorted(m.tissue.unique()):
        y, _ = expression(t, m)
        print(t, y.shape, flush=True)
