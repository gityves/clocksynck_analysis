"""A484 power note (BLIND: no expression of a donor under 18 is read): can the developmental readouts of A237-A239
(`common.development`: L1 signed coherence per cell class, L2 gate across the classes of a donor, both against
matched and responsive pseudo-clock companions) detect the ADULT cortical clock at the designs of the young donors of
PsychAD HBCC (Census 5c97eeeb, dorsolateral prefrontal cortex, single nuclei)?

Adult material: healthy HBCC donors >= 18 y (genome-wide pseudobulks `atlas_wg/psychad_hbcc`), classes summed per
donor. For each design (n donors, the classes available in the young bin), `--draws` random adult subsamples, counts
binomially thinned per class to the young bin's median nuclei per donor (from obs n_cells only), covariates log age
(df 1) and sex as A239. Pass = the registered `development.verdicts` rule (Holm within the design's L1 family;
clock-specific against both companion families). The pooled-infant design (n 17) stands for HBCC + Velmeshev infants.

    python power.py [--draws 40] [--jobs 8] [--n-pseudo 100]       (through paper/common/run.sh)
Outputs (`../output/power/`): design.csv, draws.csv (one row per draw x test), power.csv.
"""
import argparse
import re
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import development as dev  # noqa: E402

SRC = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/atlas_wg/psychad_hbcc")
OUT = HERE.parents[1] / "output" / "power"
SEED, MIN_NUCLEI = 484, 50
VEL = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/atlas_wg/velmeshev2023")
VCLS = {"neural cell": "neuron", "astrocyte": "astrocyte", "oligodendrocyte precursor cell": "OPC",
        "oligodendrocyte": "oligodendrocyte", "microglial cell": "microglia"}
WF = cs.gtex()
CLASSES = (("microglia", r"^microglial cell$"), ("OPC", r"oligodendrocyte precursor"),
           ("oligodendrocyte", r"^oligodendrocyte$"), ("astrocyte", r"^astrocyte$"),
           ("inhibitory", r"GABAergic"), ("excitatory", r"glutamatergic"), ("endothelial", r"^endothelial cell$"))
BINS = {"0-1": (0, 1), "1-5": (1, 5), "5-18": (5, 18)}


def years(s: str) -> float:
    m = re.match(r"(\d+)-year-old", s)
    if m:
        return float(m.group(1))
    m = re.match(r"(\d+)-month-old", s)
    return float(m.group(1)) / 12 if m else np.nan


def klass(ct: str):
    return next((n for n, p in CLASSES if re.search(p, ct)), None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=40)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--n-pseudo", type=int, default=100)
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--velmeshev", action="store_true",
                    help="only the Velmeshev 10x v2 designs (prenatal, 0-18 y; neurons undivided); output power_velmeshev/")
    a = ap.parse_args()
    global WF
    if a.velmeshev:  # ARNTL (BMAL1) and CIART are not measured in Velmeshev 2023 (zero counts in every nucleus)
        WF = WF.drop(["ARNTL", "CIART"])
    limit_threads(2)
    out_dir = OUT
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    don = pd.read_csv(SRC / "donors.csv").set_index("donor_id")
    don["age"] = don.development_stage.astype(str).map(years)
    don = don[(don.disease == "normal") & don.age.notna()]
    A = ad.read_h5ad(SRC / "pseudobulk.h5ad", backed="r")
    o = A.obs.copy()
    o["cls"] = o.cell_type.astype(str).map(klass)
    o = o[o.cls.notna() & o.donor_id.isin(don.index)]
    nuc = o.groupby(["donor_id", "cls"], observed=True).n_cells.sum().rename("n").reset_index()
    nuc["age"] = nuc.donor_id.map(don.age)
    nuc = nuc[nuc.n >= MIN_NUCLEI]
    # designs from metadata: classes holding >= 80 % (and >= 5) of the bin's largest class; n = min donors over them
    adult = nuc[nuc.age >= 18]
    rows = []
    for b, (lo, hi) in BINS.items():
        y = nuc[(nuc.age >= lo) & (nuc.age < hi)]
        for c, g in y.groupby("cls"):
            ad_med = adult[adult.cls == c].n.median()
            rows.append(dict(bin=b, cls=c, donors=g.donor_id.nunique(), nuclei_median=g.n.median(),
                             adult_nuclei_median=ad_med, thin=min(1.0, g.n.median() / ad_med)))
    D = pd.DataFrame(rows)
    if not a.velmeshev:
        D.to_csv(OUT / "design.csv", index=False)
    print(D.round(3).to_string(index=False), flush=True)
    designs = {}
    for b in BINS:
        d = D[(D.bin == b) & (D.donors >= max(5, 0.8 * D[D.bin == b].donors.max()))]
        if len(d) >= 2:
            designs[f"HBCC {b}"] = (int(d.donors.min()), dict(zip(d.cls, d.thin)))
    d0 = D[(D.bin == "0-1") & (D.donors >= 0.8 * D[D.bin == "0-1"].donors.max())]
    designs["pooled 0-1 (HBCC + Velmeshev)"] = (17, dict(zip(d0.cls, d0.thin)))
    if a.velmeshev:  # the single-study series across birth: Velmeshev source study, 10x 3' v2 (obs n_cells only)
        out_dir = OUT.parent / "power_velmeshev12"
        out_dir.mkdir(parents=True, exist_ok=True)
        V = VEL / "pseudobulk.h5ad"
        vd = pd.read_csv(VEL / "donors.csv").set_index("donor_id")
        vd = vd[(vd.dataset == "Velmeshev") & (vd.assay == "10x 3' v2")]
        vo = ad.read_h5ad(V, backed="r").obs
        vo = vo[vo.donor_id.isin(vd.index)]
        vo = vo.assign(cls=vo.cell_type.astype(str).map(VCLS))
        vn = vo[vo.cls.notna()].groupby(["donor_id", "cls"], observed=True).n_cells.sum().rename("n").reset_index()
        vn = vn[vn.n >= MIN_NUCLEI]
        stage = vd.development_stage.astype(str)
        vn["pre"] = vn.donor_id.map(stage.str.contains("LMP"))
        vn["age"] = vn.donor_id.map(stage.map(years))
        adult_n = nuc[nuc.age >= 18].assign(cls=lambda x: x.cls.replace({"excitatory": "neuron", "inhibitory": "neuron"}))
        adult_n = adult_n.groupby(["donor_id", "cls"]).n.sum().reset_index()
        designs, rows = {}, []
        for name, sel in (("Velmeshev prenatal", vn.pre), ("Velmeshev 0-18", ~vn.pre & (vn.age < 18))):
            g = vn[sel & vn.cls.isin(["neuron", "astrocyte", "OPC"])]  # classes present on both sides of birth
            th = {c: min(1.0, x.n.median() / adult_n[adult_n.cls == c].n.median()) for c, x in g.groupby("cls")}
            k = g.groupby("cls").donor_id.nunique()
            rows += [dict(design=name, cls=c, donors=int(k[c]), nuclei_median=float(g[g.cls == c].n.median()), thin=th[c])
                     for c in k.index]
            designs[name] = (int(k.min()), th)
        pd.DataFrame(rows).to_csv(out_dir / "design.csv", index=False)
        print(pd.DataFrame(rows).round(3).to_string(index=False), flush=True)
    print({k: (v[0], list(v[1])) for k, v in designs.items()}, flush=True)

    # adult genome-wide counts per donor x class
    adults = adult.donor_id.unique()
    rows_ad = np.flatnonzero(A.obs.index.isin(o[o.donor_id.isin(adults)].index))
    X = A.X[rows_ad]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    oo = o.loc[A.obs.index[rows_ad]]
    key = (oo.donor_id.astype(str) + "|" + oo.cls).to_numpy()
    genes = A.var.feature_name.astype(str).map(canonical).to_numpy()
    keep = X.mean(0) >= 0.5
    keep |= np.isin(genes, WF.genes)
    cnt = pd.DataFrame(X[:, keep], columns=genes[keep]).groupby(key).sum()
    cnt = cnt.T.groupby(level=0).sum().T
    ob = pd.DataFrame({"donor": [k.split("|")[0] for k in cnt.index], "compartment": [k.split("|")[1] for k in cnt.index]},
                      index=cnt.index)
    ob["n_cells"] = oo.groupby(key).n_cells.sum().reindex(cnt.index).to_numpy()
    ob = ob[ob.n_cells >= MIN_NUCLEI]
    cnt = cnt.loc[ob.index]
    if a.velmeshev:  # neurons undivided, as Velmeshev's "neural cell"
        nk = ob.compartment.isin(["excitatory", "inhibitory"])
        key2 = np.where(nk, ob.donor + "|neuron", ob.index)
        cnt = cnt.groupby(key2).sum()
        ob = (ob.assign(compartment=np.where(nk, "neuron", ob.compartment)).groupby(key2)
              .agg(donor=("donor", "first"), compartment=("compartment", "first"), n_cells=("n_cells", "sum")))
        cnt = cnt.loc[ob.index]
    ob["age"] = np.log(ob.donor.map(don.age).astype(float))
    ob["sex"] = (ob.donor.map(don.sex) == "male").astype(float)
    print(f"adult table: {ob.donor.nunique()} donors, {len(ob)} rows, {cnt.shape[1]} genes; {(time.time() - t0) / 60:.1f} min",
          flush=True)
    cov = lambda g: dev.design(g, "age", 1, ("sex",))  # noqa: E731

    rng = np.random.default_rng(SEED)
    out = []
    for name, (n, thin) in designs.items():
        cls = list(thin)
        pool = ob[ob.compartment.isin(cls)]
        full = pool.groupby("donor").compartment.nunique()
        cand = full.index[full == len(cls)] if (full == len(cls)).sum() >= n else full.index
        for i in range(a.draws):
            pick = rng.choice(cand, n, replace=False)
            sub = pool[pool.donor.isin(pick)]
            c = cnt.loc[sub.index].to_numpy()
            f = sub.compartment.map(thin).to_numpy()[:, None]
            c = rng.binomial(np.round(c).astype(np.int64), np.broadcast_to(f, c.shape)).astype(float)
            C = pd.DataFrame(c, index=sub.index, columns=cnt.columns)
            obs = sub.copy()
            obs["depth"] = C.sum(1)
            obs["stratum"] = "s"
            # a compartment whose clock genes are not all at mean count >= 1 cannot get companions
            # (`log_mean` floor of `pseudo_waveforms`): not estimable, as it would be in the young donors
            readable = [k for k in cls if (obs.compartment == k).sum() >= 5
                        and (C.loc[obs.compartment == k, list(WF.genes)].mean(0) >= 1).all()]
            l1 = {f"L1:{k}": (obs.compartment == k, cov) for k in readable}
            l2 = {"L2": (obs.compartment.isin(readable), cov)} if len(readable) >= 2 else {}
            ne = [dict(test=f"L1:{k}", verdict="not estimable") for k in cls if k not in readable]
            ne += [] if l2 else [dict(test="L2", verdict="not estimable")]
            t1, t2, _ = dev.score(C, obs, l1, l2, WF, seed=SEED + i, n_perm=a.n_perm, n_pseudo=a.n_pseudo,
                                  n_perm_pseudo=200, jobs=a.jobs)
            fam = {k: v for k, v in (("L1", list(l1)), ("L2", list(l2))) if v}
            v = dev.verdicts(t1, t2, fam) if fam else pd.DataFrame(columns=["test", "verdict"])
            v = pd.concat([v, pd.DataFrame(ne)], ignore_index=True)
            out.append(v.assign(design=name, draw=i, n=n))
            print(f"{time.strftime('%H:%M:%S')} {name} draw {i + 1}/{a.draws}: "
                  + " ".join(f"{r.test}={r.verdict}" for r in v.itertuples()), flush=True)
        R = pd.concat(out)
        R.to_csv(out_dir / "draws.csv", index=False)
    P = (R.assign(pass_=R.verdict == "PASS").groupby(["design", "test"])
         .agg(n=("n", "first"), draws=("draw", "nunique"), pass_rate=("pass_", "mean"),
              median_stat=("stat", "median")).reset_index())
    P.to_csv(out_dir / "power.csv", index=False)
    print(P.round(3).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
