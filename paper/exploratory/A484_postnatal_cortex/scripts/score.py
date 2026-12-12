"""A484 scoring (registered in `paper/docs/registered_experiments.md`, a00586e): clock-shaped covariation (L1 signed
coherence, `common.development`) per cortical cell class in the first year of life (PsychAD HBCC) and across birth
within one study (Velmeshev 2023, 10x 3' v2).

    python score.py [--jobs 8] [--check]      (through paper/common/run.sh)
--check: the whole pipeline on clock genes permuted across donors within class (must not pass), small settings.
Outputs (`../output/score/`, `score_check/` with --check): design.csv, l1.csv, verdicts.csv, hypotheses.csv.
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
sys.path.insert(0, str(HERE.parent))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import development as dev  # noqa: E402
from power import CLASSES, MIN_NUCLEI, SRC, VCLS, VEL, klass  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED = 4840
WF = cs.gtex()
WF12 = WF.drop(["ARNTL", "CIART"])  # not measured in Velmeshev 2023 (zero counts in every nucleus)
LMP = {w: i for i, w in enumerate(("fourth", "fifth", "sixth", "seventh", "eighth", "ninth"), 4)}
FAMILIES = {"control HBCC 5-18": ("HBCC", "5-18", ["OPC", "astrocyte", "excitatory", "inhibitory"]),
            "H484.1 HBCC 0-1": ("HBCC", "0-1", ["OPC", "excitatory", "inhibitory"]),
            "H484.2a Velmeshev 0-18": ("Velmeshev", "0-18", ["neuron", "astrocyte", "OPC"]),
            "H484.2b Velmeshev prenatal": ("Velmeshev", "prenatal", ["neuron", "astrocyte", "OPC"])}
DESCRIPTIVE = {"HBCC 1-5": ("HBCC", "1-5", ["OPC", "astrocyte", "endothelial", "inhibitory", "microglia"]),
               "Velmeshev 0-1": ("Velmeshev", "0-1", ["neuron", "astrocyte", "OPC"])}


def age_years(s: str) -> float:
    """Years after birth; prenatal LMP months as negative (month - 10) / 12 (ordering only)."""
    m = re.match(r"(\d+)-year-old", s)
    if m:
        return float(m.group(1))
    m = re.match(r"(\d+)-month-old", s)
    if m:
        return float(m.group(1)) / 12
    m = re.match(r"(\w+) LMP month", s)
    return (LMP[m.group(1)] - 10) / 12 if m and m.group(1) in LMP else np.nan


def bin_of(a: float) -> str:
    return ("prenatal" if a < 0 else "0-1" if a < 1 else "1-5" if a < 5 else "5-18" if a < 18 else "adult")


def in_bin(years: pd.Series, b: str) -> pd.Series:
    lo, hi = {"prenatal": (-9, 0), "0-1": (0, 1), "1-5": (1, 5), "5-18": (5, 18), "0-18": (0, 18)}[b]
    return (years >= lo) & (years < hi)


def load(path, donors, cls_of):
    """Genome-wide counts per donor x class (summed over regions and cell types), obs with nuclei, depth, age, sex."""
    A = ad.read_h5ad(path / "pseudobulk.h5ad", backed="r")
    o = A.obs.copy()
    o["cls"] = o.cell_type.astype(str).map(cls_of)
    donors = donors.set_axis(donors.index.astype(str))
    sel = o.cls.notna() & o.donor_id.astype(str).isin(donors.index)
    idx = np.flatnonzero(sel.to_numpy())
    X = A.X[idx]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    oo = o.iloc[idx]
    key = (oo.donor_id.astype(str) + "|" + oo.cls).to_numpy()
    genes = A.var.feature_name.astype(str).map(canonical).to_numpy()
    keep = (X.mean(0) >= 0.5) | np.isin(genes, WF.genes)
    cnt = pd.DataFrame(X[:, keep], columns=genes[keep]).groupby(key).sum()
    cnt = cnt.T.groupby(level=0).sum().T
    ob = pd.DataFrame({"donor": [k.split("|")[0] for k in cnt.index],
                       "compartment": [k.split("|")[1] for k in cnt.index]}, index=cnt.index)
    ob["n_cells"] = oo.groupby(key).n_cells.sum().reindex(cnt.index).to_numpy()
    ob["depth"] = oo.groupby(key).depth.sum().reindex(cnt.index).to_numpy()
    ob = ob[ob.n_cells >= MIN_NUCLEI]
    ob["years"] = ob.donor.map(donors.years).astype(float)
    ob["bin"] = ob.years.map(bin_of)
    ob["sex"] = (ob.donor.map(donors.sex) == "male").astype(float)
    return cnt.loc[ob.index], ob


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    limit_threads(2)
    out = OUT / ("score_check" if a.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    n_perm, n_pseudo, n_perm_pseudo = (500, 20, 100) if a.check else (10000, 200, 1000)
    t0 = time.time()
    hd = pd.read_csv(SRC / "donors.csv").set_index("donor_id")
    hd = hd[hd.disease == "normal"].assign(years=lambda d: d.development_stage.astype(str).map(age_years))
    hd = hd[hd.years < 18]
    vd = pd.read_csv(VEL / "donors.csv").set_index("donor_id")
    vd = vd[(vd.dataset == "Velmeshev") & (vd.assay == "10x 3' v2")]
    vd = vd.assign(years=vd.development_stage.astype(str).map(age_years))
    vd = vd[vd.years < 18]
    data = {"HBCC": load(SRC, hd, klass), "Velmeshev": load(VEL, vd, VCLS.get)}
    print(f"loaded {(time.time() - t0) / 60:.1f} min", flush=True)

    rows, l1_all, design = [], [], []
    rng = np.random.default_rng([SEED, 9])
    for j, (name, (src, b, cls)) in enumerate({**FAMILIES, **DESCRIPTIVE}.items()):
        cnt, ob = data[src]
        wf = WF12 if src == "Velmeshev" else WF
        obs = ob[in_bin(ob.years, b) & ob.compartment.isin(cls)].copy()
        if b == "prenatal":
            obs["age"] = obs.years  # LMP month order
        else:
            obs["age"] = np.log(obs.years + 0.1)
        C = cnt.loc[obs.index].copy()
        if a.check:  # destroy the clock: each clock gene permuted across donors on its own, within class
            for k, g in obs.groupby("compartment").groups.items():
                for gene in wf.genes:
                    C.loc[g, gene] = C.loc[g, gene].to_numpy()[rng.permutation(len(g))]
        readable = [k for k in cls if (obs.compartment == k).sum() >= 5
                    and (C.loc[obs.compartment == k, list(wf.genes)].mean(0) >= 1).all()]
        for k in cls:
            m = obs.compartment == k
            design.append(dict(family=name, cls=k, donors=int(m.sum()), nuclei_median=float(obs[m].n_cells.median())
                               if m.any() else np.nan, readable=k in readable))
        cov = lambda g: dev.design(g, "age", 1, ("sex",))  # noqa: E731
        l1 = {f"{name} | {k}": (obs.compartment == k, cov) for k in readable}
        if not l1:
            continue
        t1, _, _ = dev.score(C, obs, l1, {}, wf, seed=SEED + j, n_perm=n_perm, n_pseudo=n_pseudo,
                             n_perm_pseudo=n_perm_pseudo, jobs=a.jobs)
        l1_all.append(t1.assign(family=name))
        v = dev.verdicts(t1, pd.DataFrame(), {name: list(l1)})
        rows.append(v)
        print(f"{time.strftime('%H:%M:%S')} {name}: " + " ".join(f"{r.test.split(' | ')[1]}={r.verdict}"
                                                                for r in v.itertuples()), flush=True)
    pd.DataFrame(design).to_csv(out / "design.csv", index=False)
    L1 = pd.concat(l1_all)
    L1.to_csv(out / "l1.csv", index=False)
    V = pd.concat(rows)
    V.to_csv(out / "verdicts.csv", index=False)

    # registered reading
    fam = V.groupby("hypothesis").agg(any_pass=("verdict", lambda v: (v == "PASS").any()), p_min=("p_holm", "min"))
    H = []
    ctrl = bool(fam.loc["control HBCC 5-18", "any_pass"]) if "control HBCC 5-18" in fam.index else False
    ps = {h: float(fam.loc[h, "p_min"]) if h in fam.index else 1.0 for h in ("H484.1 HBCC 0-1", "H484.2a Velmeshev 0-18")}
    order = sorted(ps, key=ps.get)
    holm = dict(zip(order, np.minimum(1, np.maximum.accumulate([ps[h] * (len(order) - i) for i, h in enumerate(order)]))))
    for h in ("H484.1 HBCC 0-1", "H484.2a Velmeshev 0-18"):
        ok = h in fam.index and bool(fam.loc[h, "any_pass"]) and holm[h] < 0.05
        H.append(dict(hypothesis=h, family_p_holm=holm[h], verdict=("not interpreted (control failed)" if not ctrl
                                                                     else "PASS" if ok else "FAIL")))
    pre = bool(fam.loc["H484.2b Velmeshev prenatal", "any_pass"]) if "H484.2b Velmeshev prenatal" in fam.index else False
    post = H[1]["verdict"] == "PASS"
    H.append(dict(hypothesis="H484.2b Velmeshev prenatal", family_p_holm=np.nan,
                  verdict=("not interpreted (control failed)" if not ctrl else "present before birth" if pre
                           else "absent before birth (adult-sized clock)" if post else "not decided (postnatal failed)")))
    H.insert(0, dict(hypothesis="control HBCC 5-18", family_p_holm=np.nan, verdict="PASS" if ctrl else "FAIL"))
    pd.DataFrame(H).to_csv(out / "hypotheses.csv", index=False)
    pd.set_option("display.width", 250)
    print(pd.DataFrame(H).to_string(index=False))
    print(L1[["test", "n", "C", "p", "matched_q95", "responsive_q95", "matched_pct", "responsive_pct",
              "clock_specific"]].round(3).to_string(index=False))
    print(f"done {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
