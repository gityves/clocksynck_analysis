"""A479: compass on the diseases read only with the A17 anchored model (disease scan).

Every design is called as a user would call compass: public API, the table as stored (`common.data.load`), mode
"paper", seed 0, outputs in output/<design>/ (`to_dir`). The registered choices (targets, controls, covariates,
strata) are in `DESIGNS` and `REGISTERED`; nothing here is tuned per design beyond what the amendment fixes.

    python scan.py inventory [designs ...]            # inputs only, no statistic: output/inventory.csv
    python scan.py power <design> [--mode fast]       # power note (power_only=True): output_power/<design>/
    python scan.py score <design> [--caliper 0.2]     # the registered run: output/<design>[_cal02]/
    python scan.py list

Public data only. Designs: see `DESIGNS` (the amendment A479 in docs/registered_experiments.md).
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ["A479_OUT"]) if "A479_OUT" in os.environ else HERE.parent / "output"  # A511: A479_OUT=output_a511
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(PAPER / "common/datasets/_bulk_common"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import data  # noqa: E402
from common.paths import DATA  # noqa: E402

JOBS = 4


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def friction(design, stage, kind, note):
    f = OUT / "friction.csv"
    f.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([dict(design=design, stage=stage, kind=kind, note=note)]).to_csv(
        f, mode="a", header=not f.exists(), index=False)


# ---- loaders -----------------------------------------------------------------------------------------------------
def _keep(pb, donors, col, levels=None):
    """Rows and donors with a label in `col` (levels: the two arms kept)."""
    d = donors[donors[col].notna()]
    if levels is not None:
        d = d[d[col].isin(levels)]
    pb = pb[pb.donor.isin(d.index)].reset_index(drop=True)
    return pb, d.loc[sorted(pb.donor.unique())]


def ibdverse_sex(donors):
    """Sex of IBDverse donors from the ArrayExpress individual table (E-MTAB-16986); ids `ibdverse:<id>`."""
    f = DATA / "inflammation_scout/E-MTAB-16986/individual_metadata.tsv"
    m = pd.read_csv(f, sep="\t").set_index("individual_id")
    return pd.Series(donors.index.str.replace("ibdverse:", "", regex=False), index=donors.index).map(m.sex)


def crohn(col):
    def f():
        pb, d = data.load("ibd_ileum_genome")
        d = d.copy()
        d["sex"] = ibdverse_sex(d)
        pb, d = _keep(pb, d, col)
        return dict(data=pb, donors=d, groups=col, levels=("control", "case"), tissue="ileum",
                    covariates=["age", "sex"])
    return f


def ia_crohn():
    pb, d = data.load("ia_crohn")
    pb, d = _keep(pb, d, "ia_crohn")
    return dict(data=pb, donors=d, groups="ia_crohn", levels=("control", "case"), tissue="ileum",
                covariates=["age", "sex"])


def heart(name, col, genome=True, pooled=False):
    """Strata holding both arms only (the v2 assay holds controls only). Cross-study table: the stratum is the assay
    (study prefix and suspension dropped), so the study stays confounded with the arm (sensitivity, descriptive)."""
    def f():
        pb, d = data.load(f"{name}_genome" if genome else name)
        pb, d = _keep(pb, d, col)
        if name == "heart_dcm_healthy":
            pb = pb.assign(stratum="all" if pooled else pb.stratum.str.split("|").str[1])
        arms = pb.assign(arm=pb.donor.map(d[col])).groupby("stratum").arm.nunique()
        pb, d = _keep(pb[pb.stratum.isin(arms.index[arms == 2])], d, col)
        return dict(data=pb, donors=d, groups=col, levels=("control", "case"), tissue="heart",
                    covariates=["age", "sex"])
    return f


# Fibrosis stage as recorded by the four studies -> numeric stage (range midpoint; cirrhosis = F4). Fixed before scoring.
FIBROSIS = {"0.0": 0, "1.0": 1, "2.0": 2, "3.0": 3, "4.0": 4, "0": 0, "1": 1, "2": 2, "3": 3, "4": 4, "F0": 0,
            "F0-1": 0.5, "F0-2 (not MASH)": 1, "F2-3": 2.5, "F3": 3, "F4": 4, "Cirrhosis": 4}


def masld(route):
    """Living-donor controls excluded (procurement); stratum = study (the table's own). Age is missing for most
    patients (not a matching covariate; stated as a limit)."""
    def f():
        pb, d = data.load("masld_pooled_genome")
        d = d[~d.living_donor.astype(bool)].copy()
        if route == "fibrosis":
            d["fibrosis_stage"] = d.fibrosis.astype(str).map(FIBROSIS)
            unmapped = d.fibrosis.notna() & d.fibrosis_stage.isna()
            if unmapped.any():
                raise ValueError(f"unmapped fibrosis labels: {sorted(d.fibrosis[unmapped].astype(str).unique())}")
            pb, d = _keep(pb, d, "fibrosis_stage")
            return dict(data=pb, donors=d, exposure="fibrosis_stage", tissue="liver")
        pb, d = _keep(pb, d, route)
        return dict(data=pb, donors=d, groups=route, levels=("control", "case"), tissue="liver")
    return f


def taurus(route):
    """Unit = biopsy; endoscopy = patient x timepoint; only endoscopies with an inflamed and a non-inflamed biopsy;
    stratum = gut site, person = patient."""
    def f():
        pb, d = data.load("taurus_genome")
        d = d.copy()
        d["endoscopy"] = d.patient.astype(str) + "@" + d.timepoint.astype(str)
        both = d.groupby("endoscopy").inflammation.nunique()
        d = d[d.endoscopy.isin(both.index[both == 2])]
        # stratum stays the gut site (the table's own): endoscopy intercepts would remove the shared hour itself
        # (its biopsies share the time); person = patient keeps the label permutations within a patient
        pb = pb[pb.donor.isin(d.index)].reset_index(drop=True)
        d = d.loc[sorted(pb.donor.unique())]
        kw = dict(data=pb, donors=d, person="patient", tissue="gut")
        if route == "groups":
            kw.update(groups="inflammation", levels=tuple(sorted(d.inflammation.unique(), key=_non_first)))
        else:
            kw.update(exposure="inflammation_score")
        return kw
    return f


def _non_first(v):
    return 0 if str(v).lower().startswith("non") else 1


def taurus_pair(cls):
    """A53 design, one class: inflamed vs non-inflamed biopsy of one endoscopy as two compartments of a donor
    (= endoscopy), the absolute paired route (the E4 / lesion form)."""
    def f():
        kw = taurus_pairs()
        t = kw["data"]
        kw["data"] = t[t.compartment.isin([f"inf:{cls}", f"non:{cls}"])].reset_index(drop=True)
        kw["pairs"] = {f"inf:{cls}": f"non:{cls}"}
        return kw
    return f


def taurus_pairs():
    """A53 companion: each class's inflamed vs non-inflamed biopsy of one endoscopy (state:class compartments)."""
    pb, d = data.load("taurus_genome")
    d = d.copy()
    d["endoscopy"] = d.patient.astype(str) + "@" + d.timepoint.astype(str)
    pb = pb.copy()
    pb["state"] = pb.donor.map(d.inflammation).map(lambda v: "non" if _non_first(v) == 0 else "inf")
    pb["endoscopy"] = pb.donor.map(d.endoscopy)
    genes = [c for c in pb.columns if c not in ("donor", "compartment", "stratum", "n_cells", "depth", "state",
                                                "endoscopy")]
    agg = pb.groupby(["endoscopy", "compartment", "state"])[genes + ["n_cells", "depth"]].sum().reset_index()
    agg["compartment"] = agg.state + ":" + agg.compartment.str.replace("gut:", "", regex=False)
    agg = agg.rename(columns={"endoscopy": "donor"}).drop(columns="state")
    classes = sorted({c.split(":", 1)[1] for c in agg.compartment})
    pairs = {f"inf:{c}": f"non:{c}" for c in classes}
    return dict(data=agg, pairs=pairs, anchors=None)


def gse266616():
    """Blind replication of TAURUS, gate only (A230: 8 eligible patients failed): inflamed vs reference biopsy of
    one patient; stratum = site (table), person = patient."""
    pb, d = data.load("ibd_gse266616")
    pb, d = _keep(pb, d, "arm", ("reference", "inflamed"))
    return dict(data=pb, donors=d, groups="arm", levels=("reference", "inflamed"), person="patient", tissue="gut")


def gut_series():
    from bulk_tables import META, read_all_genes  # noqa: F401
    return sorted(p.stem for p in (DATA / "ibd_bulk/processed").glob("GSE*.parquet"))


def gut_pair(acc, same_segment=False, disease=None):
    """One series: a patient's inflamed and non-inflamed samples (counts summed, log values averaged, as A475)."""
    def f():
        from bulk_tables import META, read_all_genes
        x = read_all_genes(DATA / "ibd_bulk/processed" / f"{acc}.parquet", META)
        if disease is not None:
            x = x[x.disease.astype(str) == disease]
        if same_segment and "same_segment" in x:
            x = x[x.same_segment.astype(bool)]
        genes = [c for c in x.columns if c not in META and c not in ("same_segment",)]
        genes = [g for g in genes if pd.api.types.is_numeric_dtype(x[g])]
        counts = str(x.value_type.iloc[0]) == "counts"
        key = [x.patient.astype(str).to_numpy(), x.status.to_numpy()]
        v = x[genes].astype(float)
        agg = v.groupby(key).sum() if counts else v.groupby(key).mean()
        both = agg.groupby(level=0).size()
        agg = agg.loc[both.index[both == 2]]
        agg.index = [f"{p}|{c}" for p, c in agg.index]
        sh = pd.DataFrame(dict(donor=[i.split("|")[0] for i in agg.index],
                               compartment=[i.split("|")[1] for i in agg.index]), index=agg.index)
        return dict(data=agg, samples=sh, donor="donor", compartment="compartment",
                    values="counts" if counts else "log2", pairs={"lesional": "nonlesional"}, anchors=None)
    return f


def tier2(name, col, tissue, covariates=None, stratum=None, levels=("control", "case"), strata=None, crossing=False):
    """`strata`: keep only these strata (a source that holds one arm only is not crossed by the groups); `crossing`:
    keep only the strata that hold both arms (procurement stratified, never regressed out)."""
    def f():
        pb, d = data.load(name)
        if strata is not None:
            pb = pb[pb.stratum.isin(strata)]
        pb, d = _keep(pb, d, col, levels)
        if crossing:
            arms = pb.assign(arm=pb.donor.map(d[col])).groupby("stratum").arm.nunique()
            pb, d = _keep(pb[pb.stratum.isin(arms.index[arms == 2])], d, col, levels)
        kw = dict(data=pb, donors=d, groups=col, levels=levels, tissue=tissue)
        if covariates:
            kw["covariates"] = [c for c in covariates if c in d]
        if stratum:
            kw["stratum"] = stratum
        return kw
    return f


DESIGNS = {
    # tier 1
    "crohn_inflamed": crohn("ibd_crohn_inflamed"),
    "crohn_uninflamed": crohn("ibd_crohn_uninflamed"),
    "crohn_all": crohn("ibd_crohn"),
    "ia_crohn": ia_crohn,
    "taurus_groups": taurus("groups"),
    "taurus_exposure": taurus("exposure"),
    "taurus_pairs": taurus_pairs,
    "gse266616": gse266616,
    **{f"taurus_pair_{c}": taurus_pair(c) for c in ("epithelial", "fibroblast", "endothelial", "mural", "myeloid",
                                                     "T", "B_plasma")},
    "heart_dcm": heart("heart_dcm", "dcm"),
    "heart_dcm_healthy": heart("heart_dcm_healthy", "dcm_healthy"),
    "heart_dcm_healthy_pooled": heart("heart_dcm_healthy", "dcm_healthy", pooled=True),  # descriptive: assay, study = arm
    "heart_myocarditis": heart("heart_myocarditis", "myocarditis"),
    "masld_fibrosis": masld("fibrosis"),
    "masld_d2": masld("arm_d2"),
    # tier 2
    "ckd_kpmp": tier2("kidney_sc_genome", "ckd_sc", "kidney", ["age", "sex"], strata=["10x 3' v3|KPMP"]),
    "islets_t2d": tier2("islets_genome", "islets_t2d", "pancreas", ["age", "sex"]),
    "endometriosis": tier2("endometrium_genome", "endometriosis", "endometrium"),
    "lung_hlca_fibrotic": tier2("hlca_fibrotic_genome", "hlca_fibrotic", "lung", None, crossing=True),  # age, sex missing for 76 of 97
    "lung_natri_ild": tier2("lung_natri_genome", "ild_natri", "lung", ["age", "sex"], crossing=True),
    "skin_ad": tier2("skin_ad", "skin_ad", "skin"),
    "skin_ad_nonlesional": tier2("skin_ad_nonlesional", "skin_ad_nonlesional", "skin"),
}
for _acc in ("GSE107499", "GSE179285", "GSE193677", "GSE208303", "GSE66407", "GSE95095"):
    DESIGNS[f"gut_{_acc}"] = gut_pair(_acc)
    DESIGNS[f"gut_{_acc}_same_segment"] = gut_pair(_acc, same_segment=True)
for _acc in ("GSE179285", "GSE193677", "GSE66407"):  # series holding both diseases: descriptive CD / UC split
    for _dis in ("CD", "UC"):
        DESIGNS[f"gut_{_acc}_{_dis}"] = gut_pair(_acc, disease=_dis)

# Registered choices (A479): targets declared before scoring, controls on the same permutations. Filled from the
# amendment; a design absent here is run without `declared` (every call exploratory) and reported descriptively.
REGISTERED: dict[str, dict] = {
    # P1 (blind): stem coupling, Crohn's inflamed ileum vs healthy (IBDverse), matched on age and sex
    "crohn_inflamed": dict(declared=[("ileum:stem", "coupling")]),
    # P2-P5 (P2, P3 partly seen: A45 arm couplings; P4, P5 blind): TAURUS inflamed vs non-inflamed biopsies of one
    # endoscopy, person = patient, stratum = site
    "taurus_groups": dict(declared=[("gut:endothelial", "coupling"), ("gut:mural", "coupling"),
                                    ("gut:mural", "offset"), ("gut:fibroblast", "offset")]),
}
# P6 (blind): pooled core-loop paired offset of the bulk gut pairs (inverse variance over the series whose gate passes,
# `report.py`); the per-series runs are DESIGNS gut_<series>.
PRIMARIES = [("crohn_inflamed", "ileum:stem", "coupling"), ("taurus_groups", "gut:endothelial", "coupling"),
             ("taurus_groups", "gut:mural", "coupling"), ("taurus_groups", "gut:mural", "offset"),
             ("taurus_groups", "gut:fibroblast", "offset"), ("gut_pooled", "lesional vs nonlesional", "offset_core")]


# ---- inventory (no statistic) -------------------------------------------------------------------------------------
def smd(x, g, levels):
    """Standardised mean difference of a covariate between the two arms (categories: max over levels)."""
    a, b = x[g == levels[0]], x[g == levels[1]]
    if not pd.api.types.is_numeric_dtype(x):
        return max(abs(float((a == v).mean()) - float((b == v).mean())) /
                   max(np.sqrt(((a == v).mean() * (1 - (a == v).mean()) + (b == v).mean() * (1 - (b == v).mean())) / 2), 1e-9)
                   for v in x.dropna().unique())
    s = np.sqrt((a.var() + b.var()) / 2)
    return float(abs(a.mean() - b.mean()) / s) if s > 0 else np.nan


def inventory(names):
    from clocksync import anchors as A
    from clocksync.pairwise import responsive_pool
    wf = cs.gtex()
    rows = []
    for n in names:
        try:
            kw = DESIGNS[n]()
        except Exception as e:  # a table not built yet
            rows.append(dict(design=n, status=f"not loaded: {type(e).__name__}: {str(e)[:120]}"))
            continue
        t, d = kw["data"], kw.get("donors")
        r = dict(design=n, status="ok")
        if "samples" in kw:  # bulk pairs
            sh = kw["samples"]
            r.update(units=sh.donor.nunique(), compartments="lesional/nonlesional", genes=t.shape[1],
                     values=kw["values"])
            rows.append(r)
            continue
        genes = [c for c in t.columns if c not in ("donor", "compartment", "stratum", "n_cells", "depth")
                 and pd.api.types.is_numeric_dtype(t[c])]
        r["genes"] = len(genes)
        r["genome"] = len(genes) >= 1000
        r["units"] = t.donor.nunique()
        if d is not None and "groups" in kw:
            g = d[kw["groups"]]
            r["arms"] = "; ".join(f"{k} {int((g == k).sum())}" for k in kw["levels"])
            per = t.assign(arm=t.donor.map(g)).groupby(["compartment", "arm"]).donor.nunique().unstack()
            r["per_compartment"] = "; ".join(f"{c.split(':')[-1]} " + "/".join(str(int(np.nan_to_num(per.loc[c].get(k, 0))))
                                             for k in kw["levels"]) for c in per.index)
            for c in kw.get("covariates", []):
                if c in d:
                    r[f"smd_{c}"] = round(smd(d[c], g, kw["levels"]), 3)
                    r[f"missing_{c}"] = int(d[c].isna().sum())
        elif d is not None and "exposure" in kw:
            x = d[kw["exposure"]]
            r["arms"] = f"exposure {kw['exposure']}: " + "; ".join(f"{k} {v}" for k, v in x.value_counts().sort_index().items())
            per = t.groupby("compartment").donor.nunique()
            r["per_compartment"] = "; ".join(f"{c.split(':')[-1]} {v}" for c, v in per.items())
        else:
            per = t.groupby("compartment").donor.nunique()
            r["per_compartment"] = "; ".join(f"{c.split(':')[-1]} {v}" for c, v in per.items())
        if "person" in kw and d is not None:
            r["persons"] = d[kw["person"]].nunique()
        if "stratum" in t:
            r["strata"] = t.stratum.nunique()
        comps = sorted(t.compartment.unique())
        if kw.get("anchors", "auto") == "auto":
            anc, rule, _ = A.resolve(comps, tissue=kw.get("tissue"))
            r["anchor_candidates"] = ", ".join(anc)
            r["anchor_rule"] = rule
            fam = {a: A.family_of(a) for a in anc}
            r["anchor_families"] = ", ".join(f"{a.split(':')[-1]}={f}" for a, f in fam.items())
        else:
            r["anchor_candidates"] = "none (paired route)" if kw.get("pairs") else str(kw.get("anchors"))
        if r["genome"]:
            r["responsive_expressed"] = int(responsive_pool(t, wf))
            r["responsive_broad_used"] = r["responsive_expressed"] < len(wf.genes)
        rows.append(r)
        log(f"inventory {n}: {r.get('units')} units, {r.get('genes')} genes")
    out = pd.DataFrame(rows)
    f = OUT / "inventory.csv"
    if f.exists():
        old = pd.read_csv(f)
        out = pd.concat([old[~old.design.isin(out.design)], out], ignore_index=True)
    out.to_csv(f, index=False)
    return out


# ---- compass runs ------------------------------------------------------------------------------------------------
def commit():
    return subprocess.run(["git", "-C", str(Path(cs.__file__).resolve().parents[2]), "rev-parse", "--short", "HEAD"],
                          capture_output=True, text=True).stdout.strip()


def run(name, power=False, mode="paper", caliper=None):
    kw = DESIGNS[name]()
    kw.update(REGISTERED.get(name, {}))
    data_ = kw.pop("data")
    if caliper is not None:
        kw["match_caliper"] = caliper
    base = HERE.parent / ("output_power" if power else "output")
    tag = name + (f"_cal{int(round(caliper * 10)):02d}" if caliper is not None else "") + \
        ("_fast" if mode == "fast" and not power else "")
    out = base / tag
    t0 = time.time()
    log(f"compass {tag}: start ({mode} mode, power_only {power}, n_jobs {JOBS}, clocksync {commit()}); "
        f"options {sorted(k for k in kw)}")
    res = cs.compass(data_, mode=mode, seed=0, n_jobs=JOBS, out_dir=out, power_only=power, **kw)
    dt = time.time() - t0
    res.to_dir(out)
    f = base / "timing.csv"
    pd.DataFrame([dict(name=tag, seconds=round(dt), n_jobs=JOBS, mode=mode, caliper=caliper,
                       clocksync=commit())]).to_csv(f, mode="a", header=not f.exists(), index=False)
    log(f"compass {tag}: done in {dt / 60:.1f} min")
    return res


def main():
    global JOBS
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("inventory", "power", "score", "list"))
    ap.add_argument("designs", nargs="*")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--mode", default="paper", choices=("paper", "fast"))
    ap.add_argument("--caliper", type=float)
    a = ap.parse_args()
    JOBS = a.jobs
    limit_threads(1 if JOBS > 1 else 4)
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    OUT.mkdir(exist_ok=True)
    if a.what == "list":
        print("\n".join(DESIGNS))
    elif a.what == "inventory":
        print(inventory(a.designs or list(DESIGNS)).to_string())
    else:
        for n in a.designs:
            run(n, power=a.what == "power", mode=a.mode, caliper=a.caliper)


if __name__ == "__main__":
    main()
