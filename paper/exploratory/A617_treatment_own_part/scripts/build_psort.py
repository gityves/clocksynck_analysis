"""A617 blind bundle: PSORT (E-MTAB-14509), psoriasis under adalimumab or ustekinumab: plaque at weeks 0, 1, 12 and uninvolved skin at weeks 0, 12.

Build only: no clock gene is related to anything. Labels are checked on plaque genes, sex genes and the genes that tell patients apart, with fixed rules
(`checks`), decided before any clock was read.

    python -I build_psort.py        # $SCCC_DATA/outputs_bundles/c617_emtab14509/{expr.parquet, meta.csv, bundle.json, PROVENANCE.md}
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts")]
import build_common as C  # noqa: E402
import bundle as B  # noqa: E402

NAME, ACC = "c617_emtab14509", "E-MTAB-14509"
BASE = f"https://www.ebi.ac.uk/biostudies/files/{ACC}/"
SETS = {"discovery": "Skin_raw_counts_d.txt", "replication": "Skin_raw_counts_r.txt"}
PLAQUE = ["S100A7", "S100A8", "S100A9", "S100A12", "DEFB4A", "KRT16", "PI3", "SERPINB4", "IL36G", "SPRR2A"]
COLUMN = {"Source Name": "sample", "Characteristics[individual]": "person", "Characteristics[organism part]": "part", "Factor Value[time]": "week", "Characteristics[drug]": "treatment",
          "Characteristics[psoriasis area severity index (pasi)]": "severity", "Characteristics[age]": "age", "Characteristics[sex]": "sex_code", "Characteristics[body mass index]": "bmi"}


def table():
    t = pd.read_csv(B.fetch(NAME, f"{BASE}{ACC}.sdrf.txt"), sep="\t", dtype=str).rename(columns=COLUMN)[list(COLUMN.values())]
    t = t[t.part != "Whole Blood"].copy()
    for c in ("week", "severity", "age", "sex_code", "bmi"):
        t[c] = pd.to_numeric(t[c])
    t["tissue"] = t.part.map({"Lesional Skin": "skin lesional", "Nonlesional Skin": "skin uninvolved"})
    t["treatment"] = t.treatment.str.lower()
    t["timepoint"] = np.where(t.week == 0, "baseline", "week " + t.week.astype(int).astype(str))
    v = t.drop_duplicates(["person", "week"]).pivot(index="person", columns="week", values="severity")
    better = 1 - v[12] / v[0]
    t["improvement"] = t.person.map(better)
    t["response"] = t.improvement.map(lambda x: "" if np.isnan(x) else "responder" if x >= .75 else "non-responder")
    t["age"] = t.person.map(t[t.week == 0].groupby("person").age.min())
    t["arm"], t["condition"] = np.where(t.tissue == "skin lesional", "case", "control"), "psoriasis"
    return t.set_index("sample", drop=False)


def counts(file):
    x = pd.read_csv(B.fetch(NAME, BASE + file), sep="\t", index_col=0)
    if x.index.duplicated().any() or x.columns.duplicated().any():
        raise ValueError(f"{file}: repeated genes or samples")
    return C.ensembl_to_symbol(x.T.astype(np.float32))


def alike(y, person, n=200):
    """Samples x patients: mean correlation of a sample with the other samples of every patient, on the genes that tell patients apart (learned three
    times, each time without the samples that sit with another patient)."""
    p = pd.factorize(person)[0]
    use, at = np.ones(len(p), bool), np.arange(len(p))
    for _ in range(3):
        m = y[use].groupby(p[use]).transform("mean")
        g = (m.var() / (y[use] - m).var()).nlargest(n).index
        r = np.corrcoef(((y[g] - y[g].mean()) / y[g].std()).to_numpy())
        M = np.array([[r[i, (p == q) & (at != i)].mean() for q in range(p.max() + 1)] for i in at])
        use = M.argmax(1) == p
    return M, p


def give_back(y, t):
    """Tubes exchanged between two patients (each sample unlike its own patient, < 0.3, and like the other one, > 0.5): their labels are exchanged."""
    t, moved = t.copy(), []
    for _, v in t.groupby("batch"):
        M, p = alike(y.loc[v.index], v.person)
        odd = [i for i in range(len(p)) if M[i, p[i]] < .3 and M[i].max() > .5]
        pairs = {(i, j) for i in odd for j in odd if i < j and M[i].argmax() == p[j] and M[j].argmax() == p[i]}
        if sorted(k for x in pairs for k in x) != odd:
            raise ValueError("a sample that sits with another patient has no partner")
        moved += [(v.index[i], v.index[j]) for i, j in pairs]
        own = M[np.arange(len(p)), p]
        print("likeness to the own patient, median and 1 %:", np.quantile(own, [.5, .01]).round(2).tolist(), "; to other patients, 99 %:", round(float(np.quantile(M[np.arange(M.shape[1])[None] != p[:, None]], .99)), 2))
    for a, b in moved:
        t.loc[[a, b], t.columns != "sample"] = t.loc[[b, a], t.columns != "sample"].to_numpy()
    print("tubes exchanged between two patients, labels given back:", moved)
    return t


def checks(x, t):
    """Labels corrected or samples left out by fixed rules, from genes outside the clock."""
    y = np.log2(1e6 * x.div(x.sum(axis=1), axis=0) + 1)
    t = give_back(y, t)
    male = y[[g for g in ("RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D") if g in y]].mean(axis=1)      # XIST is not in the files
    t["sex"] = np.where(male > male.quantile([.05, .95]).mean(), "M", "F")
    recorded = t.sex_code.map(t.groupby("sex_code").sex.agg(lambda v: v.mode()[0]))
    other = t.person[t.sex != recorded].unique()
    print("patients whose sex genes disagree with the record (severity and response left out):", {k: int((t.person == k).sum()) for k in other})
    t.loc[t.person.isin(other), ["severity", "improvement"]] = np.nan
    t.loc[t.person.isin(other), "response"] = ""
    s = y[[g for g in PLAQUE if g in y]].mean(axis=1)
    plaque = (t.tissue == "skin uninvolved") & (s > s[(t.week == 0) & (t.tissue == "skin lesional")].quantile(.05))
    print("uninvolved skin that is a plaque by its genes, left out:", list(t.index[plaque]))
    t = t[~plaque]
    w = t.assign(s=s).pivot_table(index="person", columns=["week", "tissue"], values="s")
    for week in (0, 12):
        d = (w[week]["skin lesional"] - w[week]["skin uninvolved"]).dropna()
        print(f"week {week}: plaque genes, plaque minus uninvolved (log2): median {d.median():.2f}, smallest {d.min():.2f}, below 0 in {(d < 0).sum()} of {len(d)}")
    return x.loc[t.index], t


def main():
    t, X = table(), {}
    for batch, file in SETS.items():
        x = counts(file)
        x = x.loc[x.index.isin(t.index)]
        t.loc[x.index, "batch"] = batch
        X[batch] = x
        print(batch, x.shape, "median library", int(x.sum(axis=1).median()))
    if t.batch.isna().any():
        raise ValueError(f"{int(t.batch.isna().sum())} samples without counts")
    both = X["discovery"].columns.intersection(X["replication"].columns)
    for batch, x in X.items():
        cpm = 1e6 * x.div(x.sum(axis=1), axis=0).median()
        print(f"{batch}: genes with a median of 5 CPM {int((cpm >= 5).sum())}, of them not in both files: {int((cpm.drop(both) >= 5).sum())}")
    x = pd.concat([v[both] for v in X.values()])
    t = t.loc[x.index]
    x, t = checks(x, t)
    d = B.ROOT / NAME
    keep = ["sample", "person", "tissue", "arm", "condition", "timepoint", "week", "treatment", "response", "improvement", "severity", "age", "sex", "bmi", "batch"]
    x.astype(np.float32).to_parquet(d / "expr.parquet")
    t[keep].to_csv(d / "meta.csv", index=False)
    notes = ("Authors' Kallisto counts per gene (Ensembl 91 ids mapped to symbols with the NCBI annotation, summed); discovery on HiSeq, replication on NovaSeq 6000 (batch). arm = control for the patient's own uninvolved skin. "
             "response = PASI at week 12 lower by >= 75 %. No placebo arm, no hour of biopsy. Blood libraries left out. Three pairs of tubes exchanged between patients given back, two uninvolved biopsies that are plaques by their genes left out, severity of two patients with exchanged records left out (build_psort.py).")
    (d / "bundle.json").write_text(json.dumps(dict(name=NAME, acc=ACC, kind="counts", title="Psoriasis plaque and uninvolved skin under adalimumab or ustekinumab (PSORT)", cls="psoriasis",
                                                   gtex="Skin - Not Sun Exposed (Suprapubic)", design="treatment", samples=len(t), genes=x.shape[1], notes=notes), indent=1))
    log = json.loads((B.raw(NAME) / "downloads.json").read_text())
    (d / "PROVENANCE.md").write_text(f"# {NAME}: PSORT, {ACC}\n\nOpen data (Rider et al. 2026, doi 10.1038/s43856-025-01325-4), parsed only, built with `A617_treatment_own_part/scripts/build_psort.py`.\n\n"
                                     + "".join(f"- {k}: {v['url']} ({v['date']}, {v['bytes']} bytes), sha256 {v['sha256']}\n" for k, v in log.items()))
    print(t.groupby(["batch", "tissue", "week"]).size().unstack().to_string())
    here = [g for g in B.CLOCK_GENES if g in x.columns]
    print(len(t), "samples,", t.person.nunique(), "patients,", x.shape[1], "genes, clock genes", len(here), "of", len(B.CLOCK_GENES))


if __name__ == "__main__":
    main()
