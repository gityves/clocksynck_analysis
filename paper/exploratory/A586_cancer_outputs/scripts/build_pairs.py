"""A586: tumour / adjacent normal pairs of TCGA (recount3) and CPTAC (counts cached by A186) as bundles of A582."""
import json
import sys
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np
import pandas as pd
from bundle import ROOT
from common.datasets.tcga_paired import build as B

TCGA = "BLCA BRCA COAD HNSC KICH KIRC KIRP LIHC LUAD LUSC PRAD STAD THCA UCEC".split()
CPTAC = "CCRCC HNSCC LSCC LUAD PDAC UCEC STAD SKCM".split()


def save(name, tumour, normal, persons, age, source):
    d = ROOT / name
    d.mkdir(parents=True, exist_ok=True)
    x = pd.concat([tumour, normal])
    x.index = [f"{p}|T" for p in persons] + [f"{p}|N" for p in persons]
    n = len(persons)
    m = pd.DataFrame(dict(sample=x.index, person=list(persons) * 2, tissue=["tumour"] * n + ["adjacent normal"] * n, arm=["case"] * n + ["control"] * n,
                          condition=name, timepoint=np.nan, response=np.nan, severity=np.nan, age=list(age) * 2, sex=np.nan, batch=np.nan))
    x.astype(np.float32).to_parquet(d / "expr.parquet")
    m.to_csv(d / "meta.csv", index=False)
    (d / "bundle.json").write_text(json.dumps(dict(name=name, kind="counts", source=source)))
    (d / "PROVENANCE.md").write_text(f"{name}: pairs built by paper/exploratory/A586_cancer_outputs/scripts/build_pairs.py from {source}\n")
    print(name, n, "pairs", x.shape[1], "genes", flush=True)


for c in TCGA:
    t, n, ct, cn = B._pairs(c)
    save(f"tcga_{c.lower()}", ct, cn[ct.columns], t.patient, pd.to_numeric(t.age, errors="coerce"), "$SCCC_DATA/tcga/recount3 (G029)")
for c in CPTAC:
    z = np.load(HERE.parents[2] / f"A186_cptac_c1/output/cache/{c}.npz", allow_pickle=False)
    if len(z["cases"]) < 15:
        print(c, len(z["cases"]), "pairs: skipped")
        continue
    f = lambda a: pd.DataFrame(z[a], columns=z["genes"].astype(str))   # noqa: E731
    save(f"cptac_{c.lower()}", f("ct"), f("cn"), z["cases"].astype(str), [np.nan] * len(z["cases"]), f"$SCCC_DATA/cptac_{c} (GDC STAR counts, A186)")
