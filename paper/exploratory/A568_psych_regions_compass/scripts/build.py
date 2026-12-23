"""A568: pseudobulk tables of the multi-region psychiatric cohorts (region = compartment, cohort = stratum).

GSE80655 and GSE202537: deposited counts. GSE102556: deposited linear FPKM (A253 read them as logarithms) turned into approximate counts.
GSE53987: arrays, log2 (linear on GEO). Ensembl ids and probes to symbols as A253 / A252. Output: output/tables/{rnaseq,arrays}.parquet, donors.parquet.

    python build.py
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output/tables"
EXP = HERE.parents[1]
sys.path[:0] = [str(EXP.parent), str(EXP / "A252_elapsed_time/scripts"), str(EXP / "scouts_2026-11-12/scripts")]
import compute_a252 as E  # noqa: E402  (ens_map: Ensembl id -> symbol; annot: array annotation; collapse)
from clocksync import inputs  # noqa: E402
from clocksync.genes import CLOCK_GENES  # noqa: E402
from common.paths import DATA  # noqa: E402
from gsm_meta import read_meta  # noqa: E402

SRC, SCOUT = DATA / "psych_multiregion", EXP / "scouts_2026-11-12/output"
GROUP = {"Control": "control", "CTRL": "control", "control": "control", "match control": "control", "Major Depression": "mdd", "MDD": "mdd",
         "major depressive disorder": "mdd", "Schizophrenia": "scz", "schizophrenia": "scz", "psychosis_schizophrenia": "scz",
         "Bipolar Disorder": "bip", "bipolar disorder": "bip", "psychosis_bipolar": "bip"}
REGION = {"AnCg": "cingulate", "DLPFC": "DLPFC", "nAcc": "accumbens", "Nac": "accumbens", "BA8_9": "DLPFC", "BA11": "orbitofrontal", "BA25": "subgenual",
          "AntIns": "insula", "Subic": "subiculum", "Caudate": "caudate", "Putamen": "putamen", "Associative striatum": "associative striatum",
          "hippocampus": "hippocampus", "Pre-frontal cortex (BA46)": "DLPFC"}


def sheet(acc):
    s = pd.read_csv(SCOUT / f"psych_{acc}_samples.csv", dtype={"donor_id": str})
    s["grp"] = s.group.map(GROUP)
    return s


def symbols(e):
    """Samples x symbols, summed over the Ensembl ids of a symbol (counts, FPKM)."""
    e.index = e.index.astype(str).str.split(".").str[0]
    name = pd.Series(E.ens_map()).reindex(e.index)
    return e[name.notna().to_numpy()].groupby(name.dropna().to_numpy()).sum().T


def cohort(acc):
    s = sheet(acc)
    if acc == "GSE102556":
        c = pd.read_csv(SCOUT / "psych_GSE102556_matrix_columns.csv", dtype=str)
        first = s.drop_duplicates("donor_id").set_index("donor_id")
        m = pd.DataFrame(dict(donor=c.donor, region=c.rcode, grp=c.donor.map(first.grp))).set_index(c.donor + "." + c.rcode)
    else:
        m = pd.DataFrame(dict(donor=s.donor_id, region=s.region, grp=s.grp)).set_index(s["sample_id" if acc == "GSE53987" else "library_id"].astype(str))
    if acc == "GSE53987":
        x = read_meta(str(SRC / acc / "GSE53987_series_matrix.txt.gz"))[1]
        assert float(np.nanmedian(x.to_numpy())) > 30  # linear on GEO
        x, _, note = inputs.to_counts(E.collapse(np.log2(x.clip(lower=1.0)), E.annot("GPL570").set_index("ID")["Gene symbol"]).T, "log2")
    else:
        name = {"GSE80655": "GSE80655_GeneExpressionData_Updated_3-26-2018.txt.gz", "GSE202537": "GSE202537_NAc_Cau_Put_counts_corrected.csv.gz",
                "GSE102556": "GSE102556_HumanMDD_fpkmtab.txt.gz"}[acc]
        x = symbols(pd.read_csv(SRC / acc / name, sep="," if name.endswith("csv.gz") else "\t", index_col=0).select_dtypes("number"))
        note = "counts"
        if acc == "GSE102556":
            assert x.sum(1).median() > 1e5  # linear FPKM
            x, _, note = inputs.to_counts(x, "fpkm")
    x.index = x.index.astype(str)
    m = m[m.index.isin(x.index) & m.grp.notna()]
    m = m[~m.index.duplicated()]
    x = x.loc[m.index]
    t = pd.DataFrame(dict(donor=acc + ":" + m.donor, compartment="brain:" + m.region.map(REGION), stratum=acc, depth=x.sum(1)), index=m.index).join(x)
    t = t[~t.duplicated(["donor", "compartment"])]
    d = s.drop_duplicates("donor_id").set_index("donor_id")
    d = pd.DataFrame(dict(grp=d.grp, age=pd.to_numeric(d.age, errors="coerce"), sex=d.sex.str[0], PMI=pd.to_numeric(d.PMI, errors="coerce"), pH=pd.to_numeric(d.pH, errors="coerce"),
                          tod=pd.to_numeric(d.get("tod_value"), errors="coerce") if "tod_value" in d else np.nan, cohort=acc))
    d.index = acc + ":" + d.index
    print(acc, note, "samples", len(t), "donors", t.donor.nunique(), "clock genes", sum(g in t for g in CLOCK_GENES), d.grp.value_counts().to_dict(), flush=True)
    return t.reset_index(drop=True), d.loc[sorted(t.donor.unique())]


def main():
    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    rna = [cohort(a) for a in ("GSE80655", "GSE202537", "GSE102556")]
    common = set.intersection(*(set(t.columns) for t, _ in rna))
    pd.concat([t[[c for c in t.columns if c in common]] for t, _ in rna], ignore_index=True).to_parquet(OUT / "rnaseq.parquet")
    arrays = cohort("GSE53987")
    arrays[0].to_parquet(OUT / "arrays.parquet")
    pd.concat([d for _, d in [*rna, arrays]]).to_parquet(OUT / "donors.parquet")


if __name__ == "__main__":
    main()
