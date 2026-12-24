"""A603: bundles of two trials that treat people by timing (parse only, run with python -I).

    python -I build.py      # $SCCC_DATA/outputs_bundles/c603_{gse168705,gse309688}/
"""
import gzip
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/outputs_bundles")
REFGENE = ROOT / "tx_fat_gse53376/raw/refGene.txt.gz"                                  # UCSC refGene, already on disk
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP TEF CIART BHLHE41".split()
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"


def records(path):
    out, s = [], None
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("!Sample_title"):
            s = dict(title=line.split("=", 1)[1].strip())
            out.append(s)
        elif line.startswith("!Sample_characteristics_ch1") and ":" in line:
            k, v = line.split("=", 1)[1].split(":", 1)
            s[k.strip()] = v.strip()
    return pd.DataFrame(out)


def write(name, x, m, info, urls):
    d = ROOT / name
    x = x.rename(columns={"BMAL1": "ARNTL"})
    x = x.loc[:, ~x.columns.duplicated()].astype("float32")
    assert list(x.index) == list(m["sample"]) and x.columns.is_unique
    x.to_parquet(d / "expr.parquet")
    m.to_csv(d / "meta.csv", index=False)
    (d / "bundle.json").write_text(json.dumps(info, indent=1))
    rows = [f"| {u} | 2026-12-24 | {hashlib.sha256((d / 'raw' / f).read_bytes()).hexdigest()} | {(d / 'raw' / f).stat().st_size} |" for f, u in urls.items()]
    (d / "PROVENANCE.md").write_text("| url | date | sha256 | bytes |\n|---|---|---|---|\n" + "\n".join(rows) + "\n")
    print(name, x.shape, "library median", float(x.sum(1).median()), "missing clock genes", [g for g in CLOCK if g not in x])


def fat():
    d = ROOT / "c603_gse168705"
    ref = pd.read_csv(REFGENE, sep="\t", header=None, usecols=[1, 12], names=["id", "symbol"]).drop_duplicates("id").set_index("id").symbol
    x = pd.read_csv(gzip.open(d / "raw/GSE168705_raw.txt.gz"), sep="\t")
    x.index = x.index.astype(str).str.split(".").str[0]
    sym = x.index.map(ref)
    print("RefSeq ids", len(x), "with a symbol", int(sym.notna().sum()))
    x = x[sym.notna()].groupby(sym[sym.notna()]).sum().T
    r = records(d / "raw/gsm.txt")
    f = r.title.str.extract(r"^(A\d+_\d): Adipose_(baseline|8wks)_(6AM|12PM|6PM|12AM)$")
    assert f.notna().all().all()
    m = pd.DataFrame(dict(sample=f[0], person=f[0].str.split("_").str[0], tissue="subcutaneous fat", visit=f[1].map({"baseline": "before", "8wks": "after"}), clock_time=f[2].map({"6AM": 6, "12PM": 12, "6PM": 18, "12AM": 0}))).sort_values("sample")
    x = x.loc[m["sample"]]
    print(m.groupby(["visit", "clock_time"]).person.nunique().unstack())
    write("c603_gse168705", x, m, dict(name="eating window, fat", acc="GSE168705", title="Ten-hour time-restricted eating, adipose tissue, men at risk of type 2 diabetes", kind="counts", notes="35 h ward stay at baseline and after 8 weeks of eating within 10 h; no control group. RefSeq transcripts summed by symbol (UCSC refGene)."),
          {"GSE168705_raw.txt.gz": f"{GEO}/GSE168nnn/GSE168705/suppl/GSE168705_raw.txt.gz", "gsm.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168705&targ=gsm&form=text&view=brief"})


def monocytes():
    d = ROOT / "c603_gse309688"
    x = pd.read_csv(gzip.open(d / "raw/counts.txt.gz"), sep="\t", index_col=0)
    x = x.groupby(x.index.astype(str)).sum().T
    r = records(d / "raw/gsm.txt")
    n = r.title.str.extract(r"(\d+)$")[0].astype(int)
    m = pd.DataFrame(dict(sample=r.title, person="", tissue="blood monocytes", light=r["treatment (light_condition)"].str.lower(), clock_time=r.time.str.split(":").str[0].astype(int), order=n)).sort_values("order")
    m["day"] = (m.order + 1) // 2                                                       # consecutive 08:00 and 16:00 samples of one light condition
    assert (m.groupby("day").light.nunique() == 1).all() and (m.groupby("day").clock_time.nunique() == 2).all()
    x = x.loc[m["sample"]]
    print(m.groupby(["light", "clock_time"]).size().unstack())
    write("c603_gse309688", x, m, dict(name="daylight, monocytes", acc="GSE309688", title="Natural daylight during office hours, type 2 diabetes", kind="counts", notes="Persons are not named in GEO; `day`: consecutive 08:00 and 16:00 samples of one light condition (inferred from the order)."),
          {"counts.txt.gz": f"{GEO}/GSE309nnn/GSE309688/suppl/GSE309688_Dibner_Sinturel_Lesniewska_0423-rawcounts.txt.gz", "gsm.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309688&targ=gsm&form=text&view=brief"})


if __name__ == "__main__":
    fat()
    monocytes()
