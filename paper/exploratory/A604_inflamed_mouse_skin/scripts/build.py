"""A604: three bundles of mouse skin with known hours (parse only, run with python -I).

    python -I build.py      # $SCCC_DATA/outputs_bundles_mouse/c604_*/"""
import gzip
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/outputs_bundles_mouse")
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP TEF CIART BHLHE41".split()
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"


def write(name, x, m, info, urls):
    d = ROOT / name
    x.columns = [str(c).upper() for c in x.columns]
    x = x.rename(columns={"BMAL1": "ARNTL"})
    x = x.loc[:, ~x.columns.duplicated()].astype("float32")
    assert list(x.index) == list(m["sample"])
    x.to_parquet(d / "expr.parquet")
    m.to_csv(d / "meta.csv", index=False)
    (d / "bundle.json").write_text(json.dumps(info, indent=1))
    rows = [f"| {u} | 2026-12-24 | {hashlib.sha256((d / 'raw' / f).read_bytes()).hexdigest()} | {(d / 'raw' / f).stat().st_size} |" for f, u in urls.items()]
    (d / "PROVENANCE.md").write_text("| url | date | sha256 | bytes |\n|---|---|---|---|\n" + "\n".join(rows) + "\n")
    print(name, x.shape, "median library", round(float(x.sum(axis=1).median())), "missing clock genes", [g for g in CLOCK if g not in x], "\n", m.groupby(["arm", "zt"]).size().unstack(fill_value=0).to_string())


def imiquimod():
    d = ROOT / "c604_GSE142165_skin"
    t = gzip.open(d / "raw/GSE142165_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace").read().split("\n")
    title = next(v for v in t if v.startswith("!Sample_title")).replace('"', "").split("\t")[1:]
    gsm = next(v for v in t if v.startswith("!Sample_geo_accession")).replace('"', "").split("\t")[1:]
    i, j = t.index("!series_matrix_table_begin") + 2, t.index("!series_matrix_table_end")
    x = pd.DataFrame([v.replace('"', "").split("\t") for v in t[i:j]]).set_index(0)
    x.columns = gsm
    x = x.apply(pd.to_numeric, errors="coerce")
    a = gzip.open(d / "raw/GPL6246.annot.gz", "rt", encoding="utf-8", errors="replace").read().split("\n")
    k = a.index("!platform_table_begin") + 2
    sym = {v.split("\t")[0]: v.split("\t")[2] for v in a[k:] if v.count("\t") > 3}
    s = x.index.map(lambda p: sym.get(p, ""))
    keep = (s != "") & ~s.str.contains("///")
    x, s = x[keep], s[keep]
    best = x.mean(axis=1).groupby(s).idxmax()                                          # one probe set per gene: the highest mean
    x = x.loc[best.values]
    x.index = best.index
    m = pd.DataFrame(dict(sample=gsm, title=title))
    m["zt"] = m.title.str.extract(r"collected at ZT(\d+)")[0].astype(float)
    m["inner"] = m.title.str.extract(r"\[(.*)\]")[0]
    m["feeding"] = m.inner.str.extract(r"Wt_(AD|EN|MD)")[0].map({"AD": "ad libitum", "EN": "early night", "MD": "midday"}).fillna("ad libitum")
    m["genotype"] = ["Bmal1 KO" if "KO" in v else "WT" for v in m.inner]
    m["dose"] = ["none" if "untreated" in v else "24 h" if re.search(r"for 24 hr", v) else "5 days" if "5 consecutive" in v else "hours" for v in m.title]
    m["arm"] = [f"{'KO_' if g != 'WT' else ''}{dict(none='untreated').get(q, 'imq_' + q.replace(' ', ''))}{'' if f == 'ad libitum' else '_' + f.replace(' ', '')}" for g, q, f in zip(m.genotype, m.dose, m.feeding)]
    m["animal"], m["tissue"], m["replicate"] = "pool of 4-7 mice", "whole back skin", 1
    write("c604_GSE142165_skin", x.T.loc[m["sample"]], m, dict(name="imiquimod, skin", acc="GSE142165", title="Imiquimod on mouse skin by time of day (Greenberg 2020)", kind="linear intensities (PLIER)", tissue="skin", control_arm="untreated", notes="AD / EN / MD: fed ad libitum, early night, midday for 21 days (paper); every array a pool."),
          {"GSE142165_series_matrix.txt.gz": f"{GEO}/series/GSE142nnn/GSE142165/matrix/GSE142165_series_matrix.txt.gz", "GPL6246.annot.gz": f"{GEO}/platforms/GPL6nnn/GPL6246/annot/GPL6246.annot.gz", "gsm.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142165&targ=gsm&form=text&view=brief"})


def counts(acc, pattern, arms, hours, names):
    d = ROOT / f"c604_{acc}_epidermis"
    info = pd.read_csv(ROOT / "c604_GSE294336_epidermis/raw/Mus_musculus.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"], dtype=str).set_index("GeneID").Symbol
    x = pd.read_excel(d / "raw/counts.xlsx")
    x.index = x.iloc[:, 0].astype(str)
    x = x.iloc[:, 1:]
    s = x.index.map(info)
    print(acc, "genes", len(x), "with a symbol", int(s.notna().sum()))
    x = x[s.notna()].groupby(s[s.notna()]).sum().T
    f = x.index.to_series().str.extract(pattern)
    assert f.notna().all().all(), x.index[f.isna().any(axis=1)]
    m = pd.DataFrame(dict(sample=x.index, animal=x.index, tissue="epidermis", zt=[hours[v] for v in f[1]], arm=[arms[v] for v in f[0]], replicate=f[2].to_numpy()))
    write(f"c604_{acc}_epidermis", x, m, dict(name=names[0], acc=acc, title=names[1], kind="counts", tissue="epidermis", control_arm=names[2], notes="Entrez ids to symbols (NCBI gene_info)."),
          {"counts.xlsx": f"{GEO}/series/GSE294nnn/{acc}/suppl/", "gsm.txt": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=brief"})


if __name__ == "__main__":
    imiquimod()
    counts("GSE294336", r"^([OY])(\d+)_(\d)_?$", dict(O="aged", Y="adult"), {str(h): float(h) for h in (0, 4, 8, 12, 16, 20)}, ("aged epidermis", "BMAL1 and YAP in the aged epidermis, aged against adult", "adult"))
    counts("GSE294339", r"^([KW])_(\w+)_(\d)$", dict(K="col14_ko", W="wt"), {"4": 4.0, "8": 8.0, "12": 12.0, "16": 16.0, "V": 20.0, "Z": 0.0}, ("epidermis without collagen XIV", "BMAL1 and YAP in the aged epidermis, collagen XIV knock-out", "wt"))   # V, Z: vint (20), zero
