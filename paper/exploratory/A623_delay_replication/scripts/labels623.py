"""A623, after scoring (POST HOC): does the replication rest on the sample labels that A617 corrected in PSORT? Delay before treatment with the
labels as corrected, as published, and without the patients concerned.

    python labels623.py        # ../output/labels.csv
"""
import a623 as X
import pandas as pd

COLUMN = {"Source Name": "sample", "Characteristics[individual]": "person", "Characteristics[organism part]": "part", "Factor Value[time]": "week"}


def published():
    """Labels of the skin samples in the archive's own table."""
    s = pd.read_csv(X.BUNDLE / "raw/E-MTAB-14509.sdrf.txt", sep="\t", dtype=str).rename(columns=COLUMN)[list(COLUMN.values())]
    s = s[s.part != "Whole Blood"].drop_duplicates("sample")
    return s.assign(tissue=s.part.map({"Lesional Skin": "skin lesional", "Nonlesional Skin": "skin uninvolved"}), week=pd.to_numeric(s.week)).drop(columns="part")


def pairs(t, x, leave_out=()):
    out = {}
    for name, v in t[(t.week == 0) & ~t.person.isin(leave_out)].groupby("batch"):
        q = v.pivot(index="person", columns="tissue", values="sample")[["skin lesional", "skin uninvolved"]].dropna()
        out[name] = (*(x.loc[q[c]].reset_index(drop=True) for c in q), True)
    return out


def main():
    X.Z.limit_threads(1)
    m = pd.read_csv(X.BUNDLE / "meta.csv", dtype={"sample": str, "person": str})[["sample", "person", "tissue", "week", "batch"]]
    p = m[["sample", "batch"]].merge(published(), on="sample")
    x = pd.read_parquet(X.BUNDLE / "expr.parquet")
    x.index = x.index.astype(str)
    x = x.loc[:, ~x.columns.duplicated()]
    x = x.assign(depth=x.sum(axis=1))
    j = m.merge(p, on="sample", suffixes=("", "_published"))
    j = j[(j.person != j.person_published) & ((j.week == 0) | (j.week_published == 0))]
    rows = []
    for name, d in (("as corrected", pairs(m, x)), ("as published", pairs(p, x)), ("without the patients concerned", pairs(m, x, set(j.person) | set(j.person_published)))):
        rows.append(dict(labels=name, patients=sum(len(v[0]) for v in d.values()), **{f"later_{g}_h": X.later(X.states(d, w)) for g, w in X.WAVES.items()}))
    t = pd.DataFrame(rows)
    t.to_csv(X.OUT / "labels.csv", index=False)
    print(len(j), "labels changed that touch a biopsy before treatment\n", t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
