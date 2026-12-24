"""A596: one row per person for the lung series with several pieces of a lung per person (counts summed, FPKM averaged), as bundles
`ipf2p_<gse>`; and the absolute gene levels for the ratio array GSE53845 (median CPM of the sequenced series GSE213001).

    python person_level.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "A582_disease_outputs/scripts"))
import pandas as pd  # noqa: E402
from bundle import ROOT  # noqa: E402


def main():
    for g in ("gse213001", "gse199949", "gse184316"):
        s, d = ROOT / f"ipf2_{g}", ROOT / f"ipf2p_{g}"
        x, m, j = pd.read_parquet(s / "expr.parquet"), pd.read_csv(s / "meta.csv", dtype={"sample": str, "person": str}), json.loads((s / "bundle.json").read_text())
        x.index = x.index.astype(str)
        by = x.loc[m["sample"]].groupby(m.person.to_numpy())
        p = by.sum() if j["kind"] == "counts" else by.mean()
        first = m.groupby("person").first().reindex(p.index)
        first = first.assign(pieces=m.groupby("person").size(), tissue="lung").reset_index().rename(columns={"index": "person"})
        first["sample"] = first.person
        d.mkdir(exist_ok=True)
        p.to_parquet(d / "expr.parquet")
        first.to_csv(d / "meta.csv", index=False)
        (d / "bundle.json").write_text(json.dumps(dict(j, name=d.name, kind="counts" if j["kind"] == "counts" else "tpm", notes=f"One row per person, from {s.name}. " + str(j.get("notes", ""))), indent=1))
        print(d.name, p.shape, first.arm.value_counts().to_dict(), "pieces", first.pieces.median())
    x = pd.read_parquet(ROOT / "ipf2p_gse213001/expr.parquet")
    cpm = (x.T / x.sum(axis=1) * 1e6).T.median(axis=0)
    cpm.rename("cpm").to_csv(ROOT / "ipf2_gse53845/level.csv")
    print("levels:", int((cpm >= 1).sum()), "genes at 1 CPM or more")


if __name__ == "__main__":
    main()
