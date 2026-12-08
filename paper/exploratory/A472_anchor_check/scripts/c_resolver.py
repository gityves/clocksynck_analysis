"""A472 Part C: the ontology name resolver (`clocksync.names`) against labels it was not built on, with the current
substring resolver (`anchors.family_of`) as baseline.

Corpora (distinct labels are the unit):
(i)   author labels paired with curated CL IDs in the local raw CELLxGENE files: Moorman 2025 ("Author Cell Type") and
      GBmap (annotation_level_1/2/3); truth = family of the paired CL ID (the majority ID by cells when a label maps
      to several; purity reported); labels whose truth term is generic (no single family) are not scored;
(ii)  CL labels of the 26 A401 CELLxGENE tumour datasets (cell_type), truth = family of the CL term of that label;
(iii) the A17 harmonised class names (`common/anchors_a17.csv`) with their curated family;
(iv)  GTEx v10 tissue names; truth: organ, CNS for "Brain - *"; "Cells - *" are cell types (fibroblast, lymphocyte).
H472.2 (corpus i): share of anchor-family calls whose truth differs <= 0.01, exact one-sided 95 % upper bound <= 0.03.
H472.3 (iii, iv): no anchor-family error; every GTEx tissue an organ with the right CNS flag.

    python c_resolver.py
Outputs: output/c_labels.csv (corpus, label, truth, ontology resolver, baseline, cells), output/c_summary.csv.
"""

from __future__ import annotations

import glob
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PAPER))
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import beta  # noqa: E402

from clocksync import anchors as A  # noqa: E402
from clocksync import names  # noqa: E402

DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
OUT = Path(__file__).resolve().parents[1] / "output"
ANCHOR = ("fibroblast_stromal", "endothelial", "mural")


def obs_column(f: h5py.File, col: str) -> np.ndarray:
    g = f["obs"][col]
    if isinstance(g, h5py.Group):  # categorical
        cats = g["categories"][()].astype(str)
        codes = g["codes"][()]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "")
    return g[()].astype(str)


def cl_family() -> tuple[dict, dict]:
    """{CL id: family} and {CL label: id} from the shipped lexicon (label rows), generic terms absent."""
    _, lex = names.lexicon()
    lab = lex[(lex.kind == "cl") & (lex.evidence == "label")].drop_duplicates("id")
    return dict(zip(lab.id, lab.family)), dict(zip(lab.label.str.lower(), lab.id))


def corpus_i(fam: dict) -> pd.DataFrame:
    rows = []
    for path, cols in ((DATA / "cellxgene_829a3cd1_moorman2025/829a3cd1.h5ad", ["Author Cell Type"]),
                       (DATA / "cellxgene_gbmap/extended_gbmap_230c8701.h5ad",
                        ["annotation_level_1", "annotation_level_2", "annotation_level_3"])):
        with h5py.File(path, "r") as f:
            cl = obs_column(f, "cell_type_ontology_term_id")
            for c in cols:
                lab = obs_column(f, c)
                t = pd.DataFrame(dict(label=lab, cl=cl))
                t = t[(t.label != "") & (t.label.str.lower() != "nan")]
                for label, g in t.groupby("label"):
                    vc = g.cl.value_counts()
                    rows.append(dict(corpus="i", source=f"{path.parent.name}:{c}", label=label, truth_id=vc.index[0],
                                     purity=vc.iloc[0] / vc.sum(), cells=int(vc.sum())))
    t = pd.DataFrame(rows)
    t["truth"] = t.truth_id.map(fam).fillna("generic")
    return t.drop_duplicates("label")


def corpus_ii(fam: dict, label_id: dict) -> pd.DataFrame:
    labs = set()
    for f in glob.glob(str(DATA / "cellxgene_tumour_a401/*_celltype_mapping.csv")):
        labs |= set(pd.read_csv(f).cell_type.dropna().astype(str))
    t = pd.DataFrame(dict(corpus="ii", source="A401 CELLxGENE cell_type", label=sorted(labs)))
    t["truth_id"] = t.label.str.lower().map(label_id)
    t["truth"] = t.truth_id.map(fam).fillna("generic")
    return t


def corpus_iii() -> pd.DataFrame:
    a = pd.read_csv(PAPER / "common/anchors_a17.csv").drop_duplicates("compartment")
    return pd.DataFrame(dict(corpus="iii", source="A17 classes", label=a.compartment, truth=a.family))


def corpus_iv() -> pd.DataFrame:
    import anndata as ad
    from common.gtex import LABELLED
    o = ad.read_h5ad(LABELLED, backed="r")
    tissues = sorted(set(o.obs.tissue.astype(str)))
    o.file.close()
    truth = ["fibroblast_stromal" if "fibroblast" in t.lower() else "lymphocyte" if "lymphocyte" in t.lower()
             else "organ:cns" if t.startswith("Brain -") else "organ" for t in tissues]
    return pd.DataFrame(dict(corpus="iv", source="GTEx v10", label=tissues, truth=truth))


def score(t: pd.DataFrame, col: str) -> dict:
    s = t[t.truth != "generic"]
    called = s[s[col].isin(ANCHOR)]
    err = int((called[col] != called.truth).sum())
    n = len(called)
    return dict(n_labels=len(s), anchor_calls=n, anchor_errors=err, error_rate=err / n if n else np.nan,
                upper95=float(beta.ppf(0.95, err + 1, n - err)) if n else np.nan,
                recall_anchor=float((s.truth.isin(ANCHOR) & (s[col] == s.truth)).sum() / max(s.truth.isin(ANCHOR).sum(), 1)),
                agree_all=float((s[col] == s.truth).mean()))


def main():
    OUT.mkdir(exist_ok=True)
    fam, label_id = cl_family()
    t = pd.concat([corpus_i(fam), corpus_ii(fam, label_id), corpus_iii(), corpus_iv()], ignore_index=True)
    r = names.table(t.label)
    t["resolver"] = r.family.to_numpy()
    t["status"] = r.status.to_numpy()
    t["cns"] = r.cns.to_numpy()
    t["matched"] = r.matched.to_numpy()
    t.loc[t.status == "organ", "resolver"] = np.where(t.loc[t.status == "organ", "cns"], "organ:cns", "organ")
    t["baseline"] = [A.family_of(x) for x in t.label]
    t.to_csv(OUT / "c_labels.csv", index=False)
    rows = []
    for c, g in t.groupby("corpus"):
        for col in ("resolver", "baseline"):
            rows.append(dict(corpus=c, method=col, **score(g, col),
                             confident=float((g.status == "confident").mean()) if col == "resolver" else np.nan,
                             ambiguous=float((g.status == "ambiguous").mean()) if col == "resolver" else np.nan,
                             unknown=float((g.status == "unknown").mean()) if col == "resolver" else np.nan))
    s = pd.DataFrame(rows)
    i = s[(s.corpus == "i") & (s.method == "resolver")].iloc[0]
    iv = t[t.corpus == "iv"]
    organ_ok = bool((iv.resolver == iv.truth).all())
    s["verdict"] = ""
    s.loc[(s.corpus == "i") & (s.method == "resolver"), "verdict"] = \
        "H472.2 PASS" if i.error_rate <= 0.01 and i.upper95 <= 0.03 else "H472.2 FAIL"
    iii = s[(s.corpus == "iii") & (s.method == "resolver")].iloc[0]
    s.loc[(s.corpus == "iii") & (s.method == "resolver"), "verdict"] = \
        "H472.3 PASS" if iii.anchor_errors == 0 and organ_ok else "H472.3 FAIL"
    s.to_csv(OUT / "c_summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(s.round(3).to_string(index=False))
    print("GTEx all organ / CNS correct:", organ_ok)


if __name__ == "__main__":
    main()
