"""A474 Part C: recognition of expected-detached compartments on realistic labels (CELLxGENE author labels with
curated Cell Ontology / UBERON terms as truth).

Truth (from ontology ancestry, never from the text): a label is scored when its majority term holds >= 0.80 of its
cells. Cell types: excluded when the term has an excluded root (`names.ROOTS` families in
`anchors.EXCLUDED_FAMILIES`) among its is_a ancestors (itself included); ambiguous (reported, not scored) when the
term is an ancestor of an excluded root (leukocyte, hematopoietic cell, "cell"); otherwise not excluded. Tissues:
CNS (is_a / part_of a `names.CNS_ROOTS` term, or the pituitary) and blood / immune (`names.IMMUNE_ROOTS`, spleen,
lymph node, thymus, bone marrow); other tissues are neither. CNS datasets: every curated tissue CNS (truth CNS) or
none (truth not CNS); mixed datasets are not scored.
Calls: `anchors.exclusion` on all labels of one (dataset, column) together, as compass sees a dataset's
compartments; CNS detection `anchors.cns_dataset(labels)` per (dataset, cell-type column), no tissue given.
Author columns: annotation columns only (<= 300 labels, >= 2 majority terms, <= 20 labels per term; A474
implementation note). Units: unique (collection, label, kind); informative = not a bare cluster code (registered regex) and > 2 characters.
Split: collections permuted with seed 474, dev 50 %, test1 25 %, test2 25 %. Test sets are read only with --confirm.

    python c_score.py --split dev [--confirm]
Outputs: output/c_<split>_calls.csv (one row per unit), output/c_<split>_summary.csv.
"""

from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian")
CORPUS = DATA / "cellxgene_labels/labels.csv.gz"
ONTO = DATA / "ontology"
CODE = re.compile(r"^(cluster|clust|cl|c|k|leiden|louvain|seurat|subcluster|group)?[\s_.\-]*\d+[a-z]?$", re.I)
EXTRA_CNS = ("UBERON:0000007",)  # pituitary gland
EXTRA_IMMUNE = ("UBERON:0002106", "UBERON:0000029", "UBERON:0002370", "UBERON:0002371")  # spleen, LN, thymus, marrow
PURITY = 0.80


def split_of(collections) -> dict:
    cols = np.random.default_rng(474).permutation(sorted(set(collections)))
    n = len(cols)
    return {c: ("dev" if i < n // 2 else "test1" if i < (3 * n) // 4 else "test2") for i, c in enumerate(cols)}


def truth_tables():
    sys.path.insert(0, str(Path(__import__("clocksync").__file__).resolve().parents[2] / "scripts"))
    from build_lexicon import ancestors, parse
    from clocksync.anchors import EXCLUDED_FAMILIES
    from clocksync.names import CNS_ROOTS, IMMUNE_ROOTS, ROOTS
    cl = parse(str(ONTO / "cl-basic.obo"), "CL")
    up = ancestors(cl)
    excl_roots = {r for r, f in ROOTS.items() if f in EXCLUDED_FAMILIES}
    above_excluded = set().union(*(up.get(r, set()) for r in excl_roots))
    cell = {}
    for t in cl:
        anc = up[t] | {t}
        fams = {ROOTS[r] for r in anc if r in ROOTS}
        if fams & set(EXCLUDED_FAMILIES):
            cell[t] = ("excluded", ";".join(sorted(fams)))
        elif t in above_excluded:
            cell[t] = ("ambiguous", "")
        else:
            cell[t] = ("kept", ";".join(sorted(fams)) or "other")
    ub = parse(str(ONTO / "uberon-basic.obo"), "UBERON")
    upu = ancestors(ub, rel=("is_a", "part_of"))
    cns, imm = set(CNS_ROOTS) | set(EXTRA_CNS), set(IMMUNE_ROOTS) | set(EXTRA_IMMUNE)
    tissue = {t: ("cns" if (upu[t] | {t}) & cns else "immune" if (upu[t] | {t}) & imm else "other") for t in ub}
    return cell, tissue


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", default="dev", choices=["dev", "test1", "test2", "all"])
    ap.add_argument("--confirm", action="store_true", help="required to read a test set (registered: once each)")
    a = ap.parse_args()
    if a.split != "dev" and not a.confirm:
        sys.exit("test sets are scored once: pass --confirm")
    warnings.filterwarnings("ignore")
    from clocksync import anchors as A
    lab = pd.read_csv(CORPUS, dtype=str, keep_default_na=False)
    for c in ("n_cells", "purity"):
        lab[c] = pd.to_numeric(lab[c], errors="coerce")
    sp = split_of(lab.collection_id)  # on every collection of the corpus, before any filter
    # annotation columns only (implementation note): the corpus builder also kept sample-ID, TCR and clonotype
    # columns; an author column is scored when it has <= 300 labels, >= 2 majority terms, <= 20 labels per term
    st = lab.groupby(["dataset_id", "column"]).agg(n=("label", "size"), terms=("majority_term", "nunique"))
    ok = st.index[(st.n <= 300) & (st.terms >= 2) & (st.n / st.terms <= 20)]
    author = lab.kind.isin(["cell_type", "tissue"])
    lab = lab[~author | pd.MultiIndex.from_frame(lab[["dataset_id", "column"]]).isin(ok)]
    lab["split"] = lab.collection_id.map(sp)
    if a.split != "all":
        lab = lab[lab.split == a.split]
    cell, tissue = truth_tables()
    rows, cns_rows = [], []
    for (ds, col, kind), g in lab.groupby(["dataset_id", "column", "kind"], sort=False):
        names = g.label.tolist()
        _, _, ex = A.exclusion(names)
        ex = ex[~ex.index.duplicated()]
        for r in g.itertuples():
            if kind in ("cell_type", "curated_cell_type"):
                truth, fams = cell.get(r.majority_term, ("unknown term", ""))
            else:
                truth, fams = tissue.get(r.majority_term, "unknown term"), ""
            rows.append(dict(collection=r.collection_id, dataset=ds, column=col, kind=kind, organism=r.organism,
                             label=r.label, term=r.majority_term, term_label=r.majority_term_label, purity=r.purity,
                             n_cells=r.n_cells, truth=truth, truth_families=fams,
                             excluded=bool(ex.loc[r.label, "excluded"]), reason=ex.loc[r.label, "reason"],
                             status=ex.loc[r.label, "status"], ontology=ex.loc[r.label, "ontology"],
                             informative=not (CODE.match(r.label.strip()) or len(r.label.strip()) <= 2)))
        if kind in ("cell_type", "curated_cell_type"):
            ts = set(lab.loc[(lab.dataset_id == ds) & (lab.kind == "curated_tissue"), "majority_term"])
            tt = {tissue.get(t, "other") for t in ts}
            truth = "cns" if tt == {"cns"} else "not cns" if "cns" not in tt else "mixed"
            cns_rows.append(dict(collection=g.collection_id.iloc[0], dataset=ds, column=col, kind=kind, truth=truth,
                                 called=A.cns_dataset(names)[0], n_labels=len(names)))
    t = pd.DataFrame(rows)
    t = t[t.purity >= PURITY].drop_duplicates(["collection", "label", "kind"])
    t.to_csv(OUT / f"c_{a.split}_calls.csv", index=False)
    c = pd.DataFrame(cns_rows)
    c.to_csv(OUT / f"c_{a.split}_cns.csv", index=False)
    s = []
    for kind, g in t.groupby("kind"):
        for inf in (True, False):
            h = g[g.informative == inf]
            if kind.endswith("cell_type"):
                pos, neg = h[h.truth == "excluded"], h[h.truth == "kept"]
                s.append(dict(kind=kind, informative=inf, readout="recall of excluded truth", value=pos.excluded.mean(),
                              n=len(pos)))
                s.append(dict(kind=kind, informative=inf, readout="false exclusion", value=neg.excluded.mean(),
                              n=len(neg)))
                s.append(dict(kind=kind, informative=inf, readout="ambiguous truth (not scored)", value=np.nan,
                              n=int((h.truth == "ambiguous").sum())))
            else:
                for cls in ("cns", "immune"):
                    pos = h[h.truth == cls]
                    s.append(dict(kind=kind, informative=inf, readout=f"recall of {cls} organs", value=pos.excluded.mean(),
                                  n=len(pos)))
                neg = h[h.truth == "other"]
                s.append(dict(kind=kind, informative=inf, readout="false exclusion", value=neg.excluded.mean(),
                              n=len(neg)))
    for kind, g in c[c.n_labels >= 3].groupby("kind"):  # datasets with >= 3 labels (a host needs 3 anchors)
        s.append(dict(kind=kind, informative=True, readout="CNS dataset recall", value=g[g.truth == "cns"].called.mean(),
                      n=int((g.truth == "cns").sum())))
        s.append(dict(kind=kind, informative=True, readout="CNS dataset false call",
                      value=g[g.truth == "not cns"].called.mean(), n=int((g.truth == "not cns").sum())))
    S = pd.DataFrame(s)
    S.to_csv(OUT / f"c_{a.split}_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(S.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
