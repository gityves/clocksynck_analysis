"""A628: who makes a gene's mRNA in organs that A624 did not map, in GTEx (nerve, stomach, transverse colon, kidney, pancreas, salivary gland, ovary, uterus) and
in animals (these and whole gullet, small intestine, spleen, lymph node, bladder). Same procedure as A624 (`makers.py`): levels of human cell types, healthy
donors only; weights of the cell types fitted to the tissue at hand. Levels only: no clock state, no rhythm and no hour is read.

    atlas()                 A624's maps as they are, and the GTEx tissues above
    shares(level, where)    level: {tissue: natural-log CPM by gene}, where: {tissue: map} -> {tissue: genes x cell types}, genes far above the map left out
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A624_makers/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlases as AT  # noqa: E402
import makers as K  # noqa: E402
from common.paths import DATA  # noqa: E402

ABOVE = np.log(3)                                                                      # a gene this far above what the cell types give is also made by something else
WALL = {"GTEx gut wall": (AT.ERASLAN, "tissue", "esophagus muscularis")}
GUT = AT.VISCERAL + [("Schwann cell", r"glial"), ("epithelium", r"enterocyte|goblet|stem cell|epitheli|paneth|tuft|enteroendocrine|transit|colonocyte")]
ts = lambda organ: {"Tabula Sapiens": (AT.TS, "tissue_general", f"^{organ}$")}          # noqa: E731
kong = lambda a, b, c: {n: (f"atlas_wg/{f}", "tissue", ".") for n, f in (("Kong stroma", a), ("Kong epithelium", b), ("Kong immune", c))}      # noqa: E731
EXTRA = {
    "gullet": dict(gtex=[], atlases={"GTEx mucosa": (AT.ERASLAN, "tissue", "^mucosa$"), "Epithelium atlas": ("atlas_wg/oesophagus_epithelium", "tissue", "."), **WALL}, rules=AT.VISCERAL + AT.ORGANS["gullet mucosa"]["rules"], drop=None),
    "stomach": dict(gtex=["Stomach"], atlases={**ts("stomach"), **WALL}, rules=GUT, drop=r"myofibroblast"),
    "small intestine": dict(gtex=[], atlases={**kong("kong_ti_str", "kong_ti_epi", "ileum_kong"), **ts("small intestine"), **WALL}, rules=GUT, drop=r"myofibroblast|unknown"),
    "colon": dict(gtex=["Colon - Transverse"], atlases={**kong("kong_co_str", "kong_co_epi", "kong_co_imm"), **ts("colon"), **WALL}, rules=GUT, drop=r"myofibroblast|unknown"),
    "nerve": dict(gtex=["Nerve - Tibial"], atlases={**ts("peripheral nervous system"), "Emont": ("atlas_wg/adipose_emont", "tissue", "subcutaneous"), "Nuclei": ("atlas_wg/adipose_sn", "tissue", "subcutaneous"),
                                                    "Eye": ("atlas_wg/eye_anterior", "tissue", "ciliary body|trabecular")}, rules=[], drop=r"ciliary|trabecular|melanocyte|endometrium|^leukocyte$|muscle cell$(?<!smooth muscle cell)"),
    "salivary gland": dict(gtex=["Minor Salivary Gland"], atlases={"Tabula Sapiens": (AT.TS, "tissue", "parotid|sublingual|submandibular")}, rules=[("gland epithelium", r"acinar|duct|basal cell|ionocyte|myoepithelial")], drop=None),
    "ovary": dict(gtex=["Ovary"], atlases=ts("ovary"), rules=[("ovarian stroma", r"stromal cell of ovary|theca"), ("epithelium", r"epithelial")], drop=None),
    "uterus": dict(gtex=["Uterus"], atlases=ts("uterus"), rules=[("smooth muscle", r"smooth muscle|myometrial"), ("epithelium", r"epithelial")], drop=r"myofibroblast"),
    "kidney": dict(gtex=["Kidney - Cortex"], atlases={"KPMP nuclei": ("atlas/kpmp_sn", "tissue", "."), "KPMP cells": ("atlas_wg/kpmp_sc", "tissue", ".")},
                   rules=[("podocyte", r"podocyte"), ("tubule epithelium", r"epithelial|principal|intercalated|papillary")], drop=r"interstitial cell$|neural"),
    "pancreas": dict(gtex=["Pancreas"], atlases={"Islets": ("atlas_wg/islets_t2d", "tissue", "."), **ts("pancreas")},
                     rules=[("acinar cell", r"acinar"), ("duct cell", r"ductal"), ("endocrine cell", r"type B|pancreatic [AD] cell|PP cell|epsilon")], drop=r"^leukocyte$"),
    "spleen": dict(gtex=[], atlases=ts("spleen"), rules=[], drop=r"hematopoietic"),
    "lymph node": dict(gtex=[], atlases=ts("lymph node"), rules=[], drop=r"hematopoietic"),
    "bladder": dict(gtex=[], atlases=ts("bladder organ"), rules=AT.VISCERAL + [("urothelium", r"urothelial")], drop=r"myofibroblast"),
}
MAPPED = dict(AT.ORGANS)                                                               # A624's own
AT.ORGANS.update(EXTRA)
_plain = AT._groups


def _groups(organ, atlas):
    """As `atlases._groups`, healthy donors only (needed for the organs above; A624's sources are healthy already)."""
    if organ not in EXTRA:
        return _plain(organ, atlas)
    import anndata as ad
    folder, col, pattern = AT.ORGANS[organ]["atlases"][atlas]
    a = ad.read_h5ad(DATA / folder / "pseudobulk.h5ad", backed="r")
    o = a.obs
    ill = o.disease.astype(str) if "disease" in o else o.donor_id.astype(str).map(pd.read_csv(DATA / folder / "donors.csv", dtype=str).set_index("donor_id").disease).fillna("normal")
    keep = o[col].astype(str).str.contains(pattern, regex=True) & ~o.assay.astype(str).str.contains("Smart|Quartz|CEL", regex=True) & (ill == "normal")
    X = a[np.flatnonzero(keep.to_numpy())].to_memory()
    o = X.obs
    return pd.DataFrame(dict(donor=o.donor_id.astype(str).to_numpy(), label=o.cell_type.astype(str).to_numpy(), cells=o.n_cells.to_numpy(), depth=o.depth.to_numpy(float))), X.X, X.var.feature_name.astype(str).tolist()


AT._groups = _groups


def atlas(report=None):
    """`daily.Atlas` with A624's 27 tissues unchanged and the tissues of `EXTRA` added; what the bulk catches better or worse than single cells comes from A624's."""
    import daily as D
    A = D.Atlas(K.maps(MAPPED))
    res = {(o, t): K.weights(m.level, K.bulk(t))[1] for o, m in A.maps.items() for t in m.weight}
    for o in [o for o, d in EXTRA.items() if d["gtex"]]:
        m = K.Map(o)
        for t in EXTRA[o]["gtex"]:
            m.fit(t, K.bias(res, o))
        B = D.Atlas({o: m})
        A.maps[o] = m
        for t in m.weight:
            far = m.residual[t].reindex(B.share[t].index).fillna(9) >= ABOVE
            A.share[t], A.common[t], A.own[t] = B.share[t][~far], B.common[t][~far], B.own[t][~far]
            if report is not None:
                report.append(dict(tissue=t, map=o, far_above=float(far.mean()), spread=float(np.quantile(np.abs(m.residual[t]), .68)), **{f"weight {k}": v for k, v in m.weight[t].items() if v >= .01}))
    if report is not None:
        report += [dict(tissue=t, map=o, far_above=float((m.residual[t] >= ABOVE).mean()), spread=float(np.quantile(np.abs(m.residual[t]), .68))) for o, m in A.maps.items() if o in MAPPED for t in m.weight]
    return A


def shares(level: dict, where: dict, organ: dict, rounds=2, report=None):
    """`organ`: {tissue: organ}; what a species' bulk catches better or worse than human single cells is learned gene by gene in its other organs."""
    M = {o: K.Map(o) for o in sorted(set(where.values()))}
    b, out = {o: None for o in set(organ.values())}, {}
    for _ in range(rounds):
        res = {}
        for t, y in level.items():
            w, r, n = K.weights(M[where[t]].level, y, b[organ[t]])
            out[t] = w, r, n
            res[organ[t], t] = r + (0 if b[organ[t]] is None else b[organ[t]].reindex(r.index).fillna(0))
        b = {o: K.bias(res, o) for o in b}
    S = {}
    for t, (w, r, n) in out.items():
        L = M[where[t]].level
        ok = (L.max(1) >= 3) & ~L.index.str.match(K.SKIP)
        p = L[ok] * w
        S[t] = p.div(p.sum(1).where(lambda v: v > 0), axis=0)[r.reindex(p.index).fillna(9) < ABOVE]
        if report is not None:
            report.append(dict(tissue=t, map=where[t], genes=len(S[t]), far_above=float((r >= ABOVE).mean()), spread=float(np.quantile(np.abs(r), .68)), **{f"weight {k}": v for k, v in w.items() if v >= .01}))
    return S, M
