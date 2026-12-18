"""A426 data layer: the replication patients (R1-R4) as donor x compartment genome-wide frames in the A401 pool format.

COUNTS AND FLAGS ONLY. No clock statistic, loudness or immune score is computed here.

Sources (built by `build_a426/`): R1 `$SCCC_DATA/a426_r1/<source>/` (on-disk patients A403 did not score), R2 `crc_atlas_cxg`
(48 CRC donors of the CELLxGENE atlas), R3 `navin_tnbc_cxg` (Navin TNBC), R4 `gse312983` (primary CRC snRNA). Rules (A149 and
the registration): rows of samples with median UMI >= 1,500 (builds that enforced it already carry NaN), samples pooled per
patient, pseudobulks >= 50 cells, compartment kept in a source if it is present in >= 60 % of its patients or >= 6 patients
(`cancer_sc.build._filter`), canonical gene symbols, every source must measure the 14 clock genes. Unit = a patient with >= 2
tumour stromal classes (>= 50 cells) and >= 50 immune cells (compartments of >= 50 cells); duplicates by normalised id within
a cancer family against the A403 patients and between sources (A401 rule: generic ids and ids shorter than 5 characters are
not matched).

    frames, patients, sources = load_replication()
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import a401 as U  # noqa: E402

DATA = U.DATA
BUILD = HERE.parents[1] / "output" / "a426" / "build"
R1 = DATA / "a426_r1"
ATLAS = {"GSE176078": "BRCA", "GSE161529": "BRCA"}  # Wu / Pal: every patient of the atlas is a candidate (immune cells rebuilt)
SINGLE = {"crc_atlas_cxg": ("R2", "COAD", "CRCatlas"), "navin_tnbc_cxg": ("R3", "BRCA", "Navin"), "gse312983": ("R4", "COAD", "GSE312983")}
STROMA = ("tumour:fibroblast", "tumour:endothelial", "tumour:mural")
IMMUNE = ("tumour:T_NK", "tumour:B_plasma", "tumour:myeloid", "tumour:mast")
MIN_UMI, MIN_CELLS, MIN_PRESENT, MIN_PATIENTS = 1500, 50, 0.6, 6
META = U.META


def read_source(path: Path) -> pd.DataFrame:
    G = pd.read_parquet(path)
    G = G[G.compartment.str.startswith("tumour:") & ~G.compartment.str.endswith(":unassigned")]
    if "sample_median_umi" in G:  # A149 sample rule (NaN: enforced at the build)
        G = G[~(G.sample_median_umi < MIN_UMI)]
    return G


def pool_rows(G: pd.DataFrame) -> pd.DataFrame:
    """One row per donor x compartment: counts, n_cells and depth summed over samples; pseudobulks >= 50 cells."""
    import scipy.sparse as sp
    genes = [c for c in G.columns if c not in ("donor", "sample", "compartment", "stratum", "n_cells", "depth", "median_umi", "units", "sample_median_umi")]
    key = pd.MultiIndex.from_frame(G[["donor", "compartment"]])
    codes, uniq = pd.factorize(key)
    M = sp.csr_matrix((np.ones(len(G)), (codes, np.arange(len(G)))), shape=(len(uniq), len(G)))
    X = np.asarray(M @ G[genes].to_numpy(np.float32), dtype=np.float32)
    first = pd.Series(np.arange(len(G))).groupby(codes).first().to_numpy()
    P = pd.DataFrame({"donor": [u[0] for u in uniq], "compartment": [u[1] for u in uniq], "stratum": G.stratum.to_numpy()[first],
                      "n_cells": M @ G.n_cells.to_numpy(float), "depth": M @ G.depth.to_numpy(float)})
    keep = (P.n_cells >= MIN_CELLS).to_numpy()
    return pd.concat([P[META][keep].reset_index(drop=True), pd.DataFrame(X[keep], columns=genes)], axis=1)


def presence_rule(P: pd.DataFrame) -> pd.DataFrame:
    n = P.donor.nunique()
    present = P.groupby("compartment").donor.nunique()
    keep = present[(present >= MIN_PRESENT * n) | (present >= MIN_PATIENTS)].index
    return P[P.compartment.isin(keep)].reset_index(drop=True)


def unit_counts(P: pd.DataFrame) -> pd.DataFrame:
    n = P.pivot_table(index="donor", columns="compartment", values="n_cells", aggfunc="sum").fillna(0)
    for c in STROMA + IMMUNE:
        if c not in n:
            n[c] = 0
    return pd.DataFrame({"n_stroma_classes": (n[list(STROMA)] >= MIN_CELLS).sum(axis=1), "immune_cells": n[list(IMMUNE)].sum(axis=1),
                         **{c.split(":")[1]: n[c] for c in STROMA + IMMUNE}})


def norm_id(x):
    return U.norm_id(x)


def source_list():
    """(source, tier, cancer or None for per-patient labels, path, kept patients or None)."""
    cand = pd.read_csv(BUILD / "r1_candidates.csv")
    cand["patient"] = cand.patient.astype(str)
    out = []
    for d in sorted(R1.iterdir()) if R1.exists() else []:
        if (d / "pseudobulk.parquet").exists():
            out.append((d.name, "R1", d / "pseudobulk.parquet"))
    for s, (tier, _c, _p) in SINGLE.items():
        if (DATA / s / "pseudobulk.parquet").exists():
            out.append((s, tier, DATA / s / "pseudobulk.parquet"))
    return out, cand


def load_replication(only=None, verbose=print):
    """Returns (frames {source: pooled frame in A401 format with canonical genes}, patients table, source table)."""
    srcs, cand = source_list()
    cancer_of_single = {s: c for s, (_t, c, _p) in SINGLE.items()}
    frames, rows, srows = {}, [], []
    for name, tier, path in srcs:
        if only and name not in only:
            continue
        G = read_source(path)
        if tier == "R1" and name not in ATLAS:  # candidate patients of the source (the A425 inventory rule) only
            ok = {f"{name}|{p}" for p in cand[cand.source == name].patient}
            G = G[G.donor.isin(ok)]
        if G.empty:
            srows.append(dict(source=name, tier=tier, status="no rows"))
            continue
        P = pool_rows(G) if name in ATLAS else presence_rule(pool_rows(G))  # the A388 atlas tables (Wu / Pal) skip the presence rule
        P = U.tidy(P)
        miss = [g for g in U.BASE.genes if g not in P.columns]
        if miss:
            srows.append(dict(source=name, tier=tier, status=f"dropped: clock genes missing ({', '.join(miss)})", patients=P.donor.nunique()))
            continue
        cn = unit_counts(P)
        cancer = {d: cancer_of_single.get(name) or ATLAS.get(name) or cand[(cand.source == name) & (cand.patient == d.split("|", 1)[1])].cancer_label.iloc[0]
                  for d in cn.index}
        info = (cand[cand.source == name].set_index("patient") if tier == "R1" and name not in ATLAS else None)
        for d, r in cn.iterrows():
            pid = d.split("|", 1)[1]
            rows.append(dict(donor=d, source=name, tier=tier, patient=pid, cancer=cancer[d],
                             category=(info.category.get(pid, "") if info is not None else ("breast_atlas" if name in ATLAS else tier)), n_stroma_classes=int(r.n_stroma_classes),
                             immune_cells=int(r.immune_cells), **{k: int(r[k]) for k in ("fibroblast", "endothelial", "mural", "T_NK", "B_plasma", "myeloid", "mast")},
                             stratum=P[P.donor == d].stratum.iloc[0],
                             unit=bool(r.n_stroma_classes >= 2 and r.immune_cells >= MIN_CELLS)))
        frames[name] = P
        srows.append(dict(source=name, tier=tier, status="ok", patients=P.donor.nunique(), compartments=";".join(sorted(P.compartment.unique())),
                          genes=P.shape[1] - len(META)))
        verbose(f"{name}: {P.donor.nunique()} patients, {int(sum(1 for r in rows if r['source'] == name and r['unit']))} units")
    pat = pd.DataFrame(rows)
    pat["family"] = pat.cancer.map(U.family)
    pat["nid"] = pat.patient.map(norm_id)
    return frames, pat, pd.DataFrame(srows)


def sample_names(sources) -> dict:
    """donor -> original sample name for the Census sources whose origin key needs it (`a401.RU_SAMPLES`; as `a401.pool_sources`)."""
    names = {}
    for s in set(sources) & set(U.RU_SAMPLES):
        f = U.CEN / f"{s}_donors.csv"
        if f.exists():
            t = pd.read_csv(f, usecols=["donor", "src_sample_name"])
            names.update(zip(t.donor, t.src_sample_name.astype(str)))
    return names


def overlap_with_a403(pat: pd.DataFrame, a403_donors: pd.DataFrame | None = None) -> pd.DataFrame:
    """Duplicate flags (A401 dedup rule): a replication patient with the same normalised id (non-generic, >= 5 characters) within
    the cancer family as an A403 patient of ANOTHER source (`output/a426/build/a403_patients.csv`, the A425 reproduction of the A403
    members), or as a replication patient of an earlier source (order R1, R2, R3, R4, then source name), is a copy and is removed.
    The same id in the same source is the same patient (the Wu / Pal members of the A403 host table) and is kept.

    `a403_donors` (A512, post-erratum pool; columns donor, source): additionally, a candidate whose `a401.origin_key` equals that of an A403
    donor with another donor name is a re-published copy of that patient (e.g. LuCA copies of Wu 2021 LUSC) and is removed
    (`origin_overlap`, noted in `id_overlap_note`). Without it (default) the rule is not applied and `origin_overlap` is False."""
    a = pd.read_csv(BUILD / "a403_patients.csv")
    a["patient"] = a.patient.astype(str)
    key = {}
    for f, n, s in zip(a.cancer_a401.map(U.family), a.patient.map(norm_id), a.source):
        key.setdefault((f, n), set()).add(s)
    order = {"R1": 0, "R2": 1, "R3": 2, "R4": 3}
    out = pat.assign(_t=pat.tier.map(order)).sort_values(["_t", "source", "patient"]).drop(columns="_t").copy()
    seen, dup, note = {}, [], []
    for r in out.itertuples():
        if bool(U.GENERIC_ID.match(r.nid)) or len(r.nid) < 5:
            dup.append(False)
            note.append("generic id: not checkable")
            continue
        k = (r.family, r.nid)
        a403 = key.get(k, set()) - {r.source}
        prev = seen.get(k)
        if a403:
            dup.append(True)
            note.append(f"same id as an A403 patient of {', '.join(sorted(a403))}")
        elif prev is not None and prev != r.source:
            dup.append(True)
            note.append(f"same id as a replication patient of {prev}")
        else:
            dup.append(False)
            note.append("")
            seen.setdefault(k, r.source)
    out["id_overlap"] = dup
    out["id_overlap_note"] = note
    out["origin_overlap"] = False
    if a403_donors is not None:
        names = sample_names(set(a403_donors.source) | set(out.source))
        okey = {}
        for d, s in zip(a403_donors.donor, a403_donors.source):
            okey.setdefault(U.origin_key(s, d.split("|", 1)[1], names.get(d, "")), set()).add(d)
        for i, r in out.iterrows():
            k = U.origin_key(r.source, r.patient, names.get(r.donor, ""))
            hit = okey.get(k, set()) - {r.donor}
            if hit:
                out.loc[i, ["id_overlap", "origin_overlap"]] = True
                out.loc[i, "id_overlap_note"] = (out.id_overlap_note[i] + "; " if out.id_overlap_note[i] else "") + \
                    "same origin key as an A403 patient (" + ", ".join(sorted(hit)) + ")"
    return out


def patient_table(verbose=print):
    """Per-patient table of the replication candidates with inclusion or exclusion reason (`output/a426/build/{patients,sources}.csv`)."""
    frames, pat, srcs = load_replication(verbose=verbose)
    pat = overlap_with_a403(pat)
    pat["eligible"] = pat.unit & ~pat.id_overlap

    def why(r):
        if r.id_overlap:
            return "excluded: duplicate id (" + r.id_overlap_note + ")"
        if not r.unit:
            return f"excluded: not a unit ({r.n_stroma_classes} stromal classes >= 50 cells, {r.immune_cells} immune cells in compartments >= 50 cells)"
        return "included"
    pat["status"] = pat.apply(why, axis=1)
    pat["cohort"] = pat.stratum.str.split("|").str[0]
    cand = pd.read_csv(BUILD / "r1_candidates.csv")
    cand["patient"] = cand.patient.astype(str)
    cand["sorted_source"] = cand.sorted_source.fillna("")
    drop_src = {r.source: r.status for r in srcs.itertuples() if r.status.startswith("dropped")}
    have = set(zip(pat.source, pat.patient))
    extra = []
    for r in cand.itertuples():
        if (r.source, r.patient) in have:
            continue
        if not r.registered_cancer:
            reason = f"excluded: cancer {r.cancer_label} not in the registered R1 set (glioma without fibroblasts, paediatric / haematological)"
        elif r.sorted_source:
            reason = f"excluded: sorted design ({r.sorted_source})"
        elif r.source in drop_src:
            reason = f"excluded: source {drop_src[r.source]}"
        else:
            reason = None
        extra.append(dict(source=r.source, tier="R1", patient=r.patient, cancer=r.cancer_label, category=r.category, status=reason))
    extra = pd.DataFrame(extra)
    # candidates that were built but have no pooled row: depth rule or no compartment of >= 50 cells
    for s in extra.source.unique() if len(extra) else []:
        f = R1 / s / "pseudobulk.parquet"
        if not f.exists():
            extra.loc[(extra.source == s) & extra.status.isna(), "status"] = "excluded: source not built (no eligible sample or build error)"
            continue
        G = pd.read_parquet(f, columns=["donor", "compartment", "n_cells"] + (["sample_median_umi"]))
        G = G[G.compartment.str.startswith("tumour:")]
        for i in extra.index[(extra.source == s) & extra.status.isna()]:
            d = f"{s}|{extra.patient[i]}"
            g = G[G.donor == d]
            if g.empty:
                extra.loc[i, "status"] = "excluded: no tumour pseudobulk (no eligible unsorted untreated primary sample)"
            elif (g.sample_median_umi < MIN_UMI).all():
                extra.loc[i, "status"] = f"excluded: sample median UMI < {MIN_UMI}"
            else:
                extra.loc[i, "status"] = "excluded: no compartment of >= 50 cells after the depth and presence rules"
    # R2-R4 donors absent from the pooled frames
    for s, (tier, cancer, prefix) in SINGLE.items():
        f = DATA / s / "samples.csv"
        if not f.exists():
            continue
        sm = pd.read_csv(f)
        full = prefix + "|" + sm["donor" if "donor" in sm else "patient"].astype(str)
        fail = sm.assign(d=full.to_numpy()).groupby("d").passes_median_umi.apply(lambda x: not x.any())
        for d in sorted(set(full) - set(pat.donor)):
            extra = pd.concat([extra, pd.DataFrame([dict(source=s, tier=tier, patient=d.split("|", 1)[1], cancer=cancer, category=tier,
                               status=f"excluded: sample median UMI < {MIN_UMI}" if fail.get(d, False) else "excluded: no compartment of >= 50 cells after the presence rule")])],
                              ignore_index=True)
    allp = pd.concat([pat, extra], ignore_index=True)
    allp["included"] = allp.status.eq("included")
    srcs["included_patients"] = srcs.source.map(allp[allp.included].groupby("source").size()).fillna(0).astype(int)
    return allp, srcs


if __name__ == "__main__":
    P, S_ = patient_table()
    P.to_csv(BUILD / "patients.csv", index=False)
    S_.to_csv(BUILD / "sources.csv", index=False)
    pd.set_option("display.width", 250, "display.max_rows", 300)
    print(S_.to_string(index=False))
    print(P[P.included].groupby(["tier", "cancer"]).size().to_string())
    print(P.status.str.replace(r"\(.*", "", regex=True).str.slice(0, 80).value_counts().to_string())
