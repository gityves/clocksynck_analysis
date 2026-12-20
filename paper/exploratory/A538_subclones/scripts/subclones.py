"""A538 feasibility (NO clock statistic): copy-number subclones within the A486 cancer cells of the 387 patients.

Stored per-cell calls (`$SCCC_DATA/cnv*/<study>.csv.gz`: cnv_score, clonality, cnv_call) are scalars; `clonality` is a correlation with the
patient's tumour consensus, NOT a subclone label. Profiles are therefore recomputed per cell (cancer_common.cnv, inferCNV-like):
log CP10k minus the patient's own non-malignant reference cells (BASELINE compartments of the same patient; the source's pooled
reference if < 50 own cells), clipped, running mean over 101 genes in genome order, centred on the cell median.
Genes EXCLUDED from the profile: the 14 clock genes, genes within 5 Mb of one, CLOCK_LIKE, every gene of the A100 GTEx rhythmic table.
Cells: the A486 cancer cells (same reading order as A486 build.py). Where stored calls exist, the called-malignant cells (all kept);
otherwise (marker epithelium) only "clearly aberrant" cells: profile score (mean squared profile) above the q95 of the patient's reference cells
scored the same way.
Subclone rule (fixed): PCA (10 comps, profile subsampled every 10th gene) -> KMeans k=2..4 (n_init 10, seed 0) -> k with maximal silhouette
(<= 3000 cells) -> accept iff (i) >= 2 clusters of >= 50 cells, (ii) the two largest such clusters' mean profiles differ by >= 0.1 log units
(absolute) over a contiguous same-sign run >= 10 Mb on one chromosome, (iii) silhouette >= 0.15. Subclone 1 / 2 = the two largest.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A538_subclones/scripts/subclones.py --jobs 3
-> output/subclones/<source>.csv.gz (all cancer cells), output/feasibility/{patients,summary}.csv
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
A401 = PAPER / "exploratory/A401_cancer_timekeeping"
for p in (A401 / "scripts", A401 / "build_geo", PAPER):
    sys.path.insert(0, str(p))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from sklearn.cluster import KMeans  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402
from sklearn.metrics import normalized_mutual_info_score, silhouette_score  # noqa: E402

import a423 as S  # noqa: E402
import a401 as U  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES, canonical  # noqa: E402
from common.datasets.cancer_common import cnv  # noqa: E402

OUT = HERE.parents[1] / "output"
SET387 = PAPER / "exploratory/A537_shared_state/output/inventory/set387_patients.csv"
A100 = PAPER / "results/figure_3/output/gtex_cues/a100_rhythmic_pairs.csv.gz"
UNITS_BASE = S.BASELINE
MIN_REF, MAX_REF, MIN_SUB, SIL_MIN, DIFF_MIN, SEG_MB, NEAR_MB = 50, 2000, 50, 0.15, 0.1, 10.0, 5.0
N_PC, STEP, SIL_N, CHUNK = 10, 10, 3000, 5


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def excluded() -> set:
    a = pd.read_csv(A100, usecols=["gene"]).gene
    return {str(g).upper() for g in [*CLOCK_GENES, *CLOCK_LIKE, *a, "BMAL1"]}


def gene_axis(names, pos):
    """Columns (genome order), chromosome, start (bp) of the profile genes after the exclusions."""
    pu = pos.assign(symbol=pos.symbol.str.upper())
    cols, chrom = cnv.genome_order(np.array(names), pu)
    sym = np.array([str(n).upper() for n in names])[cols]
    q = pu.reset_index(drop=True).drop_duplicates("symbol").set_index("symbol")
    start = q.loc[sym, "start"].to_numpy(float)
    clk = q.reindex([g.upper() for g in [*CLOCK_GENES, "BMAL1"]]).dropna()
    near = np.zeros(len(cols), bool)
    for _, r in clk.iterrows():
        near |= (chrom == int(r["chr"])) & (np.abs(start - r["start"]) < NEAR_MB * 1e6)
    keep = ~(np.isin(sym, list(excluded())) | near)
    return cols[keep], chrom[keep], start[keep]


def read_patients(source, patients):
    """{patient: dict(X cancer cells csr, umi, sample, bc, R reference csr, Rumi)} on one canonical gene axis, A486 cell order."""
    samples = S.geo_samples(source, set(patients)) if source in U.GEO_CANCER else S.a388_samples(source, set(patients))
    calls = S.stored_calls(source)
    ids, names, acc = {}, [], {}
    rng = np.random.default_rng(538)
    for sample, patient, load in samples:
        X, _g, umi, comp, bcs, sym = load()
        X, umi, bcs = sp.csr_matrix(X), np.asarray(umi, float), np.asarray(bcs).astype(str)
        gi = []
        for s in sym:
            c = canonical(str(s))
            if c not in ids:
                ids[c] = len(names)
                names.append(c)
            gi.append(ids[c])
        gi = np.array(gi)
        P = sp.csr_matrix((np.ones(len(gi)), (np.arange(len(gi)), gi)), shape=(len(gi), len(names)))
        epi = comp == "epithelial"
        if calls is not None:
            m = calls.reindex(pd.MultiIndex.from_arrays([np.full(len(bcs), sample), bcs]))
            epi = epi & (m.cnv_call.to_numpy(object) == "malignant")
        ref = np.flatnonzero(np.isin(comp, UNITS_BASE))
        if len(ref) > MAX_REF:
            ref = np.sort(rng.choice(ref, MAX_REF, replace=False))
        d = acc.setdefault(patient, dict(X=[], umi=[], sample=[], bc=[], R=[], Rumi=[]))
        i = np.flatnonzero(epi)
        d["X"].append((X[i] @ P).tocsr().astype(np.float32)); d["umi"].append(umi[i])
        d["sample"].append(np.full(len(i), sample)); d["bc"].append(bcs[i])
        d["R"].append((X[ref] @ P).tocsr().astype(np.float32)); d["Rumi"].append(umi[ref])
        del X
    n = len(names)
    out = {}
    for p, d in acc.items():
        for k in ("X", "R"):
            for M in d[k]:
                M.resize((M.shape[0], n))
        out[p] = dict(X=sp.vstack(d["X"]).tocsr(), umi=np.concatenate(d["umi"]), sample=np.concatenate(d["sample"]),
                      bc=np.concatenate(d["bc"]), R=sp.vstack(d["R"]).tocsr(), Rumi=np.concatenate(d["Rumi"]))
    return out, np.array(names), calls is not None


def profiles_chunked(X, umi, cols, base, chrom, expressed, size=3000):
    P, S_ = [], []
    for k in range(0, X.shape[0], size):
        Pk = cnv.profiles(cnv.log_norm(X[k:k + size], umi[k:k + size], cols), base, chrom, expressed)
        S_.append(cnv.score(Pk))
        P.append(Pk[:, ::STEP].copy())
    return (np.vstack(P) if P else np.zeros((0, 0))), (np.concatenate(S_) if S_ else np.zeros(0))


def segments(diff, chrom, start):
    """Longest contiguous same-sign run of |diff| >= DIFF_MIN on one chromosome (Mb) and its mean difference."""
    best, mean = 0.0, 0.0
    big = np.abs(diff) >= DIFF_MIN
    i, n = 0, len(diff)
    while i < n:
        if not big[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and big[j + 1] and chrom[j + 1] == chrom[i] and np.sign(diff[j + 1]) == np.sign(diff[i]):
            j += 1
        mb = (start[j] - start[i]) / 1e6
        if mb > best:
            best, mean = mb, float(diff[i:j + 1].mean())
        i = j + 1
    return best, mean


def call_subclones(P, chrom, start, umi, sample):
    """Fixed rule; returns (labels 0/1/2 per cell, info dict)."""
    n = len(P)
    info = dict(n_cells=n, k=0, silhouette=np.nan, n_big=0, size1=0, size2=0, seg_mb=0.0, seg_diff=0.0, qualifies=False, reason="")
    if n < 2 * MIN_SUB:
        info["reason"] = "< 100 cells"
        return np.zeros(n, int), info
    Z = PCA(n_components=min(N_PC, P.shape[1], n - 1), random_state=0).fit_transform(P)
    rng = np.random.default_rng(0)
    sub = np.arange(n) if n <= SIL_N else np.sort(rng.choice(n, SIL_N, replace=False))
    best = None
    for k in (2, 3, 4):
        lab = KMeans(k, n_init=10, random_state=0).fit_predict(Z)
        if len(np.unique(lab[sub])) < 2:
            continue
        s = silhouette_score(Z[sub], lab[sub])
        if best is None or s > best[0]:
            best = (s, k, lab)
    if best is None:
        info["reason"] = "no valid clustering"
        return np.zeros(n, int), info
    s, k, lab = best
    info.update(k=k, silhouette=float(s))
    cnt = np.bincount(lab, minlength=k)
    big = [c for c in np.argsort(-cnt) if cnt[c] >= MIN_SUB]
    info["n_big"] = len(big)
    info["pc1_depth_corr"] = float(np.corrcoef(Z[:, 0], np.log(np.maximum(umi, 1)))[0, 1])
    if len(big) < 2:
        info["reason"] = "(i) < 2 clusters of >= 50 cells"
        return np.zeros(n, int), info
    a, b = big[:2]
    info.update(size1=int(cnt[a]), size2=int(cnt[b]))
    seg, sd = segments(P[lab == a].mean(0) - P[lab == b].mean(0), chrom, start)
    info.update(seg_mb=float(seg), seg_diff=float(sd))
    info["median_umi_ratio"] = float(np.median(umi[lab == a]) / np.median(umi[lab == b]))
    info["nmi_sample"] = float(normalized_mutual_info_score(sample[(lab == a) | (lab == b)], lab[(lab == a) | (lab == b)])) if len(np.unique(sample)) > 1 else 0.0
    if seg < SEG_MB:
        info["reason"] = "(ii) no arm-level segment difference"
    elif s < SIL_MIN:
        info["reason"] = "(iii) silhouette < 0.15"
    else:
        info.update(qualifies=True, reason="ok")
    out = np.zeros(n, int)
    if info["qualifies"]:
        out[lab == a], out[lab == b] = 1, 2
    return out, info


def do_source(source, patients, meta, tag=""):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    f = OUT / "subclones" / f"{source}{tag}.csv.gz"
    ft = OUT / "feasibility" / f"part_{source}{tag}.csv"
    if f.exists() and ft.exists():
        return source, pd.read_csv(ft), ""
    try:
        pats, names, stored = read_patients(source, patients)
        cols, chrom, start = gene_axis(names, cnv.positions())
        rows, cells = [], []
        pool = sp.vstack([d["R"] for d in pats.values()]).tocsr()
        poolu = np.concatenate([d["Rumi"] for d in pats.values()])
        for p, d in pats.items():
            donor = f"{source}|{p}"
            r = dict(donor=donor, source=source, patient=p, cancer=meta.get(donor), calls_stored=stored, n_cancer_cells=d["X"].shape[0],
                     n_genes_profile=len(cols))
            n = d["X"].shape[0]
            if n < 2 * MIN_SUB:
                rows.append({**r, "reason": "< 100 cancer cells", "qualifies": False})
                continue
            R, Ru = d["R"], d["Rumi"]
            r["reference"] = "own"
            if R.shape[0] < MIN_REF:
                R, Ru, r["reference"] = pool, poolu, "source_pool"
            r["n_ref"] = R.shape[0]
            E = cnv.log_norm(R, Ru, cols)
            base = E.mean(0)
            expressed = np.asarray(d["X"][:, cols].sum(0)).ravel() / n >= 0.1
            _, rscore = profiles_chunked(R, Ru, cols, base, chrom, expressed)
            P, score = profiles_chunked(d["X"], d["umi"], cols, base, chrom, expressed)
            thr = float(np.quantile(rscore, 0.95))
            r["score_thr_q95_ref"], r["median_score"] = thr, float(np.median(score))
            aber = np.ones(n, bool) if stored else score > thr
            r["n_aberrant"], r["rule_cells"] = int(aber.sum()), "stored_malignant" if stored else "score>q95_ref"
            ex = np.flatnonzero(aber)
            ch = chrom[::STEP][:P.shape[1]]
            st = start[::STEP][:P.shape[1]]
            lab = np.zeros(n, int)
            if len(ex) >= 2 * MIN_SUB:
                l, info = call_subclones(P[ex], ch, st, d["umi"][ex], d["sample"][ex])
                lab[ex] = l
                r.update(info)
            else:
                r.update(reason="< 100 aberrant cells", qualifies=False)
            rows.append(r)
            cells.append(pd.DataFrame(dict(donor=donor, cell_idx=np.arange(n), sample=d["sample"], barcode=d["bc"], score=score,
                                           aberrant=aber, subclone=lab)))
            log(f"{source} {p}: n={n} aberrant={int(aber.sum())} k={r.get('k')} sil={r.get('silhouette')} q={r.get('qualifies')}")
        if cells:
            pd.concat(cells).to_csv(f, index=False)
        R = pd.DataFrame(rows)
        R.to_csv(ft, index=False)
        return source, R, ""
    except Exception as e:  # noqa: BLE001
        import traceback
        return source, None, traceback.format_exc()[-600:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    (OUT / "subclones").mkdir(parents=True, exist_ok=True)
    (OUT / "feasibility").mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    T = pd.read_csv(SET387)
    meta = dict(zip(T.donor, T.cancer))
    todo = []
    for s, g in T.groupby("source"):
        if a.only and s not in a.only:
            continue
        ids = g.id.astype(str).tolist()
        for k in range(0, len(ids), CHUNK):  # chunks of patients bound the memory of the large cohorts
            todo.append((s, ids[k:k + CHUNK], f"_c{k // CHUNK}"))
    todo.sort(key=lambda x: -len(x[1]))
    tabs, errs = [], []
    for s, R, e in Parallel(n_jobs=a.jobs, return_as="generator")(delayed(do_source)(s, p, meta, t) for s, p, t in todo):
        if R is None:
            errs.append((s, e)); log(f"{s}: FAILED {e}")
        else:
            tabs.append(R); log(f"{s}: done, {int(R.get('qualifies', pd.Series(dtype=bool)).fillna(False).sum())} qualify of {len(R)}")
            pd.concat(tabs).to_csv(OUT / "feasibility/patients_partial.csv", index=False)
    pd.DataFrame(errs, columns=["source", "error"]).to_csv(OUT / "feasibility/errors.csv", index=False)
    log(f"done {(time.time() - t0) / 60:.1f} min")
    if tabs and not a.only:
        pd.concat(tabs, ignore_index=True).to_csv(OUT / "feasibility/patients.csv", index=False)


if __name__ == "__main__":
    main()
