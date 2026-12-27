"""A626, nuclei with a recorded hour: failing left ventricles of 16 living patients (Jia et al. 2024, GSE270258), eight operated on between 6 and 10 am, eight
between 2 and 6 pm. The record has no cell types: every nucleus gets the cell type of the heart reference (A624) whose profile explains its counts best.

    python -I timed_hearts.py              # $SCCC_DATA/heart_timed_jia2024/{pseudobulk.parquet,nuclei.csv,donors.csv}, PROVENANCE.md; the hours are not used
"""
import gzip
import hashlib
import io
import re
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A624_makers/scripts"), str(HERE.parents[3]), str(HERE.parents[4])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import atlases as AT  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common.paths import DATA  # noqa: E402

DIR = DATA / "heart_timed_jia2024"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270258/suppl/GSE270258_RAW.tar"
MIN_GENES, MIN_UMI, SURE, MAX_MITO = 300, 500, .95, .10
BACKGROUND, MAX_BACKGROUND = (0, .1, .2, .3, .4, .5, .6, .7, .8, .9), .7                # free RNA differs between the hearts; doublets and empty droplets lie above
ONE = {"lymphatic endothelium": "endothelium"}                                           # by VWF, PROX1, MMRN1 most nuclei called lymphatic are blood vessels


def reference():
    """genes x cell types: share of the counts, from the healthy hearts of the map."""
    t, G, _ = AT.donors("heart", "Global heart")
    c = t["#cell"].astype(str).to_numpy()
    p = G.reset_index(drop=True).groupby(c).sum().T
    keep = pd.Series(c).value_counts()
    p = p[[k for k in p if keep[k] >= 5 and k != "erythroid cell"]]
    return p / p.sum()


def sample(tar, stem):
    """genes x nuclei counts of one patient (sparse), gene symbols."""
    from scipy import sparse
    read = lambda s: gzip.decompress(tar.extractfile(f"{stem}_{s}").read())            # noqa: E731
    genes = [r.split("\t")[1] for r in read("features.tsv.gz").decode().splitlines()]
    n = len(read("barcodes.tsv.gz").decode().splitlines())
    b = read("matrix.mtx.gz")
    at = 0
    while b[at:at + 1] == b"%":
        at = b.index(b"\n", at) + 1
    at = b.index(b"\n", at) + 1                                                        # line with the dimensions
    m = pd.read_csv(io.BytesIO(b[at:]), sep=" ", header=None, dtype=np.int32).to_numpy()
    return sparse.csc_matrix((m[:, 2], (m[:, 0] - 1, m[:, 1] - 1)), shape=(len(genes), n)), np.array(genes)


def assign(X, genes, ref):
    """Cell type of every nucleus: log likelihood of its counts under (1 - a) profile + a background, background: all droplets of the sample, a: its best value.
    Returns type, how sure it is, and a (a doublet looks like a nucleus with much background)."""
    g = pd.Index([canonical(x) for x in genes])
    use = np.flatnonzero(g.isin(ref.index) & ~g.duplicated() & ~g.str.startswith("MT-"))
    p = ref.loc[g[use]].to_numpy() + 1e-7
    p = p / p.sum(0)
    fold = np.log(p).max(1) - np.median(np.log(p), 1)
    top = np.argsort(-fold * np.sqrt(p.max(1)))[:4000]                                 # genes that tell the types apart
    q, Y = p[top] / p[top].sum(0), X[use[top]].T.tocsr().astype(np.float64)
    away = np.asarray(Y.sum(0)).ravel() + .5
    away = away / away.sum()
    L = np.stack([Y @ np.log((1 - a) * q + a * away[:, None]) for a in BACKGROUND])    # background x nuclei x types
    best = L.max(0)
    k, order = best.argmax(1), np.sort(best, 1)
    a = np.array(BACKGROUND)[L[:, np.arange(len(k)), k].argmax(0)]
    return np.array(ref.columns)[k], 1 / (1 + np.exp(np.clip(order[:, -2] - order[:, -1], -50, 0))), a


def donors():
    """Patient table of the GEO record: group letter, age, sex. The hours stand behind the letters and are looked up only when the test is scored."""
    txt = (DIR / "raw/GSE270258_family_brief.txt").read_text(errors="replace")
    out = []
    for s in txt.split("^SAMPLE = ")[1:]:
        f = lambda k, s=s: (re.search(rf"{k}: ?(.*)", s) or [None, ""])[1].strip()     # noqa: E731
        out.append(dict(donor=s.split("\n")[0].strip(), title=re.search(r"!Sample_title = (.*)", s)[1].strip(), sex=f("Sex"), age=float(f("age"))))
    return pd.DataFrame(out)


if __name__ == "__main__":
    ref = reference()
    print("reference:", list(ref.columns), flush=True)
    tar = tarfile.open(DIR / "raw/GSE270258_RAW.tar")
    stems = sorted({re.sub(r"_(barcodes|features|matrix)\.(tsv|mtx)\.gz$", "", m.name) for m in tar.getmembers() if m.isfile()})
    rows, table = [], []
    for s in stems:
        X, genes = sample(tar, s)
        umi, seen, mito = np.asarray(X.sum(0)).ravel(), np.asarray((X > 0).sum(0)).ravel(), np.asarray(X[np.char.startswith(genes.astype(str), "MT-")].sum(0)).ravel()
        ok = (seen >= MIN_GENES) & (umi >= MIN_UMI) & (mito <= MAX_MITO * umi)
        cell, post, away = assign(X[:, ok], genes, ref)
        cell = np.array([ONE.get(k, k) for k in cell], dtype=object).astype(str)
        muscle = cell == "cardiomyocyte"                                               # the background is mostly theirs: known by their size instead
        good = (post >= SURE) & np.where(muscle, (away <= MAX_BACKGROUND) | (umi[ok] >= 2 * np.median(umi[ok][~muscle])), away <= MAX_BACKGROUND)
        print(s, X.shape[1], "barcodes,", int(ok.sum()), "nuclei,", int((~good).sum()), "left out,", int(good.sum()), "kept,", int(np.median(umi[ok])), "UMI;", pd.Series(cell[good]).value_counts().to_dict(), flush=True)
        d = s.split("_")[0]
        name = pd.Index([canonical(x) for x in genes])
        Y = X[:, ok][:, good]
        for k in np.unique(cell[good]):
            c = pd.Series(np.asarray(Y[:, cell[good] == k].sum(1)).ravel(), index=name).groupby(level=0).sum()
            table.append(c.rename((d, k)))
            rows.append(dict(donor=d, cell=k, n_cells=int((cell[good] == k).sum()), depth=float(c.sum())))
    m, G = pd.DataFrame(rows), pd.concat(table, axis=1).fillna(0).T.astype(np.float32).reset_index(drop=True)
    pd.concat([m, G], axis=1).to_parquet(DIR / "pseudobulk.parquet")
    m.pivot(index="donor", columns="cell", values="n_cells").fillna(0).astype(int).to_csv(DIR / "nuclei.csv")
    donors().to_csv(DIR / "donors.csv", index=False)
    f = DIR / "raw/GSE270258_RAW.tar"
    h = hashlib.sha256()
    with open(f, "rb") as r:
        for b in iter(lambda: r.read(1 << 24), b""):
            h.update(b)
    (DIR / "PROVENANCE.md").write_text(f"# Failing hearts operated on in the morning or in the afternoon (Jia et al. 2024, Cardiovasc Res, doi 10.1093/cvr/cvae212; GSE270258)\n\n- Downloaded 2026-12-27. Source: {URL}; patient table from the public record of the series.\n- 16 living patients, single nuclei of the left ventricle; group letters A-D (title) code sleep apnoea and the hour of the operation.\n- `pseudobulk.parquet`, `nuclei.csv`: made by `paper/exploratory/A626_cells_of_the_day/scripts/timed_hearts.py` (cell types from the heart reference of A624).\n\n| file | bytes | sha256 |\n|---|---|---|\n| raw/GSE270258_RAW.tar | {f.stat().st_size} | {h.hexdigest()} |\n")
