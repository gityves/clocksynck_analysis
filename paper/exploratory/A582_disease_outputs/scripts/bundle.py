"""Cohort bundles for the clock-against-outputs reading (A580-A586): one format for every open bulk cohort.

A bundle is a folder `$SCCC_DATA/outputs_bundles/<name>/` with
  raw/           the downloads (parsed only, never executed)
  expr.parquet   samples x genes (approved symbols), float32; raw counts (RNA-seq) or log2 intensities (arrays)
  meta.csv       one row per sample, same order as expr: sample, person, tissue, arm (control | case), condition, timepoint,
                 response, severity, age, sex, batch, plus any other column of use
  bundle.json    accession, disease class, title, kind (counts | tpm | log2), tissues, persons per arm, notes
  PROVENANCE.md  URL, date and sha256 of every download

BLIND: building a bundle never relates one gene to another. `check` prints only which genes are present and their mean level.

    from bundle import fetch, ncbi_counts, series_matrix, array_matrix, save
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
from clocksync.genes import CLOCK_GENES, canonical  # noqa: E402
from common.paths import DATA  # noqa: E402

ROOT = DATA / "outputs_bundles"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
NCBI = f"{GEO}/rnaseq_counts"
COLUMNS = ["sample", "person", "tissue", "arm", "condition", "timepoint", "response", "severity", "age", "sex", "batch"]


def raw(name: str) -> Path:
    d = ROOT / name / "raw"
    d.mkdir(parents=True, exist_ok=True)
    return d


def fetch(name: str, url: str, file: str | None = None, tries: int = 3) -> Path:
    """Download `url` into the bundle's raw folder (kept if already there); records the sha256 in downloads.json."""
    out = raw(name) / (file or url.split("/")[-1])
    log = raw(name) / "downloads.json"
    seen = json.loads(log.read_text()) if log.exists() else {}
    if out.exists() and out.name in seen:
        return out
    for k in range(tries):
        r = subprocess.run(["curl", "-fsSL", "--retry", "2", "--max-time", "1800", "-o", str(out), url])
        if r.returncode == 0 and out.exists() and _as_named(out):
            break
        time.sleep(5 * (k + 1))
    else:
        out.unlink(missing_ok=True)
        raise OSError(f"download failed: {url}")
    seen[out.name] = dict(url=url, date=time.strftime("%F"), bytes=out.stat().st_size,
                          sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    log.write_text(json.dumps(seen, indent=1))
    return out


def _as_named(f: Path) -> bool:
    """The first bytes fit the file's extension: a server may answer an unknown address with a web page and status 200."""
    with open(f, "rb") as h:
        head = h.read(512)
    magic = {".gz": b"\x1f\x8b", ".tgz": b"\x1f\x8b", ".zip": b"PK", ".xlsx": b"PK", ".bz2": b"BZh"}.get(f.suffix.lower())
    return head.startswith(magic) if magic else bool(head) and not head.lstrip().lower().startswith((b"<!doctype html", b"<html"))


def folder(acc: str) -> str:
    return re.sub(r"\d{1,3}$", "nnn", acc)


def listing(url: str) -> list[str]:
    r = subprocess.run(["curl", "-fsSL", "--max-time", "60", url], capture_output=True, text=True)
    return [h for h in re.findall(r'href="([^"?/][^"]*)"', r.stdout) if not h.startswith("http")]


def _symbols(names) -> list[str]:
    return [canonical(str(g).strip()) for g in names]


def _collapse(x: pd.DataFrame, how: str) -> pd.DataFrame:
    """One column per symbol: counts are summed, intensities keep the probe with the highest mean."""
    x = x.loc[:, [bool(c) and c.lower() not in ("nan", "na", "none", "---") for c in x.columns]]
    if how == "sum":
        return x.T.groupby(level=0).sum().T
    order = np.argsort(-np.nan_to_num(x.mean(0).to_numpy(float), nan=-np.inf), kind="stable")
    x = x.iloc[:, order]
    return x.loc[:, ~x.columns.duplicated()]


def ncbi_counts(name: str, acc: str) -> pd.DataFrame:
    """NCBI's uniform raw counts of an RNA-seq series (GRCh38.p13): GSM samples x symbols."""
    f = fetch(name, f"{NCBI}/{folder(acc)}/{acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    a = fetch(name, f"{NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
    x = pd.read_csv(f, sep="\t", index_col=0)
    ann = pd.read_csv(a, sep="\t", dtype=str, usecols=["GeneID", "Symbol"]).set_index("GeneID").Symbol
    x.index = _symbols(ann.reindex(x.index.astype(str)))
    return _collapse(x.T.astype(np.float32), "sum")


def series_matrix(name: str, acc: str) -> dict[str, tuple[pd.DataFrame, pd.DataFrame]]:
    """platform -> (sample table, probe table) of every series matrix of an accession. Sample table: index GSM, columns title,
    source_name_ch1, ... and one column per `key: value` characteristic. Probe table: probes x GSM (empty for sequencing)."""
    base = f"{GEO}/series/{folder(acc)}/{acc}/matrix/"
    out = {}
    for f in [h for h in listing(base) if h.endswith("series_matrix.txt.gz")]:
        text = gzip.open(fetch(name, base + f, f), "rt", errors="replace").read()
        head, _, rest = text.partition("!series_matrix_table_begin\n")
        rows, chars, platform = {}, {}, f
        for line in head.splitlines():
            if not line.startswith("!Sample_"):
                continue
            key, *v = line.split("\t")
            v, key = [s.strip().strip('"') for s in v], key[len("!Sample_"):]
            if key.startswith("characteristics_ch"):
                for i, s in enumerate(v):
                    if ":" in s:
                        a, b = s.split(":", 1)
                        chars.setdefault(a.strip().lower(), {})[i] = b.strip()
            elif key not in rows:
                rows[key] = v
        gsm = rows.pop("geo_accession")
        meta = pd.DataFrame({k: v for k, v in rows.items() if len(v) == len(gsm)}, index=gsm)
        for a, d in chars.items():
            meta[a] = [d.get(i, "") for i in range(len(gsm))]
        platform = meta.platform_id.iloc[0] if "platform_id" in meta else f
        body = rest.partition("!series_matrix_table_end")[0]
        x = pd.read_csv(io.StringIO(body), sep="\t", index_col=0, low_memory=False) if body.count("\n") > 1 else pd.DataFrame()
        out[platform] = (meta, x)
    return out


def platform_symbols(name: str, gpl: str) -> pd.Series:
    """probe -> symbol from the GEO annotation file of a platform, else from its full table."""
    base = f"{GEO}/platforms/{folder(gpl)}/{gpl}/annot/"
    if f"{gpl}.annot.gz" in listing(base):
        f = fetch(name, f"{base}{gpl}.annot.gz")
        text = gzip.open(f, "rt", errors="replace").read()
    else:
        f = fetch(name, f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=data", f"{gpl}_table.txt")
        text = f.read_text(errors="replace")
    body = text.partition("!platform_table_begin\n")[2].partition("!platform_table_end")[0]
    t = pd.read_csv(io.StringIO(body), sep="\t", dtype=str, low_memory=False).set_index("ID")
    col = next((c for c in t.columns if c.strip().lower() in
                ("gene symbol", "symbol", "gene_symbol", "ilmn_gene", "genesymbol", "gene symbols", "orf")), None)
    if col is None and "gene_assignment" in t.columns:   # Affymetrix ST arrays: "NM_x // SYMBOL // title ..."
        s = t.gene_assignment.fillna("").str.split(" // ").str[1].fillna("")
    elif col is None:
        raise KeyError(f"{gpl}: no symbol column among {list(t.columns)[:20]}")
    else:
        s = t[col].fillna("")
    s = s.str.split(r"\s*///\s*|\s*;\s*|\s*,\s*").str[0]
    return s[~s.index.duplicated()]


def array_matrix(name: str, gpl: str, probes: pd.DataFrame) -> pd.DataFrame:
    """GSM samples x symbols, log2 (a linear matrix is logged), the probe with the highest mean per symbol."""
    s = platform_symbols(name, gpl)
    x = probes.apply(pd.to_numeric, errors="coerce")
    x = x.loc[x.notna().mean(1) > 0.9]
    if np.nanquantile(x.to_numpy(float), 0.99) > 50:
        x = np.log2(x.clip(lower=1))
    x = x.T.fillna(x.mean(1)).astype(np.float32)
    x.columns = _symbols(s.reindex(x.columns.astype(str)).fillna(""))
    return _collapse(x, "max")


def save(name: str, expr: pd.DataFrame, meta: pd.DataFrame, *, acc: str, disease_class: str, title: str, kind: str,
         notes: str = "") -> None:
    """Write a bundle. `meta` is indexed by the samples of `expr` (any order); both keep the samples they share."""
    if kind not in ("counts", "tpm", "log2"):
        raise ValueError(kind)
    both = [s for s in meta.index if s in expr.index]
    meta, expr = meta.loc[both].copy(), expr.loc[both].astype(np.float32)
    meta["sample"] = both
    for c in COLUMNS:
        if c not in meta:
            meta[c] = np.nan
    if not set(meta.arm.dropna()) <= {"control", "case"}:
        raise ValueError(f"arm must be control or case: {set(meta.arm)}")
    if meta.person.isna().any() or meta.tissue.isna().any():
        raise ValueError("every sample needs a person and a tissue")
    d = ROOT / name
    d.mkdir(parents=True, exist_ok=True)
    expr.to_parquet(d / "expr.parquet")
    meta[COLUMNS + [c for c in meta.columns if c not in COLUMNS]].to_csv(d / "meta.csv", index=False)
    info = dict(name=name, acc=acc, disease_class=disease_class, title=title, kind=kind, tissues=sorted(set(meta.tissue)),
                samples=len(meta), genes=expr.shape[1], notes=notes,
                persons={str(k): int(v) for k, v in meta.groupby("arm").person.nunique().items()},
                conditions={str(k): int(v) for k, v in meta.groupby("condition").person.nunique().items()})
    (d / "bundle.json").write_text(json.dumps(info, indent=1))
    log = json.loads((d / "raw" / "downloads.json").read_text())
    (d / "PROVENANCE.md").write_text(f"# {name}: {title}\n\nOpen data, parsed only, built with `A582_disease_outputs/scripts/bundle.py`.\n\n"
                                     + "".join(f"- {k}: {v['url']} ({v['date']}, {v['bytes']} bytes), sha256 {v['sha256']}\n" for k, v in log.items()))
    check(name)


def check(name: str) -> None:
    d = ROOT / name
    info, x, m = json.loads((d / "bundle.json").read_text()), pd.read_parquet(d / "expr.parquet"), pd.read_csv(d / "meta.csv", low_memory=False)
    here = [g for g in CLOCK_GENES if g in x.columns]
    dup = int(m.duplicated(["person", "tissue", "timepoint"]).sum())
    print(f"{name} [{info['disease_class']}] {info['kind']}: {len(m)} samples, {x.shape[1]} genes, clock genes {len(here)} of {len(CLOCK_GENES)}, "
          f"persons {info['persons']}, tissues {info['tissues']}, conditions {info['conditions']}, repeated person-tissue-time {dup}")
    if not (m["sample"].astype(str) == x.index.astype(str)).all():
        raise ValueError("meta and expr are not in the same order")
    level = x[here].mean(0) if info["kind"] == "log2" else np.log2(1e6 * x[here].mean(0) / x.sum(1).mean() + 0.5)
    print("  mean level:", ", ".join(f"{g} {v:.1f}" for g, v in level.items()))


if __name__ == "__main__":
    for n in sys.argv[1:] or sorted(p.parent.name for p in ROOT.glob("*/bundle.json")):
        check(n)
