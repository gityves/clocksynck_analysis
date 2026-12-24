"""Helpers shared by the build_*.py scripts (author files, Ensembl ids, local re-bundling). Parsing only."""
import gzip, hashlib, io, json, tarfile, time
from pathlib import Path
import numpy as np
import pandas as pd
import bundle as B


def ensembl_symbols(name: str) -> pd.Series:
    a = B.fetch(name, f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
    t = pd.read_csv(a, sep="\t", dtype=str, usecols=["EnsemblGeneID", "Symbol"]).dropna()
    return t.drop_duplicates("EnsemblGeneID").set_index("EnsemblGeneID").Symbol


def to_symbols(x: pd.DataFrame, name: str, how="sum") -> pd.DataFrame:
    """samples x Ensembl ids -> samples x symbols."""
    s = ensembl_symbols(name)
    x = x.loc[:, x.columns.isin(s.index)].copy()
    x.columns = B._symbols(s.reindex(x.columns))
    return B._collapse(x, how)


def record_local(name: str, path: Path, url: str = "") -> None:
    """Add a local file (no download) with its sha256 to raw/downloads.json."""
    log = B.raw(name) / "downloads.json"
    seen = json.loads(log.read_text()) if log.exists() else {}
    seen[Path(path).name] = dict(url=url or f"local:{path}", date=time.strftime("%F"), bytes=Path(path).stat().st_size,
                                 sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())
    log.write_text(json.dumps(seen, indent=1))


def entrez_symbols(name: str) -> pd.Series:
    a = B.fetch(name, f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
    return pd.read_csv(a, sep="\t", dtype=str, usecols=["GeneID", "Symbol"]).set_index("GeneID").Symbol


def array_with_probe_map(name: str, gpl: str, probes: pd.DataFrame, probe_to_symbol: pd.Series) -> pd.DataFrame:
    """bundle.array_matrix with our own probe -> symbol map (platforms whose annotation has no symbol column)."""
    keep = B.platform_symbols
    B.platform_symbols = lambda n, g: probe_to_symbol
    try:
        return B.array_matrix(name, gpl, probes)
    finally:
        B.platform_symbols = keep


def ratio_matrix(name, gpl, probes):
    """Two-colour log ratios (not logged again): samples x symbols, probes of one symbol averaged."""
    import numpy as np
    s = B.platform_symbols(name, gpl)
    x = probes.apply(pd.to_numeric, errors="coerce")
    x = x.loc[x.notna().mean(1) > 0.9].T
    x = x.fillna(x.mean()).astype(np.float32)
    x.columns = B._symbols(s.reindex(x.columns.astype(str)).fillna(""))
    x = x.loc[:, [bool(c) and c.lower() not in ("nan", "na", "none", "---") for c in x.columns]]
    return x.T.groupby(level=0).mean().T


def local_log(name, files):
    """Record local files (path + sha256) in the bundle's raw/downloads.json instead of downloading them."""
    import hashlib, json, time
    from pathlib import Path
    p = B.raw(name) / "downloads.json"
    log = json.loads(p.read_text()) if p.exists() else {}
    for f in map(Path, files):
        log[f.name] = dict(url=str(f) + " (local copy of the GEO file)", date=time.strftime("%F"), bytes=f.stat().st_size,
                           sha256=hashlib.sha256(f.read_bytes()).hexdigest())
    p.write_text(json.dumps(log, indent=1))


import json  # noqa: E402


def use_local(name, files):
    """Make local files the bundle's raw files (symlink, path + sha256 recorded) so B.series_matrix / B.fetch do not download them."""
    from pathlib import Path
    for f in map(Path, files):
        t = B.raw(name) / f.name
        if not t.exists():
            t.symlink_to(f)
    local_log(name, files)


def ensembl_to_symbol(x):
    """Columns of Ensembl gene ids -> symbols (NCBI human gene table), counts summed."""
    import pandas as pd
    a = B.fetch("_annot_cache", f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")
    ann = pd.read_csv(a, sep="\t", dtype=str, usecols=["EnsemblGeneID", "Symbol"]).dropna().drop_duplicates("EnsemblGeneID").set_index("EnsemblGeneID").Symbol
    x = x.copy()
    x.columns = B._symbols(ann.reindex(x.columns.astype(str).str.split(".").str[0]).fillna(""))
    return B._collapse(x, "sum")
