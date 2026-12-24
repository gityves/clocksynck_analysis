"""Workaround for bundle.platform_symbols: a probe annotated with several symbols ('MIR6883///PER1') keeps only the first, so
clock genes sharing a probe with another gene are lost (PER1 on GPL570). Here such a probe is given the clock-gene symbol if it has one."""
import gzip
import io
import re
import pandas as pd
import bundle as B

_orig = B.platform_symbols


def _fixed(name: str, gpl: str) -> pd.Series:
    s = _orig(name, gpl)
    d = B.raw(name)
    f = d / f"{gpl}.annot.gz"
    text = gzip.open(f, "rt", errors="replace").read() if f.exists() else (d / f"{gpl}_table.txt").read_text(errors="replace")
    t = pd.read_csv(io.StringIO(text.partition("!platform_table_begin\n")[2].partition("!platform_table_end")[0]), sep="\t", dtype=str, low_memory=False).set_index("ID")
    col = next((c for c in t.columns if c.strip().lower() in ("gene symbol", "symbol", "gene_symbol", "ilmn_gene", "genesymbol", "gene symbols", "orf")), None)
    if col is None:
        return s
    parts = t[col].fillna("").str.split(r"\s*///\s*|\s*;\s*|\s*,\s*")
    clock = set(B.CLOCK_GENES)
    pick = parts.map(lambda p: next((g for g in p if B.canonical(g.strip()) in clock), None))
    out = s.copy()
    hit = pick.dropna()
    out.loc[hit.index.intersection(out.index)] = hit.loc[hit.index.intersection(out.index)]
    return out


B.platform_symbols = _fixed
