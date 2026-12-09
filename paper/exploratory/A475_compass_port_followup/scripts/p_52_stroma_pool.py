"""A475 Part 2 row 5.2 (A427 P2): pool the A470 E3 compass runs' gate pairing z over cancers with `cs.pool`.
`cs.pool` needs Compass objects; the saved tables are wrapped in light stubs exposing the attributes pool reads
(friction logged). No new compass run.   python p_52_stroma_pool.py"""
import sys
from pathlib import Path
from types import SimpleNamespace as NS

import pandas as pd

import clocksync as cs

E3 = Path(__file__).resolve().parents[2] / "A470_compass_port_check/output"
OUT = Path(__file__).resolve().parents[1] / "output"
CANCERS = "BLCA BRCA CESC COAD ESCA HNSC KIRC LIHC LUAD OV PAAD PRAD STAD THCA".split()


def stub(c):
    d = E3 / f"e3_{c}"
    s = pd.read_csv(d / "shared.csv", header=None, index_col=0)[1].to_dict()
    g = lambda k: float(s[k]) if s.get(k) not in (None, "") else None
    gate = NS(passes=str(s["passes"]) == "True", p_pairing=g("p_pairing"), p_acrophase=g("p_acrophase"),
              n_donors=int(float(s["n_donors"])), pairing_z=g("pairing_z"))
    gs = {k: g(k) for k in ("gene_sets_matched_q95", "gene_sets_responsive_q95") if g(k) is not None}
    pat = pd.read_csv(d / "pattern.csv", index_col=0)
    return NS(pattern=pat, shared=dict(gate=gate, gene_sets=gs), comparison=None, body=None, pairs=None), s


def main(cancers, tag):
    runs, rows = {}, []
    for c in cancers:
        r, s = stub(c)
        runs[c] = r
        qs = [float(s[k]) for k in ("gene_sets_matched_q95", "gene_sets_responsive_q95") if s.get(k) not in (None, "")]
        q = max(qs) if qs else float("nan")
        rows.append(dict(cancer=c, n_donors=r.shared["gate"].n_donors, passes=r.shared["gate"].passes,
                         pairing_z=r.shared["gate"].pairing_z, matched_q95=s.get("gene_sets_matched_q95"),
                         responsive_q95=s.get("gene_sets_responsive_q95"), q_max=q,
                         beats_both=bool(r.shared["gate"].passes and r.shared["gate"].pairing_z > q)))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / f"p52_per_cancer_{tag}.csv", index=False)
    P = cs.pool(runs)
    P.to_dir(OUT / f"p52_pool_{tag}")
    print(tag, "beats both:", int(t.beats_both.sum()), "of", len(t), "; gate passes", int(t.passes.sum()))
    print(P.summary().split("\n2.")[1].split("\n")[0:2])
    print(P.shared_pooled)
    print(t.to_string())


if __name__ == "__main__":
    main(CANCERS, "14")
    main([c for c in CANCERS if c != "BLCA"], "13")
