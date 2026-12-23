"""A565 / A566: compact tables of the scored runs: output/summary_body.csv (body-wide rows), summary_compartments.csv
(per compartment x axis: estimate, interval, raw p, compass call, gene-set companion), summary_gates.csv.

    python summarise.py [output dir ...]     (default: A565 and A566 output)
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
OUTS = [Path(p) for p in sys.argv[1:]] or [HERE.parent / "output", HERE.parents[1] / "A566_als_nygc/output"]
EST = {"coupling": ("d_star", "p_star", "d_star_lo", "d_star_hi"), "volume": ("log_z2_ratio", "p_log_z2", "log_z2_ratio_lo", "log_z2_ratio_hi"),
       "noise": ("log_psi_ratio", "p_log_psi", "log_psi_ratio_lo", "log_psi_ratio_hi"),
       "offset": ("offset_diff_h", "p_offset", "offset_diff_h_lo", "offset_diff_h_hi")}
def F(d, name):
    """The full table: details/<name> when the run wrote one, else <name>."""
    return d / "details" / name if (d / "details" / name).exists() else d / name


body, comp, gates = [], [], []
for out in OUTS:
    for d in sorted(p for p in out.iterdir() if p.is_dir() and p.name != "power" and F(p, "comparison.csv").exists()):
        if not F(d, "body.csv").exists():
            print("incomplete or without body table:", d.name)
            continue
        b = pd.read_csv(F(d, "body.csv"), index_col=0)
        for k, r in b.iterrows():
            body.append(dict(design=d.name, reading=k, estimate=r.get("estimate"), lo=r.get("lo"), hi=r.get("hi"),
                             p=r.get("p"), p_holm=r.get("p_holm"), mde=r.get("mde"), beats_matched=r.get("excess_over_matched"),
                             verdict=str(r.get("verdict"))[:90]))
        c = pd.read_csv(F(d, "comparison.csv"), index_col=0)
        for k, r in c.iterrows():
            for ax, (e, p, lo, hi) in EST.items():
                if e in r and pd.notna(r[e]):
                    comp.append(dict(design=d.name, compartment=k, axis=ax, estimate=r[e], lo=r.get(lo), hi=r.get(hi), p=r[p],
                                     call=r.get(f"call_{ax}"), beats_sets=r.get(f"beats_gene_sets_{ax}"),
                                     mde=r.get(f"mde_{ax}"), n=f"{r.get('donors_control')}/{r.get('donors_case')}"))
        s = json.loads(F(d, "settings.json").read_text()) if F(d, "settings.json").exists() else {}
        sh = pd.read_csv(F(d, "shared.csv"), header=None, index_col=0)[1] if F(d, "shared.csv").exists() else pd.Series(dtype=float)
        gates.append(dict(design=d.name, p_pairing=sh.get("p_pairing"), clock_share=sh.get("clock_share"),
                          anchors=", ".join(x.split(":")[-1] for x in s.get("anchors", [])) if s.get("anchors") else ""))
for n, rows in (("summary_body", body), ("summary_compartments", comp), ("summary_gates", gates)):
    df = pd.DataFrame(rows)
    df.to_csv(HERE.parent / "output" / f"{n}.csv", index=False)
    print(n, len(df))
with pd.option_context("display.width", 250, "display.max_rows", 400, "display.max_colwidth", 60):
    print(pd.DataFrame(body).round(3).to_string())
