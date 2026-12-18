"""A511 words table: every compass word of a scored run (A478 / A479 output) against its LR' rerun (output_a511).

    python words.py      -> output/words.csv (all fields), output/changes.csv (changed only), printed summary

Fields: final anchor set; gate sentence and its gene-set specificity; stage-1 pattern; per compartment shared time,
detached, shape-limited; per contrast compartment status and call per axis; body-wide verdicts.
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
EXP = HERE.parents[1]
PAIRS = [(EXP / "A478_full_rerun/output", EXP / "A478_full_rerun/output_a511"),
         (EXP / "A479_disease_scan/output", EXP / "A479_disease_scan/output_a511")]


def gate(d: Path) -> dict:
    s = (d / "summary.txt").read_text() if (d / "summary.txt").exists() else ""
    m = re.search(r"^2\. Shared time: gate (\w+)", s, re.M)
    sp = re.search(r"Against companion gene sets: pairing z .*?: ([^.\n(]+)", s)
    return {"gate": m.group(1) if m else "", "gate_specificity": sp.group(1).strip() if sp else ""}


def fields(d: Path) -> dict:
    f = {}
    if (d / "anchors.csv").exists():
        a = pd.read_csv(d / "anchors.csv")
        f[("run", "anchors")] = ";".join(sorted(a.compartment[a.anchor.astype(bool)]))
    for k, v in gate(d).items():
        f[("run", k)] = v
    if (d / "pattern.csv").exists():
        for _, r in pd.read_csv(d / "pattern.csv").iterrows():
            f[(r.compartment, "pattern")] = r.pattern
    if (d / "reading.csv").exists():
        for _, r in pd.read_csv(d / "reading.csv").iterrows():
            for c in ("shared_time", "detached", "shape_limited"):
                if c in r:
                    f[(r.compartment, c)] = str(r[c])
    if (d / "comparison.csv").exists():
        for _, r in pd.read_csv(d / "comparison.csv").iterrows():
            for c in ["status"] + [c for c in r.index if c.startswith("call_")]:
                f[(r.compartment, c)] = str(r[c])
    if (d / "body.csv").exists():
        for k, r in pd.read_csv(d / "body.csv", index_col=0).iterrows():
            f[("body", k)] = str(r.get("verdict", ""))[:160]
    return f


def main():
    rows = []
    for old_root, new_root in PAIRS:
        if not new_root.exists():
            continue
        for nd in sorted(p for p in new_root.iterdir() if p.is_dir()):
            od = old_root / nd.name
            if not od.exists():
                continue
            fo, fn = fields(od), fields(nd)
            for key in sorted(set(fo) | set(fn), key=str):
                o, n = fo.get(key, ""), fn.get(key, "")
                rows.append(dict(source=old_root.parent.name, run=nd.name, item=key[0], field=key[1], old=o, new=n,
                                 changed=str(o) != str(n)))
    W = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    W.to_csv(OUT / "words.csv", index=False)
    C = W[W.changed]
    C.to_csv(OUT / "changes.csv", index=False)
    print(W.groupby("run").changed.agg(["sum", "count"]).to_string())
    pd.set_option("display.width", 250, "display.max_colwidth", 90)
    print(C[["run", "item", "field", "old", "new"]].to_string(index=False))


if __name__ == "__main__":
    main()
