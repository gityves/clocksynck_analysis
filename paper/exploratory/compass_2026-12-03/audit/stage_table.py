"""Audit Part 2.5: the per-stage table of the report, merged from `output/profile/paper_extrapolation.csv` (fast mode
measured on 1 and 3 workers; paper mode measured through the stage-2 gate, extrapolated beyond) and the peak memory of
the profiles.

    python stage_table.py   ->  output/profile/stage_table.md
"""

import re

import pandas as pd

from common import OUT

P = OUT / "profile"
GROUPS = [("inputs, anchors", ("inputs", "anchors")), ("stage 1: pattern, iota", ("stage 1",)),
          ("stage 2: gate", ("stage 2: gate",)), ("stage 2: gate on the gene sets", ("stage 2: gate on",)),
          ("stage 3: reading, shared time, gene noise, contamination", ("stage 3",)),
          ("stage 4: contrast", ("stage 4: contrast (",)), ("stage 4: contrast on the gene sets", ("stage 4: contrast on",)),
          ("stage 4: detection limits", ("stage 4: detection",)), ("stage 4: arrangement", ("stage 4: arrangement",)),
          ("stage 4: bracket, core loop", ("stage 4: shape bracket",)),
          ("stage 4: real-shape null", ("stage 4: real-shape",)), ("stage 5, finish", ("stage 5", "stage 4: labels"))]


def peak(name):
    m = re.search(r"peak RSS ([0-9.]+) GB", (P / f"{name}_summary.txt").read_text())
    return float(m.group(1)) if m else float("nan")


def main():
    t = pd.read_csv(P / "paper_extrapolation.csv")
    main_rows = t[~t.stage.str.startswith("if ")]
    used, rows = set(), []
    for label, prefixes in GROUPS:
        m = main_rows[[any(s.startswith(p) for p in prefixes) and i not in used for i, s in main_rows.stage.items()]]
        m = m[~m.index.isin(used)]
        if label == "stage 2: gate":
            m = m[m.stage == "stage 2: gate"]
        used |= set(m.index)
        rows.append(dict(stage=label, fast_1=m.fast_j1_s.sum(), fast_3=m.fast_j3_s.sum(), paper_h=m.paper_s.sum() / 3600,
                         basis=", ".join(dict.fromkeys(m.paper_basis)), n_jobs=", ".join(dict.fromkeys(m.n_jobs_honoured))))
    assert used == set(main_rows.index), main_rows.loc[~main_rows.index.isin(used), "stage"].tolist()
    r = pd.DataFrame(rows)
    tot = dict(stage="**total**", fast_1=r.fast_1.sum(), fast_3=r.fast_3.sum(), paper_h=r.paper_h.sum(), basis="",
               n_jobs="")
    calls = t[t.stage.str.startswith("if ")]
    extra = dict(stage="if 3 compartments are called: bracket and core-loop bootstraps (not in the profile)",
                 fast_1=calls.fast_model_s.sum(), fast_3=float("nan"), paper_h=calls.paper_s.sum() / 3600,
                 basis="model", n_jobs="bracket only")
    r = pd.concat([r, pd.DataFrame([tot, extra])], ignore_index=True)
    fmt = lambda x: "—" if pd.isna(x) or x == 0 else f"{x:,.0f}"
    lines = ["| stage | fast, 1 worker (s) | fast, 3 workers (s) | paper, CPU (h) | paper basis | `n_jobs` |",
             "|---|---|---|---|---|---|"]
    for x in r.itertuples():
        ph = "—" if x.paper_h == 0 else (f"{x.paper_h:.2f}" if x.paper_h < 0.1 else f"{x.paper_h:.1f}")
        f1 = fmt(x.fast_1) + (" (model)" if x.stage.startswith("if ") else "")
        lines.append(f"| {x.stage} | {f1} | {fmt(x.fast_3)} | {ph} | {x.basis} | {x.n_jobs} |")
    lines.append("")
    lines.append(f"Peak resident memory (process tree): fast 1 worker {peak('fast_j1'):.2f} GB, fast 3 workers "
                 f"{peak('fast_j3'):.2f} GB, paper through stage 2 {peak('paper_j1_to_gatesets'):.2f} GB.")
    (P / "stage_table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
