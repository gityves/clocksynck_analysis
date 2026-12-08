"""A473 B3: host-referenced offsets on the free host vs the exclusion host, against known time (mouse colon A273 arms
C-DC and R-DC, aorta A279 aligned arm).

A273's own untimed pairwise statistic is host-free (complex correlation of two compartments), so the host can only
matter for host-referenced offsets (A470 C4 form): per compartment `Dataset.fit` offset on the host, untimed pair
offset = difference of the two; timed pair offset = difference of the `timed_loadings("zt")` phases. Pairs: the
published primary pairs (both compartments timed coupling >= 0.5). Exclusion host: `anchors.exclusion` then the A472
anchor check (dropped when >= 3 remain).

    python b3_truth.py
Outputs: output/b3_pairs.csv, output/b3_summary.csv.
"""

from __future__ import annotations

import importlib.util
import itertools
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
from clocksync import anchors as A  # noqa: E402

OUT = HERE.parent / "output"


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def exclusion_host(t, wf):
    anc, _, tab = A.exclusion(sorted(t.compartment.unique()))
    chk = A.check(t, anc, wf, n_perm=200, seed=0)
    fail = list(chk.index[chk.fails])
    kept = [a for a in anc if a not in fail] if len(anc) - len(fail) >= 3 else anc
    return kept, tab, fail


def one(name, t, donors, wf, min_donors, rows, summ):
    T = cs.Dataset(t, anchors=None, donors=donors, waveform=wf, min_donors=min_donors).timed_loadings("zt")
    excl, tab, fail = exclusion_host(t, wf)
    hosts = {"free": None, "exclusion": excl}
    est = {}
    for h, anc in hosts.items():
        ds = cs.Dataset(t, anchors=anc, donors=donors, waveform=wf, min_donors=min_donors)
        est[h] = ds.fit(n_boot=0, gate=False).table.offset_h
    rhythmic = T.index[T.coupling >= 0.5]
    for a, b in itertools.combinations(sorted(rhythmic), 2):
        td = float(wrap(T.clock_offset_h[a] - T.clock_offset_h[b]))
        for h in hosts:
            ud = float(wrap(est[h][a] - est[h][b]))
            rows.append(dict(arm=name, host=h, a=a, b=b, timed_h=td, untimed_h=ud, error_h=float(wrap(ud - td))))
    p = pd.DataFrame([r for r in rows if r["arm"] == name])
    for h in hosts:
        g = p[p.host == h]
        summ.append(dict(arm=name, host=h, pairs=len(g), median_abs_error_h=float(g.error_h.abs().median()),
                         slope=float(np.sum(g.untimed_h * g.timed_h) / np.sum(g.timed_h ** 2)),
                         anchors=";".join(excl) if h == "exclusion" else "all",
                         excluded=";".join(tab.index[tab.excluded]) if h == "exclusion" else "",
                         failing_check=";".join(fail) if h == "exclusion" else ""))
    print(name, "done", flush=True)


def main():
    warnings.filterwarnings("ignore")
    from common import data
    OUT.mkdir(exist_ok=True)
    rows, summ = [], []
    A273 = module("a473_a273", EXP / "A273_pairwise_offset_truth/scripts/score_a273.py")
    pb, donors = data.load("colon_chrono")
    donors = donors.set_axis(donors.index.astype(str))
    for arm in A273.ARMS:
        t = A273.arm_table(pb, donors, arm)
        one(f"colon {arm}", t, donors, cs.gtex(), A273.MIN_MICE, rows, summ)
    A279 = module("a473_a279", EXP / "A279_aorta_pairwise_truth/scripts/score_a279.py")
    t, don, need = A279.tables()["aligned"]
    one("aorta aligned", t, don, cs.gtex(), need, rows, summ)
    pd.DataFrame(rows).to_csv(OUT / "b3_pairs.csv", index=False)
    s = pd.DataFrame(summ)
    s.to_csv(OUT / "b3_summary.csv", index=False)
    print(s.drop(columns=["anchors", "excluded"]).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
