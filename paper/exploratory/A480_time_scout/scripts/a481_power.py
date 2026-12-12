"""A481 power note (BLIND; before registration): power of the A402b statistic for the planned A481 designs, with shares
permuted before a rhythm is added (no association read).

Designs: IBDverse T share (strata = condition; all 358 and healthy 242); IBDverse glucocorticoid program (Gaussian,
healthy and all); TAURUS B / plasma and T shares (a) all endoscopies, permutation within patient after patient
centring, (b) one endoscopy per patient (first timepoint). Errors: R1 and R1 x 1.38 (TAURUS endoscopy ratio, A480 R2).

    python a481_power.py            -> output/a481_power.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import scout as S  # noqa: E402

INFL = 1.657 / 1.197  # A480 R2 / R1 (TAURUS)


def perms_blocks(blocks, rng, n):
    blocks = np.asarray(blocks)
    P = np.tile(np.arange(len(blocks)), (n, 1))
    for b in np.unique(blocks):
        i = np.flatnonzero(blocks == b)
        for r in range(n):
            P[r, i] = rng.permutation(i)
    return P


def run(y, z, strat, err_h, amps, rng, tag, rows, unit, blocks=None):
    """`strat` centres y; permutations are within `blocks` (default: strat)."""
    blocks = strat if blocks is None else blocks
    P = perms_blocks(blocks, rng, S.N_PERM)
    for lab, a in amps:
        for ref, e in (("R1", err_h), ("R1 x 1.38", err_h * INFL)):
            p = S.power(y, z, strat, e / S.HOURS, a, np.random.default_rng([481, sum(map(ord, tag + ref)), int(lab * 1000)]), P)
            rows.append(dict(design=tag, unit=unit, size=lab, error=ref, error_h=e, units=len(z), power=p))
    S.log(tag, "done")


def main():
    wf = S.cs.gtex()
    R1 = pd.read_csv(S.OUT / "r1.csv").set_index("cohort").phase_sd_h
    folds = [(f, np.log2(f) / 2) for f in S.FOLDS]
    sds = [(a, a) for a in S.SD_AMPS]
    rows = []
    # IBDverse
    co = S.load(*S.COHORTS["ibdverse_ileum"], wf)
    zf = S.host_z(co["pb"], co["anchors"], wf, co["genes"])
    co["z"] = pd.Series(S.centred(zf.to_numpy(), co["stratum"].reindex(zf.index)), index=zf.index)
    sh = S.shares(co).reindex(co["z"].index).dropna()
    d = co["donors"].copy()
    d.index = d.index.astype(str)
    cond = d.ibd_crohn_inflamed.fillna("uninflamed").map({"control": "healthy", "case": "inflamed"}).fillna("uninflamed")
    cond = cond.reindex(sh.index)
    z = co["z"].reindex(sh.index).to_numpy()
    rng = np.random.default_rng(4810)
    run(sh["ileum:T"].to_numpy(), z, cond.to_numpy(), R1["ibdverse_ileum"], folds, rng, "ibdverse T (condition strata)", rows, "fold")
    h = (cond == "healthy").to_numpy()
    run(sh["ileum:T"].to_numpy()[h], z[h], np.zeros(h.sum()), R1["ibdverse_ileum"], folds, rng, "ibdverse T (healthy)", rows, "fold")
    run(rng.normal(size=h.sum()), z[h], np.zeros(h.sum()), R1["ibdverse_ileum"], sds, rng, "ibdverse GC program (healthy)", rows, "sd")
    run(rng.normal(size=len(z)), z, cond.to_numpy(), R1["ibdverse_ileum"], sds, rng, "ibdverse GC program (condition strata)", rows, "sd")
    # TAURUS: endoscopy units
    co = S.load(*S.COHORTS["taurus"], wf)
    zf = S.host_z(co["pb"], co["anchors"], wf, co["genes"])
    co["z"] = pd.Series(S.centred(zf.to_numpy(), co["stratum"].reindex(zf.index)), index=zf.index)
    sh = S.shares(co).reindex(co["z"].index).dropna()
    st = co["stratum"].reindex(sh.index)
    d = co["donors"].copy()
    d.index = d.index.astype(str)
    e = (d.patient.astype(str) + "@" + d.timepoint.astype(str)).reindex(sh.index)
    she = sh.apply(lambda v: pd.Series(S.centred(v.to_numpy(), st), index=v.index)).groupby(e).mean()
    ze = co["z"].reindex(e.index).groupby(e).mean().reindex(she.index)
    pat = pd.Series(she.index.str.split("@").str[0], index=she.index)
    tp = pd.Series(she.index.str.split("@").str[1], index=she.index)
    for col in ("gut:B_plasma", "gut:T"):
        # (a) within-patient: centre y and z within patient, permute within patient (patients with >= 2 endoscopies)
        multi = pat.map(pat.value_counts()) >= 2
        y = she[col][multi]
        zc = ze[multi]
        zc = zc - zc.groupby(pat[multi]).transform("mean")
        run(y.to_numpy(), zc.to_numpy(), pat[multi].to_numpy(), R1["taurus"], folds, rng, f"taurus {col} (within patient)", rows, "fold")
        # (b) one endoscopy per patient (first timepoint)
        first = tp.groupby(pat).transform(lambda s: s == sorted(s)[0])
        run(she[col][first].to_numpy(), ze[first].to_numpy(), np.zeros(int(first.sum())), R1["taurus"], folds, rng,
            f"taurus {col} (one endoscopy per patient)", rows, "fold")
    T = pd.DataFrame(rows)
    T.to_csv(S.OUT / "a481_power.csv", index=False)
    pd.set_option("display.width", 250)
    print(T.pivot_table(index=["design", "units"], columns=["error", "size"], values="power").round(2).to_string())


if __name__ == "__main__":
    main()
