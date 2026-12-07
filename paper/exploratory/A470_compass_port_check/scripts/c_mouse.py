"""A470 C1 (A129: hepatocyte Bmal1 knockout, Manella 2021) and C2 (A111: Xin 2021 day-restricted feeding).

Inputs are the A111 builds (`common.data.load`: clock genes only, so `gene_sets=False`). Usage:
    python c_mouse.py [c1|c2|all] [--jobs 4]
"""

from __future__ import annotations

import argparse

from _inputs import friction, log, run

from clocksync.config import limit_threads
from common import data


def neutral_stratum(pb, ex):
    """The A111 builds carry `stratum` = arm (the group): compass reads it silently as a stratum."""
    friction(ex, "inputs", "missing check", "the pseudobulk's `stratum` column equals the group label; compass uses a "
             "table's stratum column without being asked and does not warn that groups are nested in strata (no "
             "permutation could then swap labels). Set to one stratum by hand")
    return pb.assign(stratum="all")


def c1(jobs):
    pb, donors = data.load("manella2021")
    al = donors[donors.feeding == "AL"]
    pb = pb[pb.donor.isin(al.index)]
    friction("C1", "inputs", "unclear message", "NaN counts (CLOCK absent from the Lung file) stop compass with 'gene counts "
             "must be finite and >= 0 (raw summed counts, not normalised)'; dropping the column then fails with 'gene count "
             "columns missing': compass had no way to read data lacking a clock gene. Fixed in clocksync (A470): "
             "absent or partly measured clock genes are dropped from the waveform and flagged (>= 10 needed)")
    pb = neutral_stratum(pb, "C1")
    log(f"C1: {pb.donor.nunique()} mice, compartments {sorted(pb.compartment.unique())}, stratum {pb.stratum.unique()[:3]}")
    return run("c1_manella_blko", pb, donors=al, groups="genotype", levels=("AlbCre", "BLKO"), anchors=["WAT", "Lung"],
               times="zt", sampling="around the clock", species="mouse", gene_sets=False, n_jobs=jobs)


def c1_free(jobs):
    """Triage step 1 for C1: with two anchors compass reads neither (no leave-one-out host); a free host reads all three
    organs, each on the host of the other two (the liver then enters the companions' host)."""
    pb, donors = data.load("manella2021")
    al = donors[donors.feeding == "AL"]
    pb = pb[pb.donor.isin(al.index)].assign(stratum="all")
    return run("c1_manella_blko_free", pb, donors=al, groups="genotype", levels=("AlbCre", "BLKO"), anchors=None,
               times="zt", sampling="around the clock", species="mouse", gene_sets=False, n_jobs=jobs)


def c2(jobs):
    pb, donors = data.load("xin2021")
    pb = neutral_stratum(pb, "C2")
    log(f"C2: {pb.donor.nunique()} mice, compartments {sorted(pb.compartment.unique())}")
    return run("c2_xin_drf", pb, donors=donors, groups="arm", levels=("NRF", "DRF"), anchors=["heart", "kidney", "VAT"],
               times="zt_fold", sampling="around the clock", species="mouse", gene_sets=False, n_jobs=jobs)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("which", nargs="?", default="all")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    limit_threads(1 if a.jobs > 1 else 4)
    if a.which in ("c1", "all"):
        c1(a.jobs)
    if a.which in ("c1_free", "all"):
        c1_free(a.jobs)
    if a.which in ("c2", "all"):
        c2(a.jobs)
