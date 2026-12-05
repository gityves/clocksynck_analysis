"""SOFTWARE CHECK of `clocksync.compass` on two paper claims (2026-12-04, user: "a clear positive claim such as the
psoriasis one and a less clear one, the brain"). The data are put in the paper's format by the paper's own loaders;
the reading is one `cs.compass` call. Not a re-registration: the registered numbers stay those of A54 and A132b; this
asks whether the pipeline reaches the same reading and what it adds (bounds, gene sets, flags).

    psoriasis   A54 (Figure 5): lesional vs non-lesional skin of the same patient and visit, the nine discovery
                series (arrays and RNA-seq mixed, all genes), pooled over series. Paper: r 0.358, offset -1.50 h,
                pseudo-clock q95 0.154 (`figure_5/output/psoriasis/a54_discovery_pooled.csv`).
    heldout     A54 held-out series (paper: r 0.156, swap p 0.107; offset -0.93 h, p 0.004).
    brain_baseline  A317 form (POST HOC software check): the same two Hardy 0 arms, with fast deaths (Hardy 1-2) as the
                baseline organ order; paper: D_rho 0.621 (matched q95 0.092, responsive 0.152).
    brain       A132b (POST HOC): GTEx v10, the 12 A92 body tissues, Hardy 0 donors with a time of death (time not
                read), ventilated post-mortem cases vs brain-dead organ donors (COHORT, controlled: in memory only,
                aggregates out). Paper: order of pair phases vs fast deaths rho 0.678 vs 0.161, difference p 0.008.

    RUN_CAP_GB=30 paper/common/run.sh claims.py <name> [--mode fast] [--jobs 4]
Outputs: ../output/claims/<name>/ (compass `to_dir`; no per-donor table).
"""

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]
sys.path[:0] = [str(PAPER), str(PAPER / "results" / "figure_5" / "scripts" / "psoriasis")]
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parent / "output" / "claims"
BODY = ("Muscle - Skeletal", "Thyroid", "Artery - Tibial", "Heart - Atrial Appendage", "Adipose - Visceral (Omentum)",
        "Esophagus - Mucosa", "Nerve - Tibial", "Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)",
        "Adipose - Subcutaneous", "Lung", "Whole Blood")  # A92 body tissues (figure_3/scripts/gtex_cues/_shared.py)


def psoriasis(which, mode, jobs):
    import _shared as P
    samples, _ = (P.discovery if which == "psoriasis" else P.heldout)(all_genes=True)
    return cs.compass(samples, ["cohort", "unit"], "condition", values="value_type", stratum="cohort",
                      pairs={"lesional": "nonlesional"}, sampling="hospital hours", mode=mode, n_jobs=jobs)


def brain(mode, jobs):
    from common import gtex
    pb, donors = gtex.load(tissues=list(BODY), hardy=(0,), require_tod=True, genes="all")
    donors = gtex.phenotypes(["COHORT"]).reindex(donors.index)  # controlled: in memory only
    return cs.compass(pb, donors=donors, groups="COHORT", levels=("Postmortem", "Organ Donor (OPO)"),
                      sampling="around the clock", mode=mode, n_jobs=jobs)


def brain_baseline(mode, jobs):
    """A317 form: the two Hardy 0 arms, each against the organ order of fast deaths (Hardy 1-2) as baseline."""
    from common import gtex
    pb, donors = gtex.load(tissues=list(BODY), hardy=(0, 1, 2), require_tod=True, genes="all")
    coh = gtex.phenotypes(["COHORT"]).reindex(donors.index).COHORT  # controlled: in memory only
    group = coh.where(donors.hardy == 0, "Fast death").to_frame("group")
    return cs.compass(pb, donors=group, groups="group", levels=("Postmortem", "Organ Donor (OPO)"),
                      baseline="Fast death", sampling="around the clock", mode=mode, n_jobs=jobs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name", choices=["psoriasis", "heldout", "brain", "brain_baseline"])
    ap.add_argument("--mode", default="fast")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    limit_threads()
    warnings.simplefilter("ignore")
    t0 = time.time()
    res = (brain(a.mode, a.jobs) if a.name == "brain" else brain_baseline(a.mode, a.jobs) if a.name == "brain_baseline"
           else psoriasis(a.name, a.mode, a.jobs))
    res.donors = None
    res.to_dir(OUT / a.name)
    print(res.summary())
    print(f"\n{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
