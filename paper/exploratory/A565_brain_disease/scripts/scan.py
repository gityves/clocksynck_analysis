"""A565: compass on the brain case-control contrasts (public atlases, tables as built). Every run is the same call;
nothing is tuned per contrast.

    python scan.py power <contrast ...> [--jobs 1]        # power note, label permutations only: output/power/
    python scan.py score <contrast ...> [--jobs 4]        # the registered run: output/<contrast>/
    python scan.py score <contrast ...> --anchors neuron  # sensitivity: output/<contrast>_neuron/
"""

from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
PAPER = HERE.parents[2]
sys.path.insert(0, str(PAPER))

import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import data  # noqa: E402

GENOME = {"mssm": "psychad_mssm_genome", "hbcc": "psychad_hbcc_genome", "radc": "psychad_radc_genome"}
# contrast -> (table, donor column)
CONTRASTS = {
    **{f"{d}_mssm": ("psychad_mssm_genome", f"{d}_mssm")
       for d in ("AD", "SCZ", "DLBD", "DLBpure", "PD", "VaD", "age")},
    **{f"{d}_hbcc": ("psychad_hbcc_genome", f"{d}_hbcc") for d in ("SCZ", "BD", "ASCVD", "age")},
    **{f"{d}_radc": ("psychad_radc_genome", f"{d}_radc") for d in ("AD", "DM")},
    "AD_seaad_dlpfc": ("seaad_dlpfc", "AD_seaad_dlpfc"), "ADNC_seaad_dlpfc": ("seaad_dlpfc", "ADNC_seaad_dlpfc"),
    "AD_seaad_mtg": ("seaad_mtg", "AD_seaad_mtg"), "ADNC_seaad_mtg": ("seaad_mtg", "ADNC_seaad_mtg"),
    "PD_regions": ("parkinson", "pd"),
}
NEURON = ("brain:excitatory", "brain:inhibitory_MGE", "brain:inhibitory_CGE", "brain:inhibitory_other")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def run(name, power, jobs, anchors):
    table, col = CONTRASTS[name]
    pb, donors = data.load(table)
    d = donors[donors[col].isin(("control", "case"))]
    pb = pb[pb.donor.isin(d.index)].reset_index(drop=True)
    d = d.loc[sorted(pb.donor.unique())]
    kw = dict(donors=d, groups=col, levels=("control", "case"), tissue="brain", sampling="around the clock",
              covariates=["age", "sex"])
    if not table.endswith("_genome"):
        kw["gene_sets"] = False
    if anchors == "neuron":
        kw["anchors"] = list(NEURON)
    out = OUT / "power" / name if power else OUT / (name + ("_neuron" if anchors == "neuron" else ""))
    log(f"{name}: {'power' if power else 'score'}, arms {d[col].value_counts().to_dict()}, anchors {anchors}")
    res = cs.compass(pb, mode="paper", seed=0, n_jobs=jobs, out_dir=out, power_only=power, **kw)
    res.to_dir(out)
    log(f"{name}: done")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("power", "score"))
    ap.add_argument("contrasts", nargs="+")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--anchors", default="auto", choices=("auto", "neuron"))
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore", category=UserWarning, message=".*rule stamp.*")
    failed = []
    for n in a.contrasts:
        try:
            run(n, a.what == "power", a.jobs, a.anchors)
        except Exception as e:  # one contrast that cannot run does not stop the others
            log(f"{n}: FAILED {type(e).__name__}: {e}")
            failed.append(n)
    if failed:
        raise SystemExit(f"failed: {failed}")


if __name__ == "__main__":
    main()
