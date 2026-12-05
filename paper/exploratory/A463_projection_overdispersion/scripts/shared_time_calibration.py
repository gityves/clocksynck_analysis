"""Calibration of `clocksync.Dataset.shared_time` (A463c follow-up, 2026-12-05; synthetic only): 60 cohorts per case,
cohort builder and gene sets from clocksync/tests/test_shared_time.py (3 coupled anchors, 80 -> 60 donors, 200
non-clock genes, 40 random 14-gene sets), 200 permutations.
  null_strata       target uncoupled, two strata: false-positive rates
  shared_programme  target uncoupled, a donor programme shared by every gene: must not be called clock-specific
  weak              target coupled weakly (|z| 0.35, psi 0.4): power
Output: output/shared_time_calibration.csv (per case: rates of p_pairing, p_acrophase, p_matched < 0.05 and of the
"beyond gene sets" verdict)."""
import sys, warnings; warnings.simplefilter("ignore")
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "clocksync" / "tests"))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from test_shared_time import _cohort, _sets, ANCHORS
from clocksync import Dataset
from clocksync.simulate import Compartment

def one(case, s):
    if case == "null_strata":
        tab = _cohort(Compartment(z=0.9, psi=0.05, coupled=False), n=60, seed=s)
        tab["stratum"] = np.where(tab.resection.astype(str).str[-1].isin(list("02468")), "A", "B")
        tab.loc[tab.stratum == "B", [c for c in tab.columns if c not in ("resection","compartment","depth","stratum")]] *= 2
    elif case == "shared_programme":
        tab = _cohort(Compartment(z=0.9, psi=0.05, coupled=False), n=60, shared_sd=0.3, noise_shared_sd=0.3, seed=s)
    else:  # weak coupling: power
        tab = _cohort(Compartment(z=0.35, psi=0.4), n=60, seed=s)
    t = Dataset(tab, anchors=ANCHORS).shared_time(n_perm=200, seed=s, gene_sets={"matched": _sets(40, s)}).loc["target"]
    return dict(case=case, seed=s, p_pairing=t.p_pairing, p_acrophase=t.p_acrophase, p_matched=t.p_matched,
                beyond=t.verdict == "shares the host's time beyond gene sets")

rows = Parallel(n_jobs=6)(delayed(one)(c, s) for c in ("null_strata", "shared_programme", "weak") for s in range(60))
d = pd.DataFrame(rows)
s = (d.groupby("case").agg(pairing_lt05=("p_pairing", lambda x: (x < .05).mean()),
      acro_lt05=("p_acrophase", lambda x: (x < .05).mean()), matched_lt05=("p_matched", lambda x: (x < .05).mean()),
      beyond=("beyond", "mean"), n=("seed", "size")))
s.to_csv(HERE.parent / "output" / "shared_time_calibration.csv")
print(s.round(3).to_string())
