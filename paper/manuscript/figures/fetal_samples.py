"""Loaders of the per-sample clock-gene tables of the fetal / developmental analyses, adjusted exactly as scored.

`unit(name)` returns (y, obs): y = samples x 14 clock genes (DataFrame, log fractions after the scored covariate
adjustment, gene-centred within `obs.block`), obs = sheet (donor, cohort, age, block). Feed `y.to_numpy()`,
`list(y.columns)` and `strata=obs.block` to `rings.leave_one_out`. Public fetal / postnatal data: per-sample points
may be drawn. NEVER use for GTEx (controlled access).

    from fetal_samples import unit, UNITS
Units: see UNITS (name -> (script, test name)). Heavy imports happen on first call. One CPU thread.
"""
import importlib.util
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from clocksync.config import limit_threads

limit_threads(1)
PAPER = Path(__file__).resolve().parents[2]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
from common import development as dev  # noqa: E402
import clocksync as cs  # noqa: E402

WF = cs.gtex()
GENES = list(WF.genes)

# name -> (amendment folder, script, readout)
UNITS = {
    "adrenal_all": ("A242_fetal_adrenal_replication", "score_a242", "all"),       # 46 fetuses, 7 labs, quadratic age
    "adrenal_late": ("A242_fetal_adrenal_replication", "score_a242", "late"),     # >= 12 wpc
    "adrenal_early": ("A242_fetal_adrenal_replication", "score_a242", "early"),   # < 12 wpc
    "adrenal_schroder": ("A242_fetal_adrenal_replication", "score_a242", "schroder"),  # other laboratory, 13
    "adrenal_blind": ("A328_fetal_running_loop", "score_a328a", "dv:all"),        # del Valle, 32 blind
    "adrenal_blind_core": ("A328_fetal_running_loop", "score_a328a", "dv:core"),  # 11-gene core loop
    "cortex": ("A244_fetal_adrenal_classes", "score_a244", "cortex"),             # single-cell pseudobulks, 34
    "medulla": ("A244_fetal_adrenal_classes", "score_a244", "medulla"),           # 30
    "lung": ("A243_fetal_organs_pooled", "score_a243", "lung:all"),
    "liver": ("A243_fetal_organs_pooled", "score_a243", "liver:all"),
    "heart": ("A243_fetal_organs_pooled", "score_a243", "heart:all"),
    "kidney": ("A243_fetal_organs_pooled", "score_a243", "kidney:all"),
    "brain_prenatal": ("A239_fetal_brain", "score_a239", "brain_mean:prenatal"),     # Kang arrays, 20
    "brain_postnatal": ("A239_fetal_brain", "score_a239", "brain_mean:postnatal"),   # 32
    "brain_infant_child": ("A239_fetal_brain", "score_a239", "brain_mean:infant+child"),
    "brain_adult": ("A239_fetal_brain", "score_a239", "brain_mean:adult"),
    "forebrain_prenatal": ("A237_fetal_organs", "score_a237", "forebrain:4-20wpc"),  # Cardoso-Moreira
    "forebrain_postnatal": ("A237_fetal_organs", "score_a237", "forebrain:postnatal"),
    "hindbrain_postnatal": ("A237_fetal_organs", "score_a237", "hindbrain:postnatal"),
    "heart_postnatal": ("A237_fetal_organs", "score_a237", "heart:postnatal"),    # postnatal controls
    "kidney_postnatal": ("A237_fetal_organs", "score_a237", "kidney:postnatal"),
    "liver_postnatal": ("A237_fetal_organs", "score_a237", "liver:postnatal"),
}


@lru_cache(None)
def _module(folder, script):
    path = EXP / folder / "scripts" / f"{script}.py"
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(script, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


@lru_cache(None)
def _loaded(folder, script):
    m = _module(folder, script)
    counts, obs = m.load()
    return m, counts, obs


def unit(name: str, genes=None):
    """(y, obs) of a unit: scored rows, scored covariates removed gene by gene (`common.development.adjust`),
    log fractions centred within the cohort block. `genes`: subset (e.g. the 11-gene core loop; default the
    waveform's 14, or the scored waveform of the script)."""
    folder, script, test = UNITS[name]
    m, counts, obs = _loaded(folder, script)
    if script == "score_a328a":
        rows, cov = m.rows(obs, test), m.cov
    else:
        l1, _ = m.tests(obs)
        rows, cov = l1[test][0], l1[test][1]
    wf = m.WAVEFORMS[test] if script == "score_a328a" else getattr(m, "WF", WF)
    genes = list(genes or wf.genes)
    sub = obs[rows]
    tab, _ = dev.adjust(dev.table(counts, sub, genes), genes, cov)
    y = pd.DataFrame(dev._y(tab, wf.drop([g for g in wf.genes if g not in genes]) if len(genes) < len(wf.genes) else wf),
                     columns=genes)
    block = sub["block"] if "block" in sub else sub["cohort"] if "cohort" in sub else pd.Series("all", index=sub.index)
    out = sub.reset_index(drop=True).assign(block=block.to_numpy())
    return y, out


if __name__ == "__main__":
    import rings
    for k in UNITS:
        try:
            y, o = unit(k)
            prof, order, peak = rings.leave_one_out(y.to_numpy(), list(y.columns), strata=o.block, n_bins=6, min_n=3)
            print(f"{k:22s} samples {len(y):3d} genes {y.shape[1]:2d} blocks {o.block.nunique():2d} "
                  f"ring spread {np.nanstd(prof):.2f}", flush=True)
        except Exception as e:  # noqa: BLE001
            print(k, "FAILED", type(e).__name__, e, flush=True)
