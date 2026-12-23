"""Phase rings drawn in Figure 7 (public tumour atlases, patients as samples; illustration of A513 / A524, no statistic).

data/fig7_rings.csv: for cancer cells (purified, A423) and fibroblasts of each cancer, the clock genes against
- own:     the phase read from the other 13 genes of the same cells;
- patient: the phase of the same patient's stroma without the cells drawn (cancer cells: fibroblasts, endothelium and mural
           cells; fibroblasts: endothelium and mural cells), all 14 genes.
States are centred within cohort x chemistry. Both rings of a pair use the patients who have a stromal phase.

    python fig7_data.py
"""
import warnings

import numpy as np
import pandas as pd

import loaders as L
import rings
from _common import DATA
from clocksync.config import limit_threads
from clocksync.waveform import HOURS, gtex

WF = gtex()
GENES = list(WF.genes)
X = np.column_stack([np.asarray(WF.amp) * np.cos(WF.psi), np.asarray(WF.amp) * np.sin(WF.psi)])
CANCER, STROMA = "tumour:epi_high", ("tumour:fibroblast", "tumour:endothelial", "tumour:mural")


def states(t):
    y = rings.centre(rings.log_fractions(t, GENES), t.stratum.to_numpy())
    b = np.linalg.lstsq(X, y.T, rcond=None)[0]
    return pd.Series(b[0] + 1j * b[1], index=t.donor.to_numpy())


def patient_phase(t, target):
    """Phase [h] per patient: mean state of the other stromal compartments, each scaled to unit spread."""
    parts = []
    for k in STROMA:
        q = t[t.compartment == k]
        if k == target or len(q) < 8:
            continue
        z = states(q)
        parts.append(z / np.sqrt(np.mean(np.abs(z) ** 2)))
    d = pd.concat(parts, axis=1)
    return pd.Series(np.angle(d.mean(axis=1, skipna=True)) * HOURS, index=d.index)


def main():
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = []
    for cancer in ("ESCA", "PAAD", "LUAD", "COAD", "BRCA", "OV", "STAD", "CESC", "lung_mixed", "THCA"):
        try:
            t = L.cc_fibroblast_tables(cancer)
        except Exception as e:  # noqa: BLE001
            print(cancer, "no table", e)
            continue
        for cells, key in (("cancer cells", CANCER), ("fibroblasts", STROMA[0])):
            q = t[t.compartment == key]
            ph = patient_phase(t, key).reindex(q.donor.to_numpy())
            keep = ph.notna().to_numpy()
            q, ph = q[keep], ph[keep]
            if len(q) < 15:
                continue
            y = rings.log_fractions(q, GENES)
            for clock, phase in (("own", None), ("patient", ph.to_numpy())):
                z, genes, peak = rings.leave_one_out(y, GENES, strata=q.stratum.to_numpy(), n_bins=24, min_n=4, phase=phase, kernel_h=3.0)
                h = (np.arange(24) + 0.5)
                pat = np.cos(2 * np.pi * (h[None, :] - peak[:, None]) / 24)
                score = np.nanmean([np.corrcoef(a[np.isfinite(a)], b[np.isfinite(a)])[0, 1] * np.nanstd(a) for a, b in zip(z, pat)])
                print(f"{cancer:10s} {cells:12s} {clock:8s} n {len(q):3d}  agreement with the clock pattern {score:+.2f}", flush=True)
                out += [dict(cancer=cancer, cells=cells, clock=clock, gene=g, peak_h=p, bin_h=b + 0.5, z=z[i, b], n=len(q)) for i, (g, p) in enumerate(zip(genes, peak)) for b in range(24)]
    pd.DataFrame(out).to_csv(DATA / "fig7_rings.csv", index=False)


if __name__ == "__main__":
    main()
