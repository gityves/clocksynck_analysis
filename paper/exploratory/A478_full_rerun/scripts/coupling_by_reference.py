"""Descriptive: why does the absolute coupling of the knockout mice (Manella 2021, ad libitum) depend on the reference clock?
Couplings with the human and the mouse reference: both genotypes with one baseline, with one baseline per genotype, and each alone;
with the size of the genotype's shift of the mean state, and the liver without Bmal1 (the deleted gene).
Output: ../output_mouse_human_reference/coupling_by_reference.csv
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

O = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(O.parents[1]))
import clocksync as cs  # noqa: E402
from clocksync.paired import projector, states  # noqa: E402
from clocksync.waveform import mouse  # noqa: E402
from common import data  # noqa: E402

warnings.simplefilter("ignore")
pb, donors = data.load("manella2021")
donors = donors[donors.feeding == "AL"]
pb = pb[pb.donor.isin(donors.index)].drop(columns="stratum")
rows = []
for ref, w in (("human", cs.gtex()), ("mouse", mouse())):
    w = w.drop([g for g in w.genes if g not in pb or pb[g].isna().any()])
    for genes, wave in (("all", w), ("without Bmal1", w.drop(["ARNTL"]))):
        for design, ids, strata in (("one baseline", donors.index, None), ("baseline per genotype", donors.index, donors.genotype.astype(str)),
                                    ("controls only", donors.index[donors.genotype == "AlbCre"], None),
                                    ("knockouts only", donors.index[donors.genotype == "BLKO"], None)):
            x = pb[pb.donor.isin(ids)]
            ds = cs.Dataset(x, anchors=["Liver", "Lung", "WAT"], donors=donors.loc[ids], strata=strata, waveform=wave)
            f = ds.fit(n_boot=0, gate=False)
            for k, r in f.table.iterrows():
                z = x[x.compartment == k]
                s = states(z, projector(z, wave), wave, z.depth.to_numpy(float))[0]
                g = donors.genotype[z.donor].to_numpy()
                m = [s[g == a] for a in ("AlbCre", "BLKO") if (g == a).any()]
                shift = np.sum((m[1].mean(0) - m[0].mean(0)) ** 2) / 4 if len(m) == 2 else np.nan
                rows.append(dict(reference=ref, genes=genes, design=design, compartment=k, coupling=r.coupling, z2V=r.z2 * r.V, own=2 * r.psi,
                                 mean_shift_share=shift / (shift + np.mean([a.var(0, ddof=1).sum() for a in m])) if len(m) == 2 else np.nan))
T = pd.DataFrame(rows)
T.to_csv(O / "output_mouse_human_reference/coupling_by_reference.csv", index=False)
P = T.pivot(index=["genes", "design", "compartment"], columns="reference", values=["coupling", "z2V", "own", "mean_shift_share"])
print(P.round(2).to_string())
