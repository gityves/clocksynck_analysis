"""Post hoc on A553, whose control failed: do separate gene weights for the two kinds of RNA, or a single gene, hide the lead?

Prints the slope and the lead (95 % intervals) with the gene weights of the pre-mRNA for both kinds, then without each gene, and the
acrophase of every gene in both kinds.

    /home/maxine/miniconda3/envs/sccc/bin/python paper/exploratory/A553_mouse_volume_premrna/scripts/posthoc_lead.py
"""
import numpy as np
import pandas as pd

import a553
from a553 import HOURS, KINDS, gene_weights, projector

counts, depth, samples, waveform = a553.load()
design = a553.Design(samples)


def read(genes, same_weights) -> dict:
    subset, at = waveform.subset(genes), [waveform.genes.index(g) for g in genes]
    states = {}
    for k in KINDS:
        weights = gene_weights(counts["unspl" if same_weights else k][:, at])
        y = np.log(np.maximum(counts[k][:, at], .5) / depth[k][:, None])
        states[k] = (y @ projector(subset, weights).T @ [1, 1j]).reshape(design.ct.shape)
    z, fits = {k: design.rhythm(b) for k, b in states.items()}, {k: design.fitted(b) for k, b in states.items()}
    rng, draws = np.random.default_rng([a553.SEED, 2]), []
    for _ in range(1000):
        pick = rng.integers(0, 8, design.ct.shape)
        drawn = {k: design.rhythm(fit + np.take_along_axis(own, pick, 1)) for k, (fit, own) in fits.items()}
        draws.append((a553.slope(drawn), a553.lead(drawn)))
    lo, hi = np.quantile(draws, [.025, .975], axis=0)
    return dict(s_T=a553.slope(z), s_T_lo=lo[0], s_T_hi=hi[0], lead_h=a553.lead(z), lead_lo=lo[1], lead_hi=hi[1])


genes = list(waveform.genes)
rows = {"own weights (registered)": read(genes, False), "same weights": read(genes, True)}
rows |= {f"same weights, without {g}": read([h for h in genes if h != g], True) for g in genes}
table = pd.DataFrame(rows).T
table.to_csv(a553.OUT / "posthoc_lead.csv")
print(table.round(2).to_string())

rows = []
for j, gene in enumerate(genes):
    z = {}
    for k in KINDS:
        y = np.log(np.maximum(counts[k], .5) / depth[k][:, None])
        z[k] = 2 * design.rhythm((y - y.mean(1, keepdims=True))[:, j].reshape(design.ct.shape)).mean(-1)
    rows.append(dict(gene=gene, amplitude_mrna=np.abs(z["spl"]).mean(), amplitude_premrna=np.abs(z["unspl"]).mean(),
                     lead_h=np.angle(np.sum(z["unspl"] * np.conj(z["spl"]))) * HOURS))
table = pd.DataFrame(rows)
table.to_csv(a553.OUT / "posthoc_genes.csv", index=False)
print(table.round(2).to_string(index=False))
