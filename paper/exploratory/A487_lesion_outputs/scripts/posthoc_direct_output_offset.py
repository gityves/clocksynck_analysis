"""POST HOC (2026-12-23, after A570): are output genes themselves late in psoriatic lesions, without going through the clock?

D_O = output state, lesion vs the same patient's uninvolved skin (negative = lesion late), with patient bootstraps;
Delta (A487) with the clock read on 14 genes, without NR1D1, and on the core loop.
Both output programmes: A488 pan-tissue targets and the 200 epidermal genes of deviation 2.
"""
import os
os.environ["A487_N_OUT"] = "200"
import numpy as np, pandas as pd
import a487 as A

WF = A.WF14
i = [j for j, g in enumerate(WF.genes) if g != "NR1D1"]
assert len(i) == len(WF.genes) - 1
noN = A.Waveform(tuple(WF.genes[j] for j in i), WF.amp[i], WF.psi[i], name="no_NR1D1")
data, means = A.load()
lfc = A.level_lfc(data)
fits = pd.read_csv(A.OUT / "wu/fits_epidermis.csv")
progs = {"a488": pd.read_csv(A.OUT / "score_a488/programme_O.csv"), "epidermal200": A.programme(fits, lfc, n=200)}
rows = []
for pn, f in progs.items():
    wfO = A.waveform(f[f.kept], pn)
    for ro, wk in (("14", WF), ("no_NR1D1", noN), ("core", A.CORE)):
        S, n = A.states_all(data, wfO, wk)
        def stat(S):
            r = {k: float(v) for k, v in A.summary(S, n).items()}
            r["r_O_LN"] = float(abs(sum(n[k] * A.rel(s["oL"], s["oN"]) for k, s in S.items())) / sum(n.values()))
            r["O_minus_K"] = float(A.wrap(r["D_O"] - r["D_K"]))
            return r
        o = stat(S); rng = np.random.default_rng(4870); B = []
        for _ in range(2000):
            Sb = {}
            for k, s in S.items():
                ix = rng.integers(0, len(s["oL"]), len(s["oL"])); Sb[k] = {a: v[ix] for a, v in s.items()}
            B.append(stat(Sb))
        B = pd.DataFrame(B)
        r = dict(programme=pn, clock=ro, series=len(S), pairs=sum(n.values()))
        for c in o:
            d = B[c] - o[c] if c.startswith("r_") else A.wrap(B[c] - o[c])
            r[c], r[c + "_lo90"], r[c + "_hi90"] = o[c], o[c] + np.quantile(d, .05), o[c] + np.quantile(d, .95)
        rows.append(r)
        print(pn, ro, {c: [round(r[c + s], 2) for s in ("", "_lo90", "_hi90")] for c in o}, flush=True)
out = A.OUT / "posthoc_direct"; out.mkdir(exist_ok=True)
pd.DataFrame(rows).to_csv(out / "offsets.csv", index=False)
