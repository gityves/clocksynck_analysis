"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03: "if you think brain death reading could be affected by it you can test
it"). Could a shared non-rotating in-plane component, larger in brain-dead organ donors, produce the A317 rearrangement
(D_rho 0.621) without any change in the clock order?

A317 inputs (A109 `Tissues(200, seed 0)` states, 12 body tissues, groups fast / ventilated post-mortem / organ donors).
Per group: models A (C_ab = Z_a S_f Z_b^T) and B (+ common S_g) on pair cross-covariances (`common_factor_gtex.fit`);
arrangement = pair phases arg(z_a conj z_b); Fisher-Lee rho against the fast-death arrangement, raw (A317 estimator)
and under each model. Organ donors: 20 draws of the post-mortem n (A317 seed). Pair-phase noise from 200 donor
bootstraps. Simulation: the fast-death model-A arrangement plus a common component of the size fitted in organ donors,
own noise at the organ donors' level: raw rho, and model-B recovery.

    braindeath_common.py    -> output/braindeath_{groups,sim}.csv (aggregates only)
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(EXP / "A317_braindeath_confirm" / "scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import common_factor_gtex as CF  # noqa: E402
import score_a317 as A  # noqa: E402
from score_a317 import B, H, ST, gtex  # noqa: E402

OUT = HERE.parent / "output"


def pairs_2x2(Z, M, idx, mask_pairs):
    """Centred states of a donor group; 2 x 2 cross-covariances of the masked tissue pairs (as `CF.pair_covariances`)."""
    m = M[idx].astype(bool)
    Zg = Z[idx]
    mu = np.array([Zg[m[:, j], j].mean() if m[:, j].any() else 0 for j in range(Z.shape[1])])
    out = []
    for (a, b), keep in zip(H.PAIRS, mask_pairs):
        if not keep:
            continue
        s = m[:, a] & m[:, b]
        x, y = Zg[s, a] - mu[a], Zg[s, b] - mu[b]
        X, Y = np.column_stack([x.real, x.imag]), np.column_stack([y.real, y.imag])
        out.append((a, b, int(s.sum()), X.T @ Y / s.sum()))
    return out


def arrangement(z, mask_pairs):
    return np.array([np.angle(z[a] * np.conj(z[b])) for (a, b), keep in zip(H.PAIRS, mask_pairs) if keep])


def fl(x, y):
    return float(ST.fisher_lee(x, y))


def fit_group(Z, M, idx, mask, rng):
    pr = pairs_2x2(Z, M, idx, mask)
    ref = int(np.argmax(M[idx].sum(0)))
    out = {}
    for model in ("A", "B"):
        f = CF.fit([str(j) for j in range(Z.shape[1])], pr, ref, model, rng, n_start=4)
        out[model] = f
    return out, pr


def main():
    from clocksync.config import limit_threads

    limit_threads(4)
    T = H.Tissues(200, 0)
    T.build_states(np.random.default_rng(1), 0, real=True)
    ph = gtex.phenotypes(B.PH_COLS).reindex(T.donors)
    coh = ph.COHORT.to_numpy()
    fast, h0 = T.group_donors("fast"), T.group_donors("vent")
    od, pm = h0[coh[h0] == B.OPO], h0[coh[h0] == B.PM]
    rng0 = np.random.default_rng(A.SEED)
    od_draws = [rng0.choice(od, len(pm), replace=False) for _ in range(A.N_DRAWS)]
    Z, M = A.raw(T, "clock", 0, T.R)
    mask = B.pair_mask(M, fast, pm, *od_draws[:1]) & B.pair_mask(M, od)
    rng = np.random.default_rng(4633)
    raw_fast = B.phase(Z, M, fast, mask)
    fits = {g: fit_group(Z, M, idx, mask, rng) for g, idx in (("fast", fast), ("post-mortem", pm))}
    arr = {g: {m: arrangement(f[m]["z"], mask) for m in ("A", "B")} for g, (f, _) in fits.items()}
    rows = []
    for g, idx_list in (("post-mortem", [pm]), ("organ donors", od_draws)):
        for j, idx in enumerate(idx_list):
            f, pr = fits[g] if g == "post-mortem" else fit_group(Z, M, idx, mask, rng)
            clock = np.mean([np.abs(f["A"]["z"][a] * np.conj(f["A"]["z"][b])) * np.trace(f["A"]["Sf"]) / 2 for a, b, *_ in pr])
            rows.append(dict(group=g, draw=j, rho_raw=fl(raw_fast, B.phase(Z, M, idx, mask)),
                             rho_A=fl(arr["fast"]["A"], arrangement(f["A"]["z"], mask)),
                             rho_B=fl(arr["fast"]["B"], arrangement(f["B"]["z"], mask)),
                             tr_Sg=float(np.trace(f["B"]["Sg"])), clock_cross=float(clock),
                             Sg_axis=float(np.angle(complex(*np.linalg.eigh(f["B"]["Sg"])[1][:, -1]))),
                             common_share=float(np.trace(f["B"]["Sg"]) / 2 / (clock + np.trace(f["B"]["Sg"]) / 2)),
                             r2_A=f["A"]["r2"], r2_B=f["B"]["r2"]))
            print(rows[-1], flush=True)
    ff = fits["fast"][0]
    rows.append(dict(group="fast", draw=0, rho_raw=1.0, rho_A=1.0, rho_B=1.0, tr_Sg=float(np.trace(ff["B"]["Sg"])),
                     r2_A=ff["A"]["r2"], r2_B=ff["B"]["r2"]))
    G = pd.DataFrame(rows)
    G.to_csv(OUT / "braindeath_groups.csv", index=False)
    print(G.groupby("group")[["rho_raw", "rho_A", "rho_B", "tr_Sg", "common_share"]].median().round(3).to_string())

    # simulation: fast arrangement + a common component of the organ-donor size, organ-donor design (79 donors)
    od_g = G[G.group == "organ donors"]
    sg_med = float(od_g.tr_Sg.median())
    z0, Sf0 = ff["A"]["z"], ff["A"]["Sf"]
    ax = float(np.angle(np.mean(np.exp(2j * od_g.Sg_axis))) / 2)  # median axis (axial mean) of the organ-donor line
    u = np.array([np.cos(ax), np.sin(ax)])
    pres = M[od_draws[0]].astype(bool)
    resid = {}
    for j in range(Z.shape[1]):  # own noise per tissue: total variance minus the fast clock part (organ donors)
        x = Z[od, j][M[od, j] > 0]
        resid[j] = max(np.var(x) - np.abs(z0[j]) ** 2 * np.trace(Sf0), 0.05 * np.var(x))
    sims = []
    for s in range(40):
        r = np.random.default_rng([4634, s])
        n = len(pm)
        for line in (0.0, sg_med):
            F = r.multivariate_normal([0, 0], Sf0, n) @ [1, 1j]
            g = r.normal(0, np.sqrt(line), n)
            Zs = np.zeros((n, Z.shape[1]), complex)
            for j in range(Z.shape[1]):
                Zs[:, j] = z0[j] * F + g * (u[0] + 1j * u[1]) + (r.normal(0, np.sqrt(resid[j] / 2), (n, 2)) @ [1, 1j])
            Ms = pres[r.integers(0, len(pres), n)].astype(float)
            idx = np.arange(n)
            raw = B.phase(Zs, Ms, idx, mask)
            f, _ = fit_group(Zs, Ms, idx, mask, r)
            sims.append(dict(sim=s, line=line, rho_raw=fl(raw_fast, raw), rho_B=fl(arr["fast"]["B"], arrangement(f["B"]["z"], mask)),
                             tr_Sg=float(np.trace(f["B"]["Sg"]))))
        print("sim", s, flush=True)
    S = pd.DataFrame(sims)
    S.to_csv(OUT / "braindeath_sim.csv", index=False)
    print(S.groupby("line")[["rho_raw", "rho_B", "tr_Sg"]].quantile([0.05, 0.5, 0.95]).round(3).to_string())


if __name__ == "__main__":
    main()
