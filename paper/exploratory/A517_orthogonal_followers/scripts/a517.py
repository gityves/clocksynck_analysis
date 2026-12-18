"""A517: do clock-output genes on the projection's imprecise axis (healthy phase near 2.8 / 14.8 h) follow the cancer
cells' clock state with their own healthy phase? Registered in docs/registered_experiments.md (A517).

Inputs: A498 per-gene pooled follower estimates (`score_pc3` primary, `score_pc1` sensitivity) and the A488 programme of
clock outputs (rhythmic in >= 3 GTEx tissues, phase-concordant, clock-like and responsive genes excluded), whose circular
mean GTEx acrophase is the healthy phase.

    python a517.py power    # null SD and MDE of A_O (no agreement on a real set is computed)  -> output/power.csv
    python a517.py score    # A_O, A_P with sign-flip p (pc3, pc1)                              -> output/tests.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"  # A517b: output/broad
EXP = HERE.parents[1]
sys.path.insert(0, str(EXP / "A488_cancer_outputs/scripts"))
import a488  # noqa: E402

A498 = EXP / "A498_follower_genes/output"
CENTRES = {"O": (2.8, 14.8), "P": (8.8, 20.8)}
HALF_W, N_NULL, SEED, MDE_K = 1.5, 10_000, 517, 2.49
A_REF, PRECISION = 0.248, 1 / 3.8  # A498 pc3 top-200 agreement; orthogonal / precise precision ratio (A498 E2)


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


SET = "programme"  # A517: the A488 programme; A517b ("broad"): every A100 gene rhythmic in >= 1 GTEx tissue


def genes(run: str) -> pd.DataFrame:
    """Genes with a pooled follower estimate in `run`, their healthy phase and window (O, P or none): the A488
    programme (A517) or every A100 rhythmic gene (A517b, `--set broad`)."""
    prog = a488.programme() if SET == "programme" else pd.read_csv(a488.A100)[["gene"]].drop_duplicates()
    t = pd.read_csv(a488.A100)
    z = t.assign(e=np.exp(1j * t.acro_h.to_numpy() * np.pi / 12)).groupby("gene").e.mean()
    healthy = pd.Series((np.angle(z.to_numpy()) * 12 / np.pi) % 24, index=z.index)
    g = pd.read_csv(A498 / run / "genes_pooled.csv.gz")
    g = g[~g.clock_gene & g.gene.isin(set(prog.gene))].copy()
    g["healthy_h"] = g.gene.map(healthy)
    win = np.full(len(g), "", dtype=object)
    for k, cs in CENTRES.items():
        d = np.min([np.abs(wrap(g.healthy_h - c)) for c in cs], axis=0)
        win[d <= HALF_W] = k
    g["window"] = win
    return g[g.window != ""].reset_index(drop=True)


def agreement(acro, healthy, w):
    return float(np.sum(w * np.cos((acro - healthy) * np.pi / 12)) / np.sum(w))


def flips(n, rng):
    return rng.integers(0, 2, (N_NULL, n)) * 12.0


def power():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for run in ("score_pc3", "score_pc1"):
        g = genes(run)
        for k in ("O", "P"):
            s = g[g.window == k]
            rng = np.random.default_rng([SEED, len(s)])
            F = flips(len(s), rng)
            null = np.array([agreement(s.acro_h.to_numpy(), s.healthy_h.to_numpy() + f, s.R_abs.to_numpy()) for f in F])
            sd = float(null.std(ddof=1))
            rows.append(dict(run=run, window=k, genes=len(s), null_sd=sd, mde=MDE_K * sd, a_optimistic=A_REF,
                             a_pessimistic=A_REF * PRECISION, decidable=MDE_K * sd <= A_REF,
                             powered_pessimistic=MDE_K * sd <= A_REF * PRECISION))
    p = pd.DataFrame(rows)
    p.to_csv(OUT / "power.csv", index=False)
    print(p.to_string(index=False))


def score():
    if not (OUT / "power.csv").exists():
        raise SystemExit("power note first")
    rows = []
    for run in ("score_pc3", "score_pc1"):
        g = genes(run)
        g.to_csv(OUT / f"genes_{run}.csv", index=False)
        for k in ("O", "P"):
            s = g[g.window == k]
            a, h, w = s.acro_h.to_numpy(), s.healthy_h.to_numpy(), s.R_abs.to_numpy()
            obs = agreement(a, h, w)
            F = flips(len(s), np.random.default_rng([SEED, len(s)]))
            null = np.array([agreement(a, h + f, w) for f in F])
            rows.append(dict(run=run, window=k, genes=len(s), A=obs, null_sd=float(null.std(ddof=1)),
                             p=float((1 + np.sum(null >= obs)) / (1 + N_NULL)),
                             A_unweighted=agreement(a, h, np.ones_like(w)),
                             near_2p8_or_8p8=int(np.sum(np.min([np.abs(wrap(h - c)) for c in CENTRES[k][:1]], axis=0) <= HALF_W))))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "tests.csv", index=False)
    print(t.to_string(index=False))


def split():
    """Post hoc (E): agreement and circular mean follower phase per half-window (each centre separately)."""
    rows = []
    for run in ("score_pc3", "score_pc1"):
        g = pd.read_csv(OUT / f"genes_{run}.csv")
        for k, cs in CENTRES.items():
            for c in cs:
                t = g[(g.window == k) & (np.abs(wrap(g.healthy_h - c)) <= HALF_W)]
                e = np.exp(1j * t.acro_h.to_numpy() * np.pi / 12)
                rows.append(dict(run=run, window=k, centre_h=c, genes=len(t),
                                 A=agreement(t.acro_h.to_numpy(), t.healthy_h.to_numpy(), t.R_abs.to_numpy()),
                                 follower_mean_h=float((np.angle(e.mean()) * 12 / np.pi) % 24), R=float(abs(e.mean()))))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "split_by_centre.csv", index=False)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    if "--set" in sys.argv and sys.argv[sys.argv.index("--set") + 1] == "broad":
        SET, OUT = "broad", OUT / "broad"
    {"power": power, "score": score, "split": split}[sys.argv[1]]()
