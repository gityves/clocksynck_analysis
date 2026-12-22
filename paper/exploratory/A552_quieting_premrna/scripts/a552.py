"""A552 (registered 2026-12-22): is the quieting of the body's clocks in COPD and in intensive care there in the pre-mRNA?

The rhythm that a donor's organs share is read twice in the same samples, from spliced and from unspliced reads of the same clock genes
(A548 counts, A549 designs and model). a: change of its log variance between cases and controls; D = a(pre-mRNA) - a(mRNA), paired: both
kinds of RNA on the same donor bootstraps and label permutations.
  --stage subjects  write the donors whose samples `A548 count_clock.py run --subjects` still has to count (private data folder)
  --stage power     nuisance with every group difference at 0; what the designs decide, on simulated pairs
  --stage score     H552.1-2 and the descriptive readouts (run once, after the power note is committed)
Outputs (`../output/`): design.csv, power.csv, decidable.csv | tests.csv, estimates.csv. Aggregates only.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A552_quieting_premrna/scripts/a552.py --stage power
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
for folder in (PAPER, PAPER / "exploratory" / "A549_quieting_fingerprint" / "scripts", PAPER / "exploratory" / "A548_volume_premrna" / "scripts"):
    sys.path.insert(0, str(folder))
import a548  # noqa: E402
import a549 as A  # noqa: E402
import clocksync as cs  # noqa: E402
from common import clock_strength as C  # noqa: E402

OUT = HERE.parents[1] / "output"
LOSS = {"copd": -0.45, "icu_living_brain": -0.66}  # change of the shared rhythm in mature mRNA (A549)
KINDS = ("spl", "unspl")
SEED, N_PERM, N_BOOT, N_SIM = 552, 500, 500, 100
T0 = time.time()


def say(*a):
    print(f"[{time.time() - T0:6.0f} s]", *a, flush=True)


def read_counts() -> dict:
    counts, samples = pd.read_parquet(a548.COUNTS / "clock_counts.parquet"), pd.read_parquet(a548.COUNTS / "samples.parquet")
    genes = pd.read_csv(PAPER / "exploratory/A548_volume_premrna/output/decidable.csv", index_col=0).loc["genes"].iloc[0].split(";")
    depth = dict(spl=samples.auc_exonic, unspl=samples.auc_all - samples.auc_exonic)
    return {kind: counts[kind][genes].round().assign(donor=samples.subject.astype(str), compartment=samples.tissue.astype(str),
                                                     depth=depth[kind] / samples.read_len) for kind in KINDS}


def states(name, tables, drop=()):
    """The two kinds of clock states of a design on the same donors: ({kind: States}, permutation blocks)."""
    tissues, x, blocks = A.covariates(name)
    wf = cs.gtex().subset([g for g in tables["spl"].columns if g in cs.gtex().genes and g not in drop])
    counted = pd.MultiIndex.from_frame(tables["spl"][["donor", "compartment"]])
    out = {}
    for kind, table in tables.items():
        rows = table[table.donor.isin(x.index) & table.compartment.isin(tissues)].reset_index(drop=True)
        ds = cs.Dataset(rows[["donor", "compartment", "depth", *wf.genes]], anchors=sorted(set(rows.compartment)), waveform=wf)
        out[kind] = C.States.from_dataset(ds, x, organs=sorted(set(rows.compartment))).with_gene_noise(ds, x.case)
    assert np.array_equal(out["spl"].seen, out["unspl"].seen) and counted.is_unique
    d = out["spl"]
    return out, blocks.set_axis(blocks.index.astype(str)).reindex(d.donors).to_numpy()


def change(pair, name, start, case=None, weights=None) -> np.ndarray:
    """Draws x (a in mRNA, a in pre-mRNA)."""
    apart = name in A.APART
    return np.column_stack([A.changes(pair[kind], apart, start[kind], case, weights)[:, 0] for kind in KINDS])


# ---- power -------------------------------------------------------------------------------------------------------------
def own_correlation(pair) -> float:
    """How much of an organ's own deviation the two kinds of RNA share: |correlation| of what a common fit of the shared rhythm leaves
    (group labels not used)."""
    r = []
    z = {kind: pair[kind].beta @ [1, 1j] for kind in KINDS}
    seen = pair["spl"].seen
    for k in range(seen.shape[1]):
        others = [j for j in range(seen.shape[1]) if j != k]
        host = np.array([np.mean(z["spl"][i, [j for j in others if seen[i, j]]]) if seen[i, others].any() else np.nan for i in range(len(seen))])
        ok = seen[:, k] & np.isfinite(host)
        h = host[ok] - host[ok].mean()
        left = [v - np.vdot(h, v) / np.vdot(h, h) * h for v in (z[kind][ok, k] - z[kind][ok, k].mean() for kind in KINDS)]
        r.append(abs(np.vdot(*left)) / np.sqrt(np.vdot(left[0], left[0]).real * np.vdot(left[1], left[1]).real))
    return float(np.median(r))


def simulate_pair(pair, params, rho, rng, radius_sd=0.3) -> dict:
    """Both kinds of states from one set of donor phases; an organ's own deviations correlate with `rho` between them."""
    n, K = pair["spl"].seen.shape
    phase, radius = rng.uniform(0, 2 * np.pi, n), np.exp(rng.normal(0, radius_sd, n) - radius_sd ** 2) * np.sqrt(2)
    turn, own = np.column_stack([np.cos(phase), np.sin(phase)]) * radius[:, None], rng.normal(size=(n, K, 2))
    out = {}
    for kind in KINDS:
        d, q = pair[kind], params[kind]
        chol = np.array([[np.exp(q["L"][0]), 0.0], [q["L"][1], np.exp(q["L"][2])]])
        f = turn @ chol.T * np.exp(d.x @ q["a"] / 2)[:, None]
        G = q["G"]
        shared = np.stack([f[:, :1] * G[:, 0] - f[:, 1:] * G[:, 1], f[:, :1] * G[:, 1] + f[:, 1:] * G[:, 0]], -1)
        noise = np.linalg.cholesky(np.stack([np.stack([d.cov[..., 0], d.cov[..., 1]], -1), np.stack([d.cov[..., 1], d.cov[..., 2]], -1)], -2) + 1e-12 * np.eye(2))
        deviation = own if kind == "spl" else rho * own + np.sqrt(1 - rho ** 2) * rng.normal(size=(n, K, 2))
        beta = q["m"] + np.einsum("kcp,dp->dkc", q["D"], d.x) + shared + deviation * np.exp((q["log_psi"] + (d.x @ q["g"])[:, None]) / 2)[..., None] \
            + np.einsum("dkab,dkb->dka", noise, rng.normal(size=(n, K, 2)))
        out[kind] = C.replace(d, beta=np.where(d.seen[..., None], beta, 0.0))
    return out


def power():
    tables, rows, design = read_counts(), [], []
    for name, loss in LOSS.items():
        pair, _ = states(name, tables)
        d = pair["spl"]
        case, rho = d.x[:, 0] == 1, own_correlation(pair)
        nuisance = {kind: C.estimate(pair[kind], fixed=("a", "g")) for kind in KINDS}
        start = {kind: [C.estimate(pair[kind].with_x(d.x[:, 1:]), fixed=("a", "g"))] * 2 if name in A.APART else nuisance[kind] for kind in KINDS}
        design.append(dict(design=name, cases=int(case.sum()), controls=int((~case).sum()), organs=len(d.organs), samples=int(d.seen.sum()), own_correlation=rho))
        say(design[-1])
        for truth, in_pre in dict(both=loss, mrna_only=0.0).items():
            params = {}
            for kind in KINDS:
                q = {k: v[0].copy() for k, v in nuisance[kind].params.items()}
                q["a"][0], q["g"][0], q["D"][:, :, 0] = loss if kind == "spl" else in_pre, 0.0, 0.0
                params[kind] = q
            x = np.concatenate([change(simulate_pair(pair, params, rho, np.random.default_rng([SEED, 1, r])), name, start) for r in range(N_SIM)])
            D = x[:, 1] - x[:, 0]
            sd = D.std(ddof=1)
            rows.append(dict(design=name, truth=truth, a_mrna=x[:, 0].mean(), a_mrna_sd=x[:, 0].std(ddof=1), a_pre=x[:, 1].mean(), a_pre_sd=x[:, 1].std(ddof=1), D=D.mean(), D_sd=sd,
                             at_transcription=np.mean(D + 1.645 * sd < -loss / 2), after=np.mean(D - 1.645 * sd > -loss / 2)))
            say({k: round(v, 3) if isinstance(v, float) else v for k, v in rows[-1].items()})
    P = pd.DataFrame(rows).set_index(["design", "truth"])
    P.to_csv(OUT / "power.csv")
    pd.DataFrame(design).to_csv(OUT / "design.csv", index=False)
    print(P.round(3).to_string())
    D = {f"H552.{i}": bool(P.at_transcription[name, "both"] >= .8 and P.at_transcription[name, "mrna_only"] <= .07) for i, name in enumerate(LOSS, 1)}
    pd.Series(D).to_csv(OUT / "decidable.csv")
    say("decidable:", D)


# ---- score -------------------------------------------------------------------------------------------------------------
def read(name, tables, drop=(), n_perm=N_PERM, n_boot=N_BOOT) -> dict:
    pair, blocks = states(name, tables, drop)
    d = pair["spl"]
    case = d.x[:, 0] == 1
    start = {kind: A.start_of(pair[kind], name in A.APART) for kind in KINDS}
    est = change(pair, name, start)[0]
    rng = np.random.default_rng([SEED, 2])
    null = np.concatenate([change(pair, name, start, case=A.permuted(d, blocks, s.stop - s.start, rng)[:, :, 0]) for s in A.batches(n_perm)])
    W = C.bootstrap_weights(len(d.donors), n_boot, np.random.default_rng([SEED, 3]), case)
    boot = np.concatenate([change(pair, name, start, case=np.broadcast_to(d.x[None, :, 0], W[s].shape), weights=W[s]) for s in A.batches(n_boot)])
    out = dict(design=name, genes="core loop" if drop else "12 genes", cases=int(case.sum()), controls=int((~case).sum()), samples=int(d.seen.sum()))
    for key, fn in dict(a_mrna=lambda x: x[:, 0], a_pre=lambda x: x[:, 1], D=lambda x: x[:, 1] - x[:, 0]).items():
        value, sd = float(fn(est[None])[0]), max(fn(boot).std(ddof=1), fn(null).std(ddof=1))
        out |= {key: value, f"{key}_lo": value - 1.645 * sd, f"{key}_hi": value + 1.645 * sd}
        if key != "D":
            out[f"p_{key}"] = float((1 + np.sum(fn(null) <= value)) / (1 + len(null)))
    say({k: round(v, 3) if isinstance(v, float) else v for k, v in out.items()})
    return out


def score():
    tables = read_counts()
    rows = [read(name, tables) for name in LOSS] + [read(name, tables, tuple(A.TRIO), 200, 200) for name in LOSS]
    E = pd.DataFrame(rows)
    E.to_csv(OUT / "estimates.csv", index=False)
    V = []
    for i, (name, loss) in enumerate(LOSS.items(), 1):
        r = E.iloc[i - 1]
        V.append(dict(test=f"H552.{i}", design=name, passes=bool(r.D_hi < -loss / 2),
                      reading="at or before transcription" if r.D_hi < -loss / 2 else "after transcription" if r.D_lo > -loss / 2 else "undecided"))
    pd.DataFrame(V).to_csv(OUT / "tests.csv", index=False)
    print(E.round(3).T.to_string())
    print(pd.DataFrame(V).to_string(index=False))


def subjects():
    donors = sorted({d for name in LOSS for d in A.covariates(name)[1].query("case == 1").index})
    (a548.COUNTS / "subjects_a552.txt").write_text("\n".join(donors) + "\n")
    say(len(donors), "donors written")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["subjects", "power", "score"], required=True)
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    torch.set_num_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    dict(subjects=subjects, power=power, score=score)[a.stage]()
