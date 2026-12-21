"""A551 (registered 2026-12-22): do the glucocorticoid and inflammatory states of ventilated donors predict their immediate loss of rhythm?

Slopes of the log shared variance on the two person states are estimated in fast deaths alone and carried to the ventilated donors:
P = log mean exp(b . s) over the cases minus the same over the reference. O is the group term of the pooled model without the states.
Designs, covariates, organs and gene-noise model as A549.
  --stage overlap  share of the cases inside the 1-99 % range of the reference on both states; slopes in the reference
  --stage score    H551.1-2 and the descriptive readouts (run once)
Outputs (`../output/a551/`): overlap.csv, slopes.csv | tests.csv, estimates.csv. Aggregates only.

    RUN_CAP_GB=20 paper/common/run.sh paper/exploratory/A549_quieting_fingerprint/scripts/a551.py --stage overlap
"""
import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(PAPER / "exploratory" / "A361_A363_volume_mechanism" / "scripts"))
import a549 as A  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync._core.controls import GC_TARGETS  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import clock_strength as C, gtex  # noqa: E402

OUT = HERE.parents[1] / "output" / "a551"
STATES = ["glucocorticoid", "inflammatory"]
SEED, N_BOOT, BATCH = 551, 500, 50
say = A.say


def gene_sets(columns):
    """The A359 glucocorticoid targets (without clock outputs) and the A363 inflammatory set."""
    from vm_common import inflammatory_genes
    clock = {canonical(g) for g in cs.gtex().genes}
    gc = [g for g in dict.fromkeys(GC_TARGETS) if g in columns and g not in ("NFIL3", "BHLHE40") and canonical(g) not in clock]
    return dict(zip(STATES, (gc, inflammatory_genes(columns))))


def person_states(tissues, hardy, reference):
    """Donor x state: mean over the donor's tissues of the mean gene z score (log CPM; mean and SD of the `reference` donors in that
    tissue), in units of the SD between the reference donors."""
    import anndata as ad
    a = ad.read_h5ad(gtex.LABELLED, backed="r")
    names = list(dict.fromkeys(map(str, a.var_names)))
    a.file.close()
    sets = gene_sets(names)
    genes = sorted({g for v in sets.values() for g in v})
    pb, _ = gtex.load(tissues=tissues, hardy=hardy, genes=genes, depth="library_size", require_tod=False)
    y = np.log2((pb[genes] + 0.5).div(pb.depth, axis=0) * 1e6)
    ref = pb.donor.isin(reference)
    mean, sd = (y[ref].groupby(pb.compartment[ref]).agg(f).reindex(pb.compartment).to_numpy() for f in ("mean", "std"))
    z = pd.DataFrame((y.to_numpy() - mean) / np.where(sd > 0, sd, np.nan), columns=genes)
    s = pd.DataFrame({k: z[v].mean(axis=1) for k, v in sets.items()}).groupby(pb.donor.to_numpy()).mean()
    r = s[s.index.isin(reference)]
    return (s - r.mean()) / r.std(ddof=1), {k: len(v) for k, v in sets.items()}


def design(name):
    """(states of the clock with x = case, covariates; person states aligned with its donors; set sizes)."""
    d, _ = A.states(name)
    case = d.x[:, 0] == 1
    tissues, hardy = (A.SOLID, (0, 1, 2)) if name.startswith("icu") else (A.SOLID + A.MORE, (1, 2))
    s, sizes = person_states(tissues, hardy, set(d.donors[~case]))
    return d, s.reindex(d.donors).to_numpy(float), case, sizes


def with_states(d, s, columns=(0, 1), case=True):
    """`d` with x = (case,) chosen states, remaining covariates."""
    first = [d.x[:, :1]] if case else []
    return d.with_x(np.column_stack(first + [s[:, list(columns)], d.x[:, 1:]]))


def overlap():
    rows, slopes = [], []
    for name in ("icu", "icu_living_brain", "copd"):
        d, s, case, sizes = design(name)
        lo, hi = np.quantile(s[~case], [.01, .99], axis=0)
        inside = ((s[case] >= lo) & (s[case] <= hi))
        rows.append(dict(design=name, cases=int(case.sum()), reference=int((~case).sum()), inside_both=inside.all(1).mean(),
                         **{f"inside_{k}": inside[:, j].mean() for j, k in enumerate(STATES)},
                         **{f"case_mean_{k}": s[case, j].mean() for j, k in enumerate(STATES)},
                         **{f"case_sd_{k}": s[case, j].std(ddof=1) for j, k in enumerate(STATES)},
                         correlation_reference=np.corrcoef(s[~case].T)[0, 1], **{f"genes_{k}": v for k, v in sizes.items()}))
        say(rows[-1])
        if name == "icu_living_brain":
            continue  # the same reference as icu
        ref = with_states(d, s, case=False).take(~case)
        keep = np.ptp(ref.x, axis=0) > 0  # the cohort covariate is constant in the reference
        ref = ref.with_x(ref.x[:, keep])
        f = C.estimate(ref)
        w = C.bootstrap_weights(len(ref.donors), 200, np.random.default_rng([SEED, 1]))
        b = np.concatenate([C.estimate(ref, weights=w[i:i + BATCH], start=f).a[:, :2] for i in range(0, 200, BATCH)])
        slopes += [dict(design=name, state=k, slope=f.a[0, j], lo=np.quantile(b[:, j], .05), hi=np.quantile(b[:, j], .95)) for j, k in enumerate(STATES)]
        say(slopes[-2:])
    pd.DataFrame(rows).to_csv(OUT / "overlap.csv", index=False)
    pd.DataFrame(slopes).to_csv(OUT / "slopes.csv", index=False)


def predicted(slopes, s, case, w):
    """Predicted log change of the shared variance per draw: log mean exp(b . s) over the cases minus over the reference."""
    v = np.exp(np.clip(np.einsum("bj,dj->bd", slopes, s), -20, 20))
    return np.log((w * case * v).sum(1) / (w * case).sum(1)) - np.log((w * ~case * v).sum(1) / (w * ~case).sum(1))


def read(name, columns=(0, 1), n_boot=N_BOOT):
    d, s, case, _ = design(name)
    say(name, "states ready")
    j = list(columns)
    ref_x = with_states(d, s, columns, case=False)
    keep = np.ptp(ref_x.x[~case], axis=0) > 0
    ref = ref_x.with_x(ref_x.x[:, keep]).take(~case)
    pooled = with_states(d, s, columns)
    f_ref, f_plain, f_pooled = C.estimate(ref), C.estimate(d), C.estimate(pooled)
    w = np.concatenate([np.ones((1, len(case))), C.bootstrap_weights(len(case), n_boot, np.random.default_rng([SEED, 2]), case)])
    out = []
    for i in range(0, len(w), BATCH):
        q = w[i:i + BATCH]
        slopes = C.estimate(ref, weights=q[:, ~case], start=f_ref).a[:, :len(j)]
        plain, adjusted = C.estimate(d, weights=q, start=f_plain).a[:, 0], C.estimate(pooled, weights=q, start=f_pooled).a[:, 0]
        out.append(np.column_stack([predicted(slopes, s[:, j], case, q), plain, adjusted]))
    x = np.concatenate(out)
    cols = dict(predicted=x[:, 0], observed=x[:, 1], residual=x[:, 2], share=x[:, 0] / x[:, 1])
    r = dict(design=name, states="+".join(STATES[k] for k in j))
    for k, v in cols.items():
        r |= {k: v[0], f"{k}_lo": np.quantile(v[1:], .05), f"{k}_hi": np.quantile(v[1:], .95)}
    say({k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()})
    return r


def slopes_within_cases(name):
    d, s, case, _ = design(name)
    q = with_states(d, s, case=False).take(case)
    q = q.with_x(q.x[:, np.ptp(q.x, axis=0) > 0])
    f = C.estimate(q)
    w = C.bootstrap_weights(len(q.donors), 200, np.random.default_rng([SEED, 3]))
    b = np.concatenate([C.estimate(q, weights=w[i:i + BATCH], start=f).a[:, :2] for i in range(0, 200, BATCH)])
    return [dict(design=f"{name}, cases only", state=k, slope=f.a[0, j], lo=np.quantile(b[:, j], .05), hi=np.quantile(b[:, j], .95))
            for j, k in enumerate(STATES)]


def score():
    main = read("icu")
    rows = [main, read("icu", (0,), 200), read("icu", (1,), 200), read("icu_living_brain", n_boot=200), read("copd", n_boot=200)]
    pd.DataFrame(rows).to_csv(OUT / "estimates.csv", index=False)
    pd.DataFrame(slopes_within_cases("icu")).to_csv(OUT / "slopes_within_cases.csv", index=False)
    inside = float(pd.read_csv(OUT / "overlap.csv").set_index("design").inside_both["icu"])
    verdict = "accounts for most of the loss" if main["share_lo"] > .5 else "does not account for most of the loss" if main["share_hi"] < .5 else "undecided"
    V = [dict(test="gate", passes=inside >= .5, reading=f"{inside:.3f} of the cases inside"), dict(test="H551.1", passes=main["share_lo"] > .5, reading=verdict),
         dict(test="H551.2", passes=bool(main["residual_lo"] <= 0 <= main["residual_hi"] and abs(main["residual"]) <= abs(main["observed"]) / 2), reading="")]
    pd.DataFrame(V).to_csv(OUT / "tests.csv", index=False)
    print(pd.DataFrame(rows).round(3).T.to_string())
    print(pd.DataFrame(V).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--stage", choices=["overlap", "score"], required=True)
    a = ap.parse_args()
    warnings.simplefilter("ignore")
    torch.set_num_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    overlap() if a.stage == "overlap" else score()
