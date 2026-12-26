"""A571: can a clock of altered shape, without any delay, pass the clock filter and still read as late as psoriatic lesions?

    python a571.py gate  [--n 200 --jobs 12]   planted clocks of the reference shape: filter chosen, clock strength set
    python a571.py grid  [--n 200 --jobs 12]   planted altered shapes, no delay
    python a571.py real                        the filter on lesions and uninvolved skin, after gate and grid
Sign: positive = lesion later. Clocks are planted on matched non-clock genes of the real biopsy pairs.
"""
import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "A570_lesion_one_clock/scripts"))
import a570 as M  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync._core.arms import arms_test  # noqa: E402
from clocksync._core.controls import CLOCK_GENES, CLOCK_LIKE, RESPONSIVE_GENES  # noqa: E402
from clocksync._core.pattern import likelihood_test  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402

warnings.filterwarnings("ignore")
OUT = HERE.parent / "output"
WF, GENES, PSI, HRS = M.WF, M.GENES, M.PSI, M.HRS
AMP = np.asarray(WF.amp, float)
CORE = M.L.READOUTS["core"]
NR = GENES.index("NR1D1")
LINK = 0.65
SHARES = (.1, .2, .3, .4, .5, .6, .7)
NOT_PERIPHERAL = ("global", "Whole Blood", "Testis", "Pituitary", "Nerve - Tibial")  # and the brain regions
ORGAN_GROUPS = ("Adipose Tissue", "Blood", "Blood Vessel", "Brain", "Breast", "Colon", "Esophagus", "Heart", "Kidney", "Muscle", "Nerve",
                "Salivary Gland", "Skin")  # duplicates of their tissues
CELLS = ([("amplitude", s, 0.) for s in (.25, .5, .75, 1., 1.5)] + [("amplitude+peaks", s, h) for s, h in ((.5, 1.), (.5, 2.), (1., 2.), (1., 4.))]
         + [("tissue", 0., 0.), ("NR1D1", 0., 2.), ("NR1D1", 0., 4.), ("NR1D1", 0., 6.)])


# ---- data --------------------------------------------------------------------------------------------------------
def log_values(x, genes, counts):
    v = x[genes].to_numpy(float)
    return np.log(np.maximum(v, .5) / x.depth.to_numpy(float)[:, None]) if counts else v * np.log(2)


def prepare(which):
    """which: name of a set of series, or the series themselves (name -> case, reference, counts). Per series: clock genes and
    other genes, natural log, sample offset (median of the genes as abundant as the clock genes) removed, centred within
    tissue; others = genes measured in every series."""
    raw, common = {}, None
    exclude = {canonical(g) for g in (*CLOCK_LIKE, *RESPONSIVE_GENES, *CLOCK_GENES, *GENES)}
    for k, (case, ref, counts) in (M.load(which) if isinstance(which, str) else which).items():
        cm = {}
        for c in case.columns:
            if c in ref.columns and c not in M.A.T.META and pd.api.types.is_numeric_dtype(case[c]):
                cm.setdefault(canonical(str(c)), c)
        for c in ("depth", "n_cells", "n_replicates"):
            cm.pop(canonical(c), None)
        names = [g for g in cm if g not in exclude]
        a, b = (log_values(x, [cm[g] for g in names], counts) for x in (case, ref))
        ca, cb = (log_values(x, GENES, counts) for x in (case, ref))
        level = b.mean(0)
        ok = np.isfinite(a).all(0) & np.isfinite(b).all(0) & (a.std(0) > 1e-3) & (b.std(0) > 1e-3)
        inside = ok & (level >= cb.mean(0).min()) & (level <= cb.mean(0).max())
        off = [np.median((x - x.mean(0))[:, inside], 1) for x in (a, b)]
        ok_names = [g for g, o in zip(names, ok) if o]
        frames = [pd.DataFrame((x - x.mean(0))[:, ok] - o[:, None], columns=ok_names) for x, o in zip((a, b), off)]
        clock = [x - x.mean(0) - o[:, None] for x, o in zip((ca, cb), off)]
        rank = pd.Series(level[ok], index=ok_names).rank(pct=True)
        crank = np.array([(level[ok] <= v).mean() for v in cb.mean(0)])
        raw[k] = dict(other=frames, clock=clock, rank=rank, crank=crank)
        common = set(ok_names) if common is None else common & set(ok_names)
    common = sorted(common)
    rank = np.mean([r["rank"].reindex(common) for r in raw.values()], 0)
    crank = np.mean([r["crank"] for r in raw.values()], 0)
    near = np.array([np.argsort(abs(rank - c))[:100] for c in crank])
    return dict(series=list(raw), clock=[r["clock"] for r in raw.values()], near=near,
                other=[[f[common].to_numpy(np.float32) for f in r["other"]] for r in raw.values()])


# ---- readouts ----------------------------------------------------------------------------------------------------
def delays(y):
    d = M.as_frames(y)
    late, link = M.standard(d, WF, WF)
    return dict(d14=late, dcore=M.standard(d, CORE, CORE)[0], link=link)


def filters(y, side, rng, n=199):
    """LR' and the two-arm test of one tissue, series as strata; the sample offset is already removed."""
    t = pd.DataFrame(np.exp(np.concatenate([v[side] for v in y]) + 20), columns=GENES)
    t["depth"], t["stratum"] = np.exp(20.), np.repeat(np.arange(len(y)), [len(v[side]) for v in y])
    lr, arms = likelihood_test(t, WF, n, rng), arms_test(t, WF, np.zeros(len(t)), n, rng)
    return dict(LR=lr["LR"], p_LR=lr["p"], T=arms["T"], p_rival=arms["p_rival"], p_clock=arms["p_clock"], arms=arms["arms"])


# ---- planted clocks ----------------------------------------------------------------------------------------------
def tissue_shapes():
    from clocksync.waveform import GTEX_NPZ
    keys = [v["key"] for v in json.loads(str(np.load(GTEX_NPZ, allow_pickle=False)["index"])).values()]
    return [cs.gtex(k).subset(GENES) for k in keys if k not in NOT_PERIPHERAL + ORGAN_GROUPS and not k.startswith("Brain")]


def base_shape(name):
    if name == "reference":
        return AMP, PSI
    w = cs.gtex("Skin - Sun Exposed (Lower leg)").subset(GENES)
    return np.asarray(w.amp, float), np.asarray(w.psi, float)


def no_common_shift(a, psi, a0, psi0):
    """Rotate the shape (a, psi) so that it has no overall delay against (a0, psi0)."""
    return psi - np.angle(np.sum(a * a0 * np.exp(1j * (psi - psi0))))


def altered(cell, base, tissues, rng):
    kind, s, h = cell
    a, psi = base
    if kind == "NR1D1":
        p = psi.copy()
        p[NR] += h / HRS
        return a, p
    if kind == "tissue":
        w = tissues[rng.integers(len(tissues))]
        return np.asarray(w.amp, float), no_common_shift(np.asarray(w.amp, float), np.asarray(w.psi, float), a, psi)
    b = a * np.exp(rng.normal(0, s, len(a)))
    return b, (no_common_shift(b, psi + rng.normal(0, h / HRS, len(a)), a, psi) if h else psi)


def plant(P, shapes, share, delay, rng, hours=(8, 18)):
    """[(lesion, uninvolved)] per series: a clock of the given shapes on matched non-clock genes of the same biopsies. Each gene
    keeps the variance of the clock gene it stands for; `share`: clock part of the total variance."""
    pick = []
    for row in P["near"]:
        pick.append(rng.choice([i for i in row if i not in pick]))
    grid = np.linspace(*hours, 200) / HRS
    out = []
    for clock, other in zip(P["clock"], P["other"]):
        n = len(clock[0])
        t, r = rng.uniform(*hours, n) / HRS, np.exp(rng.normal(0, .15, n))
        pair = []
        for side, (a, psi) in enumerate(shapes):
            total = clock[side].var(0)
            w = (a * np.cos(grid[:, None] - psi)).var(0)
            lam = np.sqrt(share * total.sum() / w.sum())
            noise = np.maximum(total - lam ** 2 * w, .2 * total)
            e = other[side][:, pick].astype(float)
            pair.append(lam * r[:, None] * a * np.cos(t[:, None] - psi - (delay / HRS if side == 0 else 0))
                        + e / e.std(0) * np.sqrt(noise))
        out.append(tuple(pair))
    return out


def one(P, tissues, cell, base, share, delay, seed, read_filter=True, hours=(8, 18)):
    rng = np.random.default_rng(seed)
    b = base_shape(base)
    les = b if cell is None else altered(cell, b, tissues, rng)
    y = plant(P, (les, b), share, delay, rng, hours)
    row = delays(y)
    if read_filter:
        for side, tag in enumerate(("L", "N")):
            row |= {f"{k}_{tag}": v for k, v in filters(y, side, rng).items()}
    return row


def passes(x, strict):
    ok = np.ones(len(x), bool)
    for t in "LN":
        ok &= ((x[f"p_LR_{t}"] < .05) & (x[f"p_rival_{t}"] < .05)).to_numpy()
        if strict:
            ok &= (x[f"p_clock_{t}"] >= .05).to_numpy()
    return ok


def run(P, jobs, n, *a, **kw):
    seed = kw.pop("seed")
    return pd.DataFrame(Parallel(jobs, max_nbytes="1M")(delayed(one)(P, *a, seed=[571, *seed, i], **kw) for i in range(n)))


def gate(n, jobs, out):
    P, T, S, setup = prepare("psoriasis"), tissue_shapes(), [], {}
    for j, base in enumerate(("reference", "skin")):
        links = {s: run(P, jobs, 24, T, None, base, s, 1.5, seed=[0, j], read_filter=False).link.mean() for s in SHARES}
        share = min(links, key=lambda s: abs(links[s] - LINK))
        print(base, "link per share", {k: round(float(v), 2) for k, v in links.items()}, "used", share, flush=True)
        setup[base] = dict(share=share)
        for m, delay in enumerate((0., 1., 1.5)):
            x = run(P, jobs, n, T, None, base, share, delay, seed=[1, j, m])
            S.append(dict(base=base, delay=delay, d14=x.d14.median(), dcore=x.dcore.median(), link=x.link.mean(),
                          p_LR=(x.p_LR_L < .05).mean(), strict=passes(x, True).mean(), loose=passes(x, False).mean()))
            print({k: round(v, 3) if isinstance(v, float) else v for k, v in S[-1].items()}, flush=True)
    S = pd.DataFrame(S)
    z = S[S.delay == 0].set_index("base")
    chosen = "strict" if z.strict.min() >= .8 else "loose" if z.loose.min() >= .8 else "none"
    for b in setup:
        setup[b]["filter"] = chosen
        setup[b]["ok"] = bool(setup[b]["filter"] != "none" and abs(z.d14[b]) <= .25 and abs(z.dcore[b]) <= .25)
    S.to_csv(out / "gate.csv", index=False)
    (out / "setup.json").write_text(json.dumps(setup, indent=1))
    print(setup)


def grid(n, jobs, out):
    P, T, setup = prepare("psoriasis"), tissue_shapes(), json.loads((out / "setup.json").read_text())
    obs = delays(P["clock"])
    print("observed", obs, "tissues", len(T), flush=True)
    R = []
    for j, base in enumerate(setup):
        for m, cell in enumerate(CELLS):
            x = run(P, jobs, n, T, cell, base, setup[base]["share"], 0., seed=[2, j, m])
            x["base"], x["kind"], x["amp_sd"], x["peak_h"] = base, *cell
            x["pass_"], x["pass_strict"], x["pass_LR"] = passes(x, setup[base]["filter"] == "strict"), passes(x, True), (x.p_LR_L < .05) & (x.p_LR_N < .05)
            R.append(x)
            q = x[x.pass_]
            print(base, cell, "pass", round(x.pass_.mean(), 3), "late as observed and pass: 14", round((x.pass_ & (x.d14 >= obs["d14"])).mean(), 3),
                  "core", round((x.pass_ & (x.dcore >= obs["dcore"])).mean(), 3), "q95", *(np.round(q[c].quantile(.95), 2) for c in ("d14", "dcore")), flush=True)
            pd.concat(R).to_csv(out / "grid.csv", index=False)
    R = pd.concat(R)
    S = []
    for key, x in R.groupby(["base", "kind", "amp_sd", "peak_h"], sort=False):
        q = x[x.pass_]
        row = dict(zip(("base", "kind", "amp_sd", "peak_h"), key), n=len(x), passed=x.pass_.mean(), passed_LR=x.pass_LR.mean(), passed_strict=x.pass_strict.mean())
        for c in ("d14", "dcore"):
            row |= {f"{c}_median": x[c].median(), f"{c}_q95_pass": q[c].quantile(.95) if len(q) >= 20 else np.nan,
                    f"{c}_late_and_pass": (x.pass_ & (x[c] >= obs[c])).mean(), f"{c}_late_and_LR": (x.pass_LR & (x[c] >= obs[c])).mean()}
        S.append(row)
    pd.DataFrame(S).to_csv(out / "grid_summary.csv", index=False)
    pd.Series(obs).to_csv(out / "observed.csv")


def real(out):
    rows = []
    for which in ("psoriasis", "heldout", "atopic_dermatitis"):
        P = prepare(which)
        for side, name in enumerate(("lesion", "uninvolved")):
            rows.append(dict(set=which, tissue=name, n=sum(len(v[0]) for v in P["clock"]),
                             **filters(P["clock"], side, np.random.default_rng([571, 3, side]), 999)))
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(out / "real.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["gate", "grid", "real"])
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    limit_threads(1)
    a.out.mkdir(parents=True, exist_ok=True)
    real(a.out) if a.stage == "real" else dict(gate=gate, grid=grid)[a.stage](a.n, a.jobs, a.out)
