"""A607 (registered in paper/docs/registered_experiments.md): do the outputs of a cell type go with its own clock or with the clock of the
donor's other cells? Donor x cell type pseudobulks, y_k = a x_k + b h_k, h_k = mean clock state of the donor's other cell types. All cell types
of a donor come from one library, so its quality enters both clocks and does not favour the own one.

    python a607.py inventory             # donors and cell types
    python a607.py power [--jobs 6]      # simulated donors; nuisance moments of the clocks only
    python a607.py score [--jobs 6]
"""
import argparse
import json
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(PAPER / "exploratory/A582_disease_outputs/scripts"), str(PAPER)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import data  # noqa: E402

OUT = HERE.parents[1] / "output"
MIN_CELLS, MIN_DEPTH, MIN_DONORS, MIN_GENES, MIN_CLOCK, MIN_REL = 50, 2e5, 20, 20, 10, .1
SEED, N_SETS, N_BOOT, AXES = 607, 200, 2000, 10
META = ("donor", "compartment", "stratum", "n_cells", "depth")
control = lambda c: (lambda d: d[c].astype(str) == "control")                        # noqa: E731
# atlas -> (table, group, healthy donors)
ATLASES = {
    "brain MSSM": ("psychad_mssm_genome", "brain", lambda d: d.healthy.astype(bool)),
    "brain HBCC": ("psychad_hbcc_genome", "brain", lambda d: d.healthy.astype(bool)),
    "heart": ("heart_dcm_healthy_genome", "body", control("dcm_healthy")),
    "lung": ("lung_natri_genome", "body", control("ild_natri")),
    "ileum": ("ibd_ileum_genome", "body", control("ibd_crohn")),
    "kidney": ("kidney_sc_genome", "body", control("ckd_sc")),
    "liver": ("masld_pooled_genome", "body", lambda d: (d.arm_d2.astype(str) == "control") & ~d.living_donor.astype(bool)),
    "endometrium": ("endometrium_genome", "body", control("endometriosis")),
    "islets": ("islets_genome", "body", control("islets_t2d")),
}
EVERYONE = {"brain MSSM, all donors": ("psychad_mssm_genome", "brain, all donors", None), "brain HBCC, all donors": ("psychad_hbcc_genome", "brain, all donors", None),
            "brain RADC, all donors": ("psychad_radc_genome", "brain, all donors", None)}


def tables(name):
    f, _, healthy = {**ATLASES, **EVERYONE}[name]
    t, d = data.load(f)
    ids = d.index[healthy(d)] if healthy is not None else d.index
    t = t[t.donor.isin(ids) & (t.n_cells >= MIN_CELLS) & (t.depth >= MIN_DEPTH)]
    genes = [c for c in t.columns if c not in META]
    for k, q in t.groupby("compartment"):
        st = q.stratum.astype(str)
        q = q[st.map(st.value_counts()) >= 5].drop_duplicates("donor")
        if len(q) >= MIN_DONORS:
            lab = q.stratum.astype(str).to_numpy()
            if healthy is None:                                                       # diagnosis groups: a difference of their means is not read as a link
                g = q.donor.map(d.disease.astype(str)).to_numpy()
                n = pd.Series(g).value_counts()
                lab = np.array([a if n[a] >= 10 else "other" for a in g])
            sex = d.sex.astype(str).str[0].map({"m": 1.0, "f": 0.0}) if "sex" in d else pd.Series(np.nan, d.index)
            age = pd.to_numeric(d.age, errors="coerce") if "age" in d else pd.Series(np.nan, d.index)
            cov = pd.DataFrame(dict(age=q.donor.map(age).to_numpy(float), sex=q.donor.map(sex).to_numpy(float))).dropna(axis=1, how="all")
            yield k, q[genes].astype(np.float32), q.depth.to_numpy(float), q.donor.astype(str).to_numpy(), lab, cov


def terms(task):
    """States of every cell type of an atlas: clock x, its noise-free square q, outputs y (programme, companions)."""
    name, axes, sets, no_nr1d1 = task
    limit_threads(2)
    warnings.filterwarnings("ignore")
    out = []
    for j, (k, x, depth, donor, lab, cov) in enumerate(tables(name)):
        X = C.Expression.from_counts(x, depth, min_cpm=5)
        X.y.index = np.arange(len(X.y))
        if cov.shape[1]:
            X = X.adjusted(cov)
        genes = set(X.counts.index[X.counts >= 3]) - ({"NR1D1"} if no_nr1d1 else set())
        clock, w = C.restrict(C.CLOCK, genes), C.restrict(C.shared_programme(), X.level.index)
        if len(w.genes) < MIN_GENES or len(clock.genes) < MIN_CLOCK:
            continue
        Y = X.without_axes(min(axes, len(donor) // 8), exclude=w.genes, labels=lab)
        z, q = C._set_terms(Y, clock, lab)
        rel = float(q.mean() / np.mean(np.abs(z) ** 2))
        if rel < MIN_REL:                                                             # no clock read in these cells
            continue
        y = np.array([C._set_terms(Y, v, lab)[0] for v in (w, *C.matched_programmes(X, w, sets, [SEED, j]))]).T
        out.append(dict(atlas=name, cell=k, donor=donor, x=z, q=q, y=y, rel=rel, noise2=C.state_covariance(Y, clock, lab)[1], genes=len(w.genes), clock_genes=len(clock.genes)))
    return with_others(out)


def with_others(R):
    """h: mean clock of the donor's other cell types (weights: reliability), turned by the cell types' mean offset; qh = |h|^2 without the
    genes' noise."""
    keep = []
    for i, r in enumerate(R):
        n = len(r["donor"])
        num, den, noise = np.zeros(n, complex), np.zeros(n), np.zeros(n)
        for j, o in enumerate(R):
            if j != i and r.get("organ", i) != o.get("organ", j):     # A609: tissues of one organ are not each other's "others"
                k = pd.Series(np.arange(len(o["donor"])), index=o["donor"]).reindex(r["donor"]).to_numpy()
                ok = np.isfinite(k)
                m = k[ok].astype(int)
                num[ok] += o["rel"] * o["x"][m]
                den[ok] += o["rel"]
                noise[ok] += o["rel"] ** 2 * (np.abs(o["x"][m]) ** 2 - o["q"][m])
        ok = den > 0
        if ok.sum() < MIN_DONORS:
            continue
        h = num[ok] / den[ok]
        s = {k: r[k][ok] for k in ("donor", "x", "q", "y")}
        turn = np.exp(1j * np.angle(np.mean(s["x"] * np.conj(h))))
        keep.append({k: v for k, v in r.items() if k not in s} | s | dict(h=h * turn, qh=np.abs(h) ** 2 - noise[ok] / den[ok] ** 2, offset_h=float(np.angle(turn) * 24 / (2 * np.pi))))
    return keep


def weights(R, n_boot, rng):
    """Donors of an atlas resampled for all its cell types together: list of (1 + n_boot) x donors, rows sum to 1."""
    W = {}
    for a in {r["atlas"] for r in R}:
        ids = np.unique(np.concatenate([r["donor"] for r in R if r["atlas"] == a]))
        W[a] = pd.DataFrame(np.vstack([np.ones(len(ids)), rng.multinomial(len(ids), np.ones(len(ids)) / len(ids), size=n_boot)]), columns=ids)
    out = []
    for r in R:
        w = W[r["atlas"]][r["donor"]].to_numpy(float)
        out.append(w / w.sum(1, keepdims=True))
    return out


def moments(r, W):
    scale = float(np.mean(np.abs(r["x"]) ** 2))
    cov = lambda a, b: (W @ (a * np.conj(b)) - (W @ a) * np.conj(W @ b)).real / scale                          # noqa: E731
    return dict(S1=(W @ r["q"] - np.abs(W @ r["x"]) ** 2) / scale, S2=(W @ r["qh"] - np.abs(W @ r["h"]) ** 2) / scale, D=cov(r["x"], r["h"]),
                u1=cov(r["y"][:, 0], r["x"]), u2=cov(r["y"][:, 0], r["h"]))


def pooled(R, seed=1, n_boot=N_BOOT, companions=True):
    W = weights(R, n_boot, np.random.default_rng([SEED, seed]))
    n = np.array([len(r["donor"]) for r in R], float)
    M = [moments(r, w) for r, w in zip(R, W)]
    s = {k: sum(v * m[k] for v, m in zip(n, M)) / n.sum() for k in M[0]}
    T = C.two_clocks(**s)
    T["diff"], T["link"] = T["a"] - T["b"], T["a"] + T["b"]
    o = dict(atlases=len({r["atlas"] for r in R}), cell_types=len(R), donors=len({(r["atlas"], d) for r in R for d in r["donor"]}), corr=float(s["D"][0] / np.sqrt(max(s["S1"][0] * s["S2"][0], 1e-12))))
    for k in ("a", "b", "diff", "sign", "link"):
        o |= {k: float(T[k][0]), k + "_lo": float(np.nanquantile(T[k][1:], .025)), k + "_hi": float(np.nanquantile(T[k][1:], .975))}
    v = T["sign"][1:]
    o["p"] = float(min(1, 2 * min((1 + (v <= 0).sum()), (1 + (v >= 0).sum())) / (1 + len(v))))
    if companions:
        S = 0
        for w, r in zip(n, R):
            sc, y = np.mean(np.abs(r["x"]) ** 2), r["y"][:, 1:] - r["y"][:, 1:].mean(0)
            S = S + w * np.array([(np.conj(r["x"]) @ y).real, (np.conj(r["h"]) @ y).real]) / len(y) / sc
        cs = C.two_clocks(s["S1"][0], s["S2"][0], s["D"][0], *(S / n.sum()))
        o |= dict(companion_lo=float(np.quantile(cs["sign"], .025)), companion_hi=float(np.quantile(cs["sign"], .975)),
                  link_companion_q95=float(np.quantile(S[0] / n.sum() + S[1] / n.sum(), .95)), link_moment=float(s["u1"][0] + s["u2"][0]))
        o["readable"] = bool(o["link_moment"] > o["link_companion_q95"])
    return o


def load(names, axes, sets, jobs, no=False):
    with Pool(jobs) as pl:
        return [r for x in pl.map(terms, [(n, axes, sets, no) for n in names], chunksize=1) for r in x]


# ---- stages -------------------------------------------------------------------------------------------------------------------------


def stage_inventory(_):
    rows = []
    for n in {**ATLASES, **EVERYONE}:
        for k, x, depth, donor, lab, cov in tables(n):
            rows.append(dict(atlas=n, cell=k, donors=len(donor), strata=len(set(lab)), covariates=" ".join(cov.columns)))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "inventory.csv", index=False)
    print(T.groupby("atlas").agg(cell_types=("cell", "size"), donors_max=("donors", "max"), donors_min=("donors", "min"), strata=("strata", "max")).to_string())


def simulate(R, a, b, quality, rng):
    """The atlases' own donor x cell type tables with simulated states. Body part and own departure of each clock, gene noise, output variance and
    the part of the outputs' variation that a donor's cell types share are the observed ones. quality: share of the clocks' variance that is a
    factor of the library, in all its cell types and outputs."""
    cn = lambda n: (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)                         # noqa: E731
    out = []
    for at in sorted({r["atlas"] for r in R}):
        Q = [r for r in R if r["atlas"] == at]
        ids = np.unique(np.concatenate([r["donor"] for r in Q]))
        pos = pd.Series(np.arange(len(ids)), index=ids)
        B, L, E = (cn(len(ids)) for _ in range(3))
        new = []
        for r in Q:
            i, v = pos[r["donor"]].to_numpy(), r["nuis"]
            body, own, noise = v["body"], v["own"], v["noise"]
            t = np.sqrt(body * (1 - quality)) * B[i] + np.sqrt(own) * cn(len(i))
            lib = np.sqrt(body * quality) * L[i]
            e = np.sqrt(noise) * cn(len(i))
            x = t + lib + e
            new.append(dict(atlas=at, cell=r["cell"], donor=r["donor"], x=x, q=np.abs(x) ** 2 - noise * rng.chisquare(24, len(i)) / 24, t=t, lib=lib, rel=r["rel"], i=i, v=v, y=np.zeros((len(i), 1))))
        true = with_others([n | dict(x=n["t"], q=np.abs(n["t"]) ** 2) for n in new])
        g = a + b
        for n, h in zip(new, true):
            sig = a * n["t"] + b * h["h"] + g * n["lib"]
            rest = max(n["v"]["Y"] - np.mean(np.abs(sig) ** 2), .1 * n["v"]["Y"])
            n["y"] = (sig + np.sqrt(rest * n["v"]["yshare"]) * E[n["i"]] + np.sqrt(rest * (1 - n["v"]["yshare"])) * cn(len(n["i"])))[:, None]
        out += with_others(new)
    return out


def nuisances(R):
    for r in R:
        S, Sh, D = r["q"].mean(), max(r["qh"].mean(), 1e-9), np.mean(r["x"] * np.conj(r["h"])).real
        body = float(np.clip(D**2 / Sh, 0, max(S, 0)))
        r["nuis"] = dict(body=body, own=float(max(S - body, 0)), noise=float(max(np.mean(np.abs(r["x"]) ** 2) - S, 1e-9)), Y=float(np.mean(np.abs(r["y"][:, 0]) ** 2)))
    for r in R:
        c = []
        for o in R:
            if o is not r and o["atlas"] == r["atlas"]:
                k = pd.Series(np.arange(len(o["donor"])), index=o["donor"]).reindex(r["donor"]).to_numpy()
                ok = np.isfinite(k)
                c.append(np.mean(r["y"][ok, 0] * np.conj(o["y"][k[ok].astype(int), 0])).real / np.sqrt(r["nuis"]["Y"] * o["nuis"]["Y"]))
        r["nuis"]["yshare"] = float(np.clip(np.mean(c), 0, .95))
    return R


def _one(task):
    limit_threads(1)
    R, a, b, quality, seed = task
    T = pooled(simulate(R, a, b, quality, np.random.default_rng([SEED, seed])), seed, 300, False)
    return T["diff"], T["diff_lo"], T["diff_hi"], T["sign_lo"], T["sign_hi"]


def stage_power(a):
    rows, gate = [], {}
    slim = lambda R: [{k: v for k, v in r.items() if k not in ("x", "q", "h", "qh", "y")} for r in R]           # noqa: E731
    allR = nuisances(load(ATLASES, AXES, 1, a.jobs))
    pd.DataFrame([dict(atlas=r["atlas"], cell=r["cell"], donors=len(r["donor"]), rel=r["rel"], genes=r["genes"], clock_genes=r["clock_genes"], offset_h=r["offset_h"], **r["nuis"]) for r in allR]).to_csv(OUT / "power_inputs.csv", index=False)
    with Pool(a.jobs) as pl:
        for grp in ("body", "brain"):
            R = slim([r for r in allR if ATLASES[r["atlas"]][1] == grp])
            for g in (.15, .3):
                for truth, ab in (("all own", (g, 0, 0)), ("all other", (0, g, 0)), ("half and half", (g / 2, g / 2, 0)), ("all own, library 0.3", (g, 0, .3)), ("half and half, library 0.3", (g / 2, g / 2, .3))):
                    Z = np.array(pl.map(_one, [(R, *ab, 1000 * len(rows) + i) for i in range(200)], chunksize=5))
                    t = (ab[0] - ab[1]) / g
                    rows.append(dict(group=grp, link=g, truth=truth, truth_diff=t, median=np.median(Z[:, 0]) / g, sd=np.std(Z[:, 0]) / g, coverage=np.mean((Z[:, 1] <= t * g) & (t * g <= Z[:, 2])), called_own=np.mean(Z[:, 3] > 0), called_other=np.mean(Z[:, 4] < 0)))
                    print(rows[-1], flush=True)
            k = {r["truth"]: r for r in rows if r["group"] == grp and r["link"] == .15}
            q = dict(bias=max(abs(k[t]["median"] - k[t]["truth_diff"]) for t in ("all own", "all other", "half and half")), coverage=min(k[t]["coverage"] for t in ("all own", "all other", "half and half")), power=min(k["all own"]["called_own"], k["all other"]["called_other"]))
            gate[grp] = q | dict(passed=bool(q["bias"] <= .1 and q["coverage"] >= .9 and q["power"] >= .8))
    pd.DataFrame(rows).to_csv(OUT / "power.csv", index=False)
    (OUT / "gate.json").write_text(json.dumps(gate, indent=1, default=float))
    print(pd.DataFrame(rows).round(2).to_string(index=False), json.dumps(gate, indent=1, default=float))


def stage_score(a):
    gate = json.loads((OUT / "gate.json").read_text())
    rows, each = [], []
    for axes, no in ((AXES, False), (0, False), (AXES, True)):
        R = load({**ATLASES, **(EVERYONE if not no else {})}, axes, N_SETS, a.jobs, no)
        grp = lambda r: {**ATLASES, **EVERYONE}[r["atlas"]][1]                         # noqa: E731
        for g in ("body", "brain", "brain, all donors"):
            Q = [r for r in R if grp(r) == g]
            if Q and gate[g.split(",")[0]]["passed"]:
                rows.append(dict(group=g, axes=axes, without_NR1D1=no, **pooled(Q)))
        for at in sorted({r["atlas"] for r in R}):
            Q = [r for r in R if r["atlas"] == at]
            if gate[grp(Q[0]).split(",")[0]]["passed"]:
                each.append(dict(atlas=at, cell="all", axes=axes, without_NR1D1=no, **pooled(Q)))
                each += [dict(atlas=at, cell=r["cell"], axes=axes, without_NR1D1=no, offset_h=r["offset_h"], rel=r["rel"], **pooled([r])) for r in Q]
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "a607.csv", index=False)
    pd.DataFrame(each).to_csv(OUT / "a607_atlases.csv", index=False)
    print(T.round(4).T.to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("inventory", "power", "score"))
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(exist_ok=True)
    globals()["stage_" + a.stage](a)
