"""Scout (2026-12-28, user: "would something based on the untimed biopsies/other sources of single cell data we have estimated the internal phase help ?"): can untimed
single-cell atlases tell whether a stronger clock brings stronger daily genes, if the cell types of ONE organ are compared in the same people?

Power on planted rhythms only. The clock states are exchanged between donors (one exchange for all cell types of an atlas), so no real link between a clock and other
genes is read. The strength of each cell type's clock is the real one; the size of its daily genes is planted as (strength) ** s with a scatter between cell types, and
everything is read again as in A628: slopes on the clock state of the donor's OTHER cell types, one size per cell type from `loud.curves`, every gene its own control,
strengths exchanged between the cell types of an atlas.

    python cells_inside_organs.py [--jobs 6] [--runs 20]      # ../output/{cell_types,power_runs,power}.csv

Sets: "readable" = clock slope at least 3 times its error under exchange; "clear" = also at least a quarter of the strongest clock of the atlas.
The same families of cell (fibroblasts, endothelium, ...) recur in the atlases. If a family has its own size in every atlas (`own`: part of the scatter's variance that belongs
to the family), nine atlases do not say nine times as much as one. Read both ways from the same planted data: cell types exchanged in each atlas on its own, or families
exchanged alike in all atlases.
Left for a registration: the common unit of the clock states read without one cell type (an error there moves clock and genes of that cell type together), quality of a
donor's library that moves clock genes and all other genes (companions: gene sets in place of the clock; genes that are not daily in the bulk), RNA that leaks between cells.
"""
import argparse
import multiprocessing as mp
import re
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(EXP / "A626_cells_of_the_day/scripts"), str(EXP / "A628_louder_organs/scripts")]
import cells as S  # noqa: E402  (sets the paths)
import loud as Q  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common.paths import DATA  # noqa: E402

OUT = HERE.parents[1] / "output"
ATLASES = ("brain_HBCC brain_MSSM breast_HBCA breast_Kumar colon_CRC colon_Kong endometrium eye heart_global ileum_IBD ileum_Kong kidney liver_MASLD liver_Xu lung_HLCA lung_Natri muscle "
           "optic_nerve skin").split()                                                 # healthy donors, all genes (A610)
WAVES = pd.DataFrame(C.CLOCK.X - C.CLOCK.X.mean(0), index=list(C.CLOCK.genes))
N_GENES, SHARE, LEAST = 1500, .15, 4                                                   # genes drawn per atlas, part of them daily, cell types per atlas
CASES = [(which, tau, own, s) for which, own in (("readable", 0), ("clear", 0), ("clear", .5), ("clear", 1)) for tau in (.35, .6) for s in (0.0, .5, 1.0)]
FAMILIES = [("fibroblast", r"fibroblast|stellate|interstitial"), ("endothelium", r"endotheli|^EC_|^vascular"), ("mural", r"mural"), ("macrophage", r"macrophage|myeloid|microglia|monocyte|^DC$"),
            ("lymphocyte", r"^(B|T|NK|plasma|CD4_T|T_other|lymphocyte)$"), ("melanocyte", r"melanocyte"), ("eye muscle", r"^(ciliary|trabecular)_muscle"), ("glia or neuron", r"glia_neuron"),
            ("inhibitory", r"^inhibitory"), ("excitatory", r"^excitatory"), ("astrocyte", r"^astrocyte"), ("OPC", r"^OPC")]
Z = {}


def family(atlas, cell):
    """Family of a cell type; what is found in one organ only (epithelia, heart muscle, ...) is a family of its own."""
    return next((f for f, words in FAMILIES if re.search(words, cell)), f"{atlas} {cell}")


def exchanges(U, keys):
    """Families exchanged alike in all atlases: draws x cell types. `keys`: {family: one number per draw}; cell types of one family stay next to each other."""
    f = [family(u["atlas"], u["cell"]) for u in U]
    order = sorted(range(len(U)), key=lambda i: (f[i], i))
    k = np.stack([keys[f[i]] for i in order], 1)
    to = np.argsort(k, 1, kind="stable")
    out = np.empty_like(to)
    out[:, order] = np.array(order)[to]
    out[0] = np.arange(len(U))
    return out


def table(name):
    """A610's table in the form of `cells.table`."""
    t = pd.read_parquet(DATA / f"a610_cache/{name}.parquet")
    number = lambda c: pd.to_numeric(t[c], errors="coerce") if c in t else np.nan      # noqa: E731
    m = pd.DataFrame(dict(donor=t.donor.astype(str), cell=t.compartment.astype(str), stratum=t.stratum.astype(str), n_cells=t.n_cells.astype(float), depth=t.depth.astype(float), age=number("cov_age"),
                          male=number("cov_sex"), study=""))
    G = t.drop(columns=[c for c in ("donor", "compartment", "stratum", "n_cells", "depth", "cov_age", "cov_sex") if c in t]).astype(np.float32)
    G.columns = [S.canonical(c) for c in G.columns]
    return pd.concat([m, G.loc[:, ~G.columns.duplicated()]], axis=1)


def slopes(u, h, y):
    """(slopes of the genes on the state, error variance per axis, sum of squares of the state without its error)."""
    raw = h.T @ h
    e, w = np.linalg.eigh(raw - u["q"].sum() * u["noise"])
    clean = (w * np.maximum(e, .05 * np.trace(raw))) @ w.T
    inv, c = np.linalg.inv(clean), h.T @ y
    v = np.maximum((y.astype(float) ** 2).sum(0) - np.einsum("ag,ab,bg->g", c, np.linalg.inv(raw), c), 1e-9) / max(u["q"].sum() - 2, 1)
    return inv @ c, v * np.trace(inv @ raw @ inv) / 2, clean


def clock(u, h, y):
    """Slope of the clock genes on the state, in units of the reference waves (complex)."""
    b = slopes(u, h, y)[0]
    M = (b * u["w"]) @ u["waves"].T / np.sum(u["waves"] ** 2 * u["w"])
    return complex(M[0, 0] + M[1, 1], M[1, 0] - M[0, 1])


def exchanged(units, rng):
    """States of all cell types, donors exchanged within strata, one exchange for all."""
    key, out = {d: rng.random() for d in sorted({d for u in units for d in u["donor"]})}, []
    for u in units:
        at, k = np.arange(len(u["donor"])), np.array([key[d] for d in u["donor"]])
        for s in np.unique(u["stratum"]):
            j = np.flatnonzero(u["stratum"] == s)
            at[j] = j[np.argsort(k[j], kind="stable")]
        out.append(u["raw"][at] - u["basis"] @ (u["basis"].T @ u["raw"][at]))
    return out


def load(name, seed):
    """Cell types of an atlas with a readable clock: list of dicts, with `strength` (log) and its error."""
    t = table(name)
    S.ATLASES[name], S.table = (name, None), lambda a: t
    U, rng, units = S.units(name, min_donors=15), np.random.default_rng([1228, seed]), []
    if len(U) < LEAST:
        return []
    n = pd.Series([g for u in U for g in u.genes]).value_counts()
    pool = sorted(n.index[(n >= 2) & ~n.index.isin(list(C.EXCLUDED))])
    G = np.sort(rng.choice(pool, min(N_GENES, len(pool)), replace=False))
    for u in U:
        j, k = u.genes.get_indexer(G), [g for g in WAVES.index if g in u.genes]
        c = u.genes.get_indexer(k)
        units.append(dict(atlas=name, cell=u.cell.split(":")[-1], donor=u.donor, stratum=np.asarray(u.stratum), raw=u.raw, noise=u.noise, basis=u.c.basis, q=u.c.q, h=u.c.h[0], at=np.flatnonzero(j >= 0), n_genes=len(G),
                          y=u.y[:, j[j >= 0]].astype(np.float32), y_clock=u.y[:, c].astype(np.float32), waves=WAVES.loc[k].to_numpy().T, w=1 / np.maximum(u.var[c], np.quantile(u.var[c], .25))))
    null = np.array([[clock(u, h, u["y_clock"]) for u, h in zip(units, exchanged(units, rng))] for _ in range(60)])
    error = np.sqrt((np.abs(null) ** 2).mean(0) / 2)                                   # per axis
    size = np.mean([np.mean((b**2).sum(0) - 2 * v) for u in units for b, v, _ in [slopes(u, u["h"], u["y"])]])      # one number per atlas: no cell type is told apart
    for u, e in zip(units, error):
        z = abs(clock(u, u["h"], u["y_clock"]))
        u.update(strength=np.log(np.sqrt(max(z**2 - 2 * e**2, (.3 * z) ** 2))), error=e, readable=z > 3 * e, size=max(size, 1e-6))
    return [u for u in units if u["readable"]]


def sets(which):
    for name, U in Z.items():
        if which == "clear":
            U = [u for u in U if u["strength"] > max(v["strength"] for v in U) - np.log(4)]
        if len(U) >= LEAST:
            yield name, U


def run(job):
    seed, (which, tau, own, s) = job
    limit_threads(1)
    rng, T = np.random.default_rng([seed, CASES.index((which, tau, own, s))]), {}
    keys = {family(n, u["cell"]): rng.random(500) for n, U in Z.items() for u in U}
    common = {f: rng.standard_normal() for f in keys}
    wave = lambda k: np.exp(rng.normal(-.36, .6, k)) * np.stack([np.cos(p := rng.uniform(0, 2 * np.pi, k)), np.sin(p)])      # noqa: E731  mean square 1
    for _, U in sets(which):
        n, x = U[0]["n_genes"], np.array([u["strength"] for u in U])
        a = np.exp(s * (x - x.mean()) + tau * (np.sqrt(own) * np.array([common[family(u["atlas"], u["cell"])] for u in U]) + np.sqrt(1 - own) * rng.standard_normal(len(U))))
        a *= np.sqrt(U[0]["size"] / SHARE / np.mean(a**2))
        gene, hit = wave(n), rng.random(n) < SHARE                                     # half of a gene's pattern is common to the cell types
        B2, V, z = np.full((n, len(U)), np.nan), np.full((n, len(U)), np.nan), []
        for i, (u, h) in enumerate(zip(U, exchanged(U, rng))):
            true = h @ np.linalg.solve(h.T @ h, slopes(u, h, u["y_clock"])[2])         # the state without the error of its reading, as far as it can be told
            b = a[i] * np.sqrt(.5) * (gene * hit + wave(n) * (rng.random(n) < SHARE))
            b, v, _ = slopes(u, h, u["y"] + (true @ b[:, u["at"]]).astype(np.float32))
            B2[u["at"], i], V[u["at"], i] = (b**2).sum(0), v
            z.append(max(abs(clock(u, h, u["y_clock"] + (true @ (np.exp(x[i]) * u["waves"])).astype(np.float32))), .03))
        two = np.isfinite(B2).sum(1) >= 2
        read = Q.calibrated(np.log(z), np.minimum([u["error"] / v for u, v in zip(U, z)], 1.5))
        c = Q.curves(B2[two], V[two], np.arange(len(U)), rounds=80)[0]
        for how, perm in (("cell types", Q.exchanges(len(U), 499, rng)), ("families", exchanges(U, keys))):
            t = Q.Slope([(read, [c], Q.TAU["between"])], perm)
            T[how] = T[how] + t if how in T else t
    return [dict(seed=seed, cell_types=which, scatter=tau, own=own, s=s, exchanged=how, **dict(zip(("est", "lo", "hi", "p"), t.read()))) for how, t in T.items()]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--runs", type=int, default=20)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(a.jobs)
    t0 = time.time()
    for k, name in enumerate(ATLASES):
        Z[name] = load(name, k)
    who = pd.DataFrame([dict(atlas=name, cell=u["cell"], family=family(name, u["cell"]), donors=len(u["donor"]), clock=np.exp(u["strength"]), error=u["error"], of_strongest=np.exp(u["strength"] - max(v["strength"] for v in U)),
                             clear=any(u is v for q, W in sets("clear") if q == name for v in W)) for name, U in sets("readable") for u in U])
    who.to_csv(OUT / "cell_types.csv", index=False)
    for which in ("readable", "clear"):
        U = dict(sets(which))
        spread = np.sqrt(np.mean([np.var([u["strength"] for u in v], ddof=1) for v in U.values()]))
        print(f"{which}: {len(U)} atlases, {sum(map(len, U.values()))} cell types of {len({family(n, u['cell']) for n, v in U.items() for u in v})} families, {sum(len({d for u in v for d in u['donor']}) for v in U.values())} people; clocks inside an organ differ by a factor of {np.exp(spread):.2f} (1 SD); {', '.join(U)}", flush=True)
    rows, jobs = [], [(k, c) for k in range(a.runs) for c in CASES]
    with mp.get_context("fork").Pool(a.jobs) as pool:
        for n, r in enumerate(pool.imap_unordered(run, jobs)):
            rows += r
            if n % 80 == 0:
                print(f"{time.time() - t0:.0f} s: {n + 1} of {len(jobs)}", flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "power_runs.csv", index=False)
    r = r.assign(found=r.lo > 0, below_full=r.hi < 1, covered=(r.lo <= r.s + 1e-9) & (r.hi >= r.s - 1e-9), half_width=(r.hi - r.lo) / 2)
    r = r.groupby(["cell_types", "own", "scatter", "exchanged", "s"]).agg(runs=("s", "size"), est=("est", "median"), half_width=("half_width", "median"), found=("found", "mean"), below_full=("below_full", "mean"), covered=("covered", "mean")).round(2)
    r.to_csv(OUT / "power.csv")
    print(r.to_string(), f"\n{time.time() - t0:.0f} s")
