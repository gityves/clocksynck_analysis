"""A627 (registered in paper/docs/registered_experiments.md): whose genes keep their day in intensive care?

    python a627.py [--dry]        # ../output/{icu,slow}_{kinds,tissues,contrast,clock,genes,counts}.csv; --dry: donors exchanged once, files dry_*

Share kept: `care.Care`; divided by what a programme kept in full reads (`power_*.csv`, case "all": 1.0 to 1.2).
"""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import care as K  # noqa: E402
import power627 as P7  # noqa: E402
import contexts as X  # noqa: E402
import daily as D  # noqa: E402
import power612 as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT, READ = HERE.parents[1] / "output", 2.0                                            # sudden deaths: D at least this many standard errors above 0


def tissues(group, A, least):
    return [t for t in X.organs(X.meta(), group, least, own_state=True) if t.info["tissue"] in A.share]


def own_clock(P):
    """Per tissue: slope of the organ's own clock on the body's clock (complex), everybody and with each group of persons left out."""
    out = {}
    for i, t in enumerate(P.t):
        B = L.basis(np.c_[np.ones(len(t.person)), t.design])
        h, x = (v - B @ (B.T @ v) for v in (L.two(t.states[0][0]), L.two(t.states[1][0])))
        h, x, q = h[:, 0] + 1j * h[:, 1], x[:, 0] + 1j * x[:, 1], np.clip(1 - np.sum(B**2, 1), .05, 1)
        noise, g = np.trace(t.states[0][1]), P.G[i]
        use = [np.ones(len(h), bool), *(g != k for k in range(P.n_groups))]
        out[P.names[i]] = np.array([np.vdot(h[u], x[u]) / max((np.abs(h[u]) ** 2).sum() - q[u].sum() * noise, .05 * (np.abs(h[u]) ** 2).sum()) for u in use])
    return out


def genes(C):
    """Per tissue and gene with a maker: slopes in both groups, z along the hour of sudden deaths in the other donors, share kept."""
    out = []
    P, Q = C.a, C.b
    for n, t in enumerate(C.tissues):
        i, j = C.i[n], C.j[n]
        at, bt, _, _ = C.parts[n]
        b, chi, S, v = P.beta(i)
        Si = np.linalg.inv(S)
        r = D.shrink(b, v * np.trace(Si @ P.hh[i].sum(0) @ Si))
        c, chic, Sc, vc = Q.beta(j)
        Ci = np.linalg.inv(Sc)
        cov = Ci @ Q.hh[j].sum(0) @ Ci
        r, c = r[:, at], c[:, bt]
        size = np.sum(r**2, 0)
        k = size > 0
        se = np.sqrt(vc[bt] * np.einsum("ag,ab,bg->g", r, cov, r))
        g = P.genes[i][at]
        for m, cell, x in ((m, cell, x) for m, (y, cell, x) in enumerate(C.rows) if y == n and cell != "several"):
            x = x[k[x]]
            dot = np.sum(r[:, x] * c[:, x], 0)
            out.append(pd.DataFrame(dict(tissue=t, organ=C.organ[n], cell=cell, role=C.table.role[m], gene=g[x], sudden_chi=chi[at][x], sudden_size=np.sqrt(size[x]), hours=np.angle(r[0, x] + 1j * r[1, x]), z=dot / se[x], kept=dot / size[x], kept_se=se[x] / size[x])))
    t = pd.concat(out, ignore_index=True)
    t["p"] = stats.norm.sf(t.z)
    t["q"] = t.groupby(["tissue", "cell"]).p.transform(lambda p: stats.false_discovery_control(p))
    t["sudden_p"] = stats.chi2.sf(t.sudden_chi, 2)
    t["sudden_q"] = t.groupby(["tissue", "cell"]).sudden_p.transform(lambda p: stats.false_discovery_control(p))
    return t


def exchanged(T, seed):
    rng, out = np.random.default_rng([6279, seed]), []
    for t, (_, read, _) in zip(T, W.exchange(T, rng)):
        out.append(L.Tissue(t.name, t.organ, t.person, t.Y, [(read, t.info["raw"][1]), t.states[1]], t.design, t.axes, t.info))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(6)
    pd.set_option("display.width", 230), pd.set_option("display.max_rows", 300)
    tag = "dry_" if a.dry else ""
    A = D.Atlas()
    S = tissues("sudden", A, 50)
    if a.dry:
        S = exchanged(S, 0)
    P = D.Panel(S, A, amounts=True)
    for other, least in (("icu", 50), ("slow", 30)):
        T = tissues(other, A, least)
        Q = D.Panel(exchanged(T, 1) if a.dry else T, A, amounts=True)
        C = K.Care(P, Q)
        N, De = C.sums()
        cal = pd.read_csv(OUT / f"power_{other}.csv")
        cal = cal[cal.case == "all"]
        whole = lambda t, level, on: t.merge(cal[cal.level == level][on + ["kept"]].rename(columns=dict(kept="whole")), on=on, how="left")      # noqa: E731
        kinds = pd.concat([whole(K.pool(C.table, N, De, ["role", "cell"]).assign(level="cell"), "cell", ["role", "cell"]), whole(K.pool(C.table, N, De, "role").assign(level="role"), "role", ["role"])], ignore_index=True)
        for k in ("kept", "se"):
            kinds[k] = kinds[k] / kinds.whole
        kinds["z"] = kinds.kept / kinds.se
        kinds["readable"] = kinds.sudden_z >= READ
        ok = kinds.readable & (kinds.level == "cell") & (kinds.role != "several")
        p = stats.norm.sf(kinds.z)
        q = np.full(len(kinds), np.nan)
        o = np.argsort(p[ok])
        h = np.empty(ok.sum())
        h[o] = np.minimum(np.maximum.accumulate((ok.sum() - np.arange(ok.sum())) * p[ok][o]), 1)
        q[ok] = h
        kinds["p"], kinds["p_holm"] = p, q
        kinds.drop(columns="tissue", errors="ignore").to_csv(OUT / f"{tag}{other}_kinds.csv", index=False)
        ti = K.pool(C.table, N, De, ["tissue", "organ", "role", "cell"])
        ti.assign(readable=ti.sudden_z >= READ).to_csv(OUT / f"{tag}{other}_tissues.csv", index=False)
        base = pd.read_csv(OUT / f"power_{other}_contrast.csv")
        full = base[base.case == "all"][["supporting", "working"]].mean()
        d, w = K.contrast(C.table, N, De, whole=tuple(full))
        d |= dict(z=d["difference"] / d["se"], p=float(2 * stats.norm.sf(abs(d["difference"] / d["se"]))), whole_supporting=float(full.supporting), whole_working=float(full.working))
        pd.DataFrame([d]).to_csv(OUT / f"{tag}{other}_contrast.csv", index=False), w.to_csv(OUT / f"{tag}{other}_contrast_tissues.csv", index=False)
        x, y = own_clock(P), own_clock(Q)
        clock = []
        for t in C.tissues:
            r = y[t] / x[t][0] if abs(x[t][0]) > 0 else np.full(P.n_groups + 1, np.nan)
            e, s = K.jack(np.real(y[t] / np.where(np.abs(x[t]) > 0, x[t], np.nan)))
            clock.append(dict(tissue=t, sudden=abs(x[t][0]), other=abs(y[t][0]), kept=float(e), se=float(s), hours=float(np.angle(r[0]) * 12 / np.pi)))
        pd.DataFrame(clock).to_csv(OUT / f"{tag}{other}_clock.csv", index=False)
        g = genes(C)
        g.to_parquet(OUT / f"{tag}{other}_genes.parquet")
        n = g[g.sudden_q < .05].groupby(["organ", "tissue", "role", "cell"]).agg(daily_in_sudden=("gene", "size"), still=("q", lambda q: int((q < .05).sum())), median_kept=("kept", "median")).reset_index()
        n.to_csv(OUT / f"{tag}{other}_counts.csv", index=False)
        print(other, "\n", kinds[(kinds.level == "role") | kinds.readable].drop(columns=["tissue"], errors="ignore").round(3).to_string(), "\n", {k: round(v, 3) for k, v in d.items()}, "\n", pd.DataFrame(clock).round(2).to_string(), "\n", n.round(2).to_string(), flush=True)
