"""A604 (registered in paper/docs/registered_experiments.md): inflamed mouse skin at known hours: do outputs come off the clock as in psoriasis?

Reading of A602 (`a602.one`, `a602.pooled`): swing kept by outputs / kept by the clock (kappa), hours by which outputs leave the clock. Own outputs: the epidermis
of other wild-type mice (GSE190032, light-dark), shared ones left out. The imiquimod arrays were run in four batches, two of them at one hour only: one level per
batch, common to both arms, is fitted together with the daily swing of each arm.

    python a604.py check           # the batch model on simulated states: ../output/check.csv
    python a604.py score           # ../output/{arms,pooled,tests}.csv
"""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A602_disturbed_days/scripts")]
import a602 as D  # noqa: E402  (sets the other paths)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

S, T, C, M = D.S, D.T, D.S.C, D.S.M
OUT = HERE.parents[1] / "output"
IMQ, OLD, COL = "c604_GSE142165_skin", "c604_GSE294336_epidermis", "c604_GSE294339_epidermis"
SCALE = {IMQ: "array"}
BATCH = np.repeat(["1", "2", "3", "4"], [14, 4, 12, 6])                                # GSE142165, order of its records (time course, ZT9, feeding, hours after a dose)


def _a(study, bundle, disturbance, case, control, pool=True, role="inflamed", **k):
    return dict(study=study, bundle=bundle, organ="Epidermis", disturbance=disturbance, case=case, control=control, pool=pool, role=role, **k)


ARMS = [
    _a("GSE142165", IMQ, "imiquimod, one day", "imq_24h", "untreated", batch=True),
    _a("GSE294336", OLD, "80-90 weeks old", "aged", "adult"),
    _a("GSE294339", COL, "no collagen XIV, 47 weeks", "col14_ko", "wt"),
    _a("GSE142165", IMQ, "imiquimod, one day; no batch levels", "imq_24h", "untreated", False, "shown"),
    _a("GSE142165", IMQ, "imiquimod, one day; mice on timed feeding included", "imq_24h", "untreated", False, "shown", batch=True, feeding=True),
    _a("GSE142165", IMQ, "imiquimod, five days", "imq_5days", "untreated", False, "shown", batch=True),
]


def joint(Z, hour, arm, batch, arms, rng, n_boot=S.N_BOOT):
    """Daily amplitude of every arm with one level per batch common to the arms; residuals of both arms resampled together. Z: samples x states."""
    e = np.exp(1j * np.asarray(hour, float) * C.W24)[:, None]
    A = np.stack([arm == a for a in arms], 1).astype(float)
    B = pd.get_dummies(pd.Series(batch)).to_numpy(float)
    X = np.c_[B, A[:, 1:], A * e, A / e]
    P = np.linalg.pinv(X)
    n, p = X.shape[0], np.linalg.matrix_rank(X)
    assert p == X.shape[1], "design not of full rank"
    h = P[B.shape[1] + len(arms) - 1:][:len(arms)]
    r = (Z - X @ (P @ Z)) * np.sqrt(n / (n - p))
    i = rng.integers(0, n, size=(n_boot, n))
    est = h @ Z
    return {a: (est[j], est[j] + np.einsum("j,ijs->is", h[j], r[i])) for j, a in enumerate(arms)}


def programmes():
    own, shared = S.layers()
    x, m, kind = M.expression("mouse", "GSE190032_epidermis")
    k = (m.arm == "WT").to_numpy()
    x = x[k].loc[:, x[k].std() > 0]                                                   # genes with one value in all wild-type mice have no rhythm to test
    w = C.rhythmic_programme(S.expression(x, kind, "exp2"), m.zt[k], name="Epidermis")
    return own | {"Epidermis": C.restrict(w, set(w.genes) - set(shared.genes))}, shared


def batch_arms(c, P, seed):
    """`a598.arms_of` with batch levels: same states, same matched genes, same form of result."""
    x, m, kind = M.expression("mouse", c["bundle"])
    m = m.assign(batch=BATCH)
    if c.get("feeding"):                                                              # each feeding group its own level
        m = m.assign(batch=m.batch + m.feeding, arm=m.arm.str.replace("_earlynight|_midday", "", regex=True))
    keep = m.arm.isin([c["case"], c["control"]]).to_numpy()
    X, m = S.expression(x[keep], kind, SCALE[c["bundle"]]), m[keep]
    sets, name = [C.restrict(S.mouse_waveform(), X.level.index)], ["clock"]
    for j, (layer, w) in enumerate((("shared", P[1]), ("own", P[0]["Epidermis"]))):
        w = C.restrict(w, X.level.index)
        sets += [w, *C.matched_programmes(X, w, S.N_SETS, [S.SEED, seed, j])]
        name += [layer] + [f"{layer}*"] * S.N_SETS
    Z = np.array([C._set_terms(X, v, m.arm.to_numpy())[0] for v in sets]).T
    name = np.array(name)
    main = np.flatnonzero(~np.char.endswith(name, "*"))
    J = joint(Z, m.zt, m.arm.to_numpy(), m.batch.to_numpy(), [c["case"], c["control"]], np.random.default_rng([S.SEED, seed, 9]))
    return {a: dict(n=int((m.arm == a).sum()), hours=m.zt[m.arm == a].nunique(), est={name[s]: e[s] for s in main}, boot={name[s]: b[:, s] for s in main},
                    matched={v: e[name == f"{v}*"] for v in S.LAYERS}, genes={name[s]: len(sets[s].genes) for s in main}) for a, (e, b) in J.items()}


def score():
    P = programmes()
    print("own outputs of the epidermis", len(P[0]["Epidermis"].genes), "| shared", len(P[1].genes))
    rows = []
    for i, c in enumerate(ARMS):
        R = batch_arms(c, P, 700 + i) if c.get("batch") else S.arms_of(c["bundle"], c["organ"], P, [c["case"], c["control"]], 700 + i, SCALE.get(c["bundle"]))
        w = R[c["control"]]
        o = D.one(R[c["case"]], w, c)
        for v in S.LAYERS:                                                            # are the outputs daily beyond matched genes in the healthy arm?
            o |= {f"{v}_genes": w["genes"][v], f"{v}_snr_control": S.snr(w, v), f"{v}_p_control": (1 + np.sum(np.abs(w["matched"][v]) >= abs(w["est"][v]))) / (1 + S.N_SETS)}
        rows.append(o)
        print(c["study"], c["disturbance"], "done", flush=True)
    Q = pd.DataFrame(rows)
    Q.to_csv(OUT / "arms.csv", index=False)
    Q2 = D.pooled(Q)
    Q2.to_csv(OUT / "pooled.csv", index=False)
    a, g = Q.iloc[0], Q2[(Q2.layer == "shared") & (Q2.what == "outputs / clock")]
    ok = bool(a.readable and pd.notna(a.get("shared_kappa")))
    t = [dict(test="H604.1", what="imiquimod, shared outputs: kappa", estimate=a.get("shared_kappa"), lo=a.get("shared_lo"), hi=a.get("shared_hi"), readable=ok, passed=ok and a.shared_hi < 1)]
    if len(g):
        g = g.iloc[0]
        t.append(dict(test="H604.2", what=f"pooled over {g.studies} studies, shared outputs: kappa", estimate=g.estimate, lo=g.lo, hi=g.hi, readable=True, passed=g.hi < 1))
    t.append(dict(test="H604.3", what="imiquimod: hours the clock is ahead (+) or late (-)", estimate=a.clock_moves_h, lo=a.moves_lo, hi=a.moves_hi, readable=bool(a.readable), passed=bool(a.readable and a.moves_hi < 0)))
    t = pd.DataFrame(t)
    t.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 60)
    print(Q[["study", "disturbance", "n_case", "n_control", "snr_control", "snr_case", "clock_kept", "clock_lo", "clock_hi", "clock_moves_h", "moves_lo", "moves_hi", "readable", "pool"]].round(2).to_string(index=False))
    for v in S.LAYERS:
        print(Q[["study", "disturbance"] + [f"{v}_{k}" for k in ("genes", "snr_control", "p_control", "kappa", "lo", "hi", "leaves_h", "leaves_lo", "leaves_hi", "seen") if f"{v}_{k}" in Q]].round(3).to_string(index=False))
    print(Q2.round(2).to_string(index=False), "\n", t.round(3).to_string(index=False))


def check(n_sim=2000):
    """The imiquimod design with batch shifts as large as the swing: estimate and coverage of kappa and of the clock's shift, with and without batch levels."""
    m = pd.read_csv(M.ROOT["mouse"] / IMQ / "meta.csv").assign(batch=BATCH)
    m = m[m.arm.isin(["imq_24h", "untreated"])]
    case, e, rng, rows = (m.arm == "imq_24h").to_numpy(), np.exp(1j * m.zt.to_numpy() * C.W24), np.random.default_rng(604), []
    b = pd.factorize(m.batch)[0]
    cn = lambda s, *n: s * (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)          # noqa: E731
    for kappa, late, noise in ((1.0, 0.0, .3), (0.5, 0.0, .3), (1.0, -1.5, .3), (0.5, -1.5, .3), (1.0, 0.0, .6), (0.5, 0.0, .6)):
        shift, res = np.exp(1j * late * np.pi / 12), {"batch levels": [], "none": []}
        for _ in range(n_sim // 4):
            Z = np.c_[np.where(case, .9 * shift, 1) * e, np.where(case, .9 * shift * kappa, 1) * e] + cn(noise, len(m), 2) + cn(1.0, 4, 2)[b]
            for how, g in (("batch levels", m.batch.to_numpy()), ("none", np.zeros(len(m), int))):
                J = joint(Z, m.zt, m.arm.to_numpy(), g, ["imq_24h", "untreated"], rng, 400)
                (x, bx), (w, bw) = J["imq_24h"], J["untreated"]
                k, bk = x[1] / w[1] / (x[0] / w[0]), bx[:, 1] / bw[:, 1] / (bx[:, 0] / bw[:, 0])
                s = D.about(bx[:, 0] / bw[:, 0], x[0] / w[0])
                snr = min(abs(v[0]) / np.sqrt(np.mean(np.abs(u[:, 0] - v[0]) ** 2) / 2) for v, u in J.values())
                q, qs = np.quantile(abs(bk), [.025, .975]), np.quantile(s, [.025, .975])
                res[how].append((abs(k), q[0] <= kappa <= q[1], q[1] < 1, float(T.hours_of(x[0] / w[0])), qs[0] <= late <= qs[1], qs[1] < 0, snr >= S.MIN_SNR))
        for how, v in res.items():
            v = np.array(v, float)
            r = v[v[:, 6] == 1]
            rows.append(dict(true_kappa=kappa, true_shift_h=late, noise=noise, model=how, readable=v[:, 6].mean(), kappa_median=np.median(r[:, 0]), kappa_coverage=r[:, 1].mean(), called_below_1=r[:, 2].mean(),
                             shift_median=np.median(r[:, 3]), shift_coverage=r[:, 4].mean(), called_late=r[:, 5].mean()))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "check.csv", index=False)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("check", "score"))
    warnings.filterwarnings("ignore")
    OUT.mkdir(exist_ok=True)
    dict(check=check, score=score)[ap.parse_args().what]()
