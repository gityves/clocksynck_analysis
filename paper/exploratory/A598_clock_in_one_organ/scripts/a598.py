"""A598 (registered in paper/docs/registered_experiments.md): what does an organ's clock keep by itself? Mice with the clock in one organ
only, missing in one organ only, or missing everywhere under an imposed feeding rhythm, against wild type of the same study.

Two layers of outputs, learned in other mice (Deota 2023, ad libitum): `shared` (daily in >= 3 organs at one phase) and `own` (the 100
clearest daily genes of the organ, without the shared ones). For an arm and a layer

    kept = Re( a_arm / a_wildtype * e^{-i phi} )        a: daily amplitude (complex) of the layer's state

phi: the shift of the arm's own clock when the organ has one, else 0. 1: all of the wild type's swing at its usual place; 0: none.

    python a598.py [--jobs 8]      # ../output/{kept,tests}.csv
"""
import argparse
import os
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER / "exploratory/A592_mouse_disease/scripts"), str(PAPER / "exploratory/A580_outputs_calibration/scripts"),
                str(PAPER / "exploratory/A582_disease_outputs/scripts"), str(PAPER)]
os.environ["PYTHONPATH"] = os.pathsep.join(sys.path[:5])                              # the workers import the same modules
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

import a592 as M  # noqa: E402
import timed as T  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import mouse as mouse_waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_SETS, N_BOOT, MIN_SNR = 598, 200, 4000, 3
LAYERS = ("shared", "own")


def layers():
    own, shared = M.mouse_programmes()
    return {k: C.restrict(w, set(w.genes) - set(shared.genes)) for k, w in own.items()}, shared


def expression(x, kind, scale):
    """Log2 of normalised counts goes through the TPM route (genes above 1); bead intensities: genes above 50, floor 16."""
    if scale == "exp2":
        return C.Expression.from_tpm(2.0**x)
    if scale == "beads":
        x = x.loc[:, (x.median() >= 50) | x.columns.isin(C.CLOCK_GENES)]
        return C.Expression.from_log2(np.log2(x.clip(lower=16)), quantile=0)
    if scale == "array":                                                              # linear array intensities (A604): lowest quarter and genes with gaps dropped
        return C.Expression.from_log2(np.log2(x.dropna(axis=1)))
    if scale == "ln_ratio":                                                           # two-colour arrays (A602): natural log against a reference, no level
        return C.Expression.from_log2(x / np.log(2), quantile=0)
    return M.build(x, kind)


def arms_of(bundle, organ, programmes, arms, seed, scale=None):
    """Daily amplitude of clock, layers and their matched genes in every arm: estimates, resampled animals."""
    limit_threads(1)
    warnings.filterwarnings("ignore")
    x, m, kind = M.expression("mouse", bundle)
    hour = pd.to_numeric(m["zt"], errors="coerce")
    keep = (m.arm.isin(arms) & hour.notna()).to_numpy()
    X, m, hour = expression(x[keep], kind, scale), m[keep], hour[keep].to_numpy(float)
    own, shared = programmes
    sets, name = [C.restrict(mouse_waveform(), X.level.index)], ["clock"]
    for j, (layer, w) in enumerate((("shared", shared), ("own", own.get(organ)))):
        w = None if w is None else C.restrict(w, X.level.index)
        if w is None or len(w.genes) < 20:
            continue
        sets += [w, *C.matched_programmes(X, w, N_SETS, [SEED, seed, j])]
        name += [layer] + [f"{layer}*"] * N_SETS
    Z = np.array([C._set_terms(X, v, m.arm.to_numpy())[0] for v in sets]).T
    name, rng, out = np.array(name), np.random.default_rng([SEED, seed, 9]), {}
    main = np.flatnonzero(~np.char.endswith(name.astype(str), "*"))
    for a in arms:
        k = np.flatnonzero((m.arm == a).to_numpy())
        h, F = T._row(hour[k])
        r = (Z[k] - F @ Z[k])[:, main]
        i = rng.integers(0, len(k), size=(N_BOOT, len(k)))
        b = h @ Z[np.ix_(k, main)] + np.einsum("j,ijs->is", h, r[i]) * np.sqrt(len(k) / max(len(k) - 3, 1))
        est = h @ Z[k]
        out[a] = dict(n=len(k), hours=len(set(np.round(hour[k], 1))), est={name[s]: est[s] for s in main}, boot={name[s]: b[:, q] for q, s in enumerate(main)},
                      matched={v: est[name == f"{v}*"] for v in LAYERS if v in name}, genes={name[s]: len(sets[s].genes) for s in main})
    return out


def snr(d, s):
    return abs(d["est"][s]) / np.sqrt(np.mean(np.abs(d["boot"][s] - d["est"][s]) ** 2) / 2)


def kept(R, case, control, layer, own_clock, matched=False):
    """Estimate and resampled values of the part of the wild type's swing the arm keeps at its usual place."""
    a, w = R[case], R[control]
    turn = lambda x, y: np.exp(-1j * np.angle(x / y)) if own_clock else 1.0          # noqa: E731
    e = (a["est"][layer] / w["est"][layer] * turn(a["est"]["clock"], w["est"]["clock"])).real
    b = (a["boot"][layer] / w["boot"][layer] * turn(a["boot"]["clock"], w["boot"]["clock"])).real
    if matched:                                                                       # matched genes given the same waveform, on the programme's scale
        return (a["matched"][layer] / abs(w["est"][layer]) * np.exp(-1j * np.angle(w["est"][layer])) * turn(a["est"]["clock"], w["est"]["clock"])).real
    return float(e), b


def row(R, c):
    """One arm against its wild type: both layers and their difference."""
    own_clock = c["kind"] in ("clock here only", "clock here and in one other organ", "clock kept, feeding rhythm removed")
    a, w = R[c["case"]], R[c["control"]]
    r = dict(c, n_case=a["n"], n_control=w["n"], hours_case=a["hours"], clock_kept=abs(a["est"]["clock"] / w["est"]["clock"]), clock_shift_h=float(T.hours_of(a["est"]["clock"] / w["est"]["clock"])),
             clock_snr=snr(a, "clock"), clock_snr_wt=snr(w, "clock"))
    E = {}
    for v in LAYERS:
        if v not in a["est"]:
            continue
        e, b = kept(R, c["case"], c["control"], v, own_clock)
        E[v] = (e, b)
        r |= {f"{v}_kept": e, f"{v}_lo": np.quantile(b, .025), f"{v}_hi": np.quantile(b, .975), f"{v}_snr_wt": snr(w, v), f"{v}_genes": a["genes"][v], f"{v}_se": b.std(),
              f"{v}_p_wt": (1 + np.sum(np.abs(w["matched"][v]) >= abs(w["est"][v]))) / (1 + N_SETS), f"{v}_matched_q95": np.quantile(kept(R, c["case"], c["control"], v, own_clock, True), .95)}
    if len(E) == 2:
        d = E["shared"][1] - E["own"][1]
        r |= dict(difference=E["shared"][0] - E["own"][0], diff_lo=np.quantile(d, .025), diff_hi=np.quantile(d, .975), diff_se=d.std())
    ok = r["clock_snr_wt"] > MIN_SNR and all(r[f"{v}_snr_wt"] > MIN_SNR and r[f"{v}_p_wt"] < .05 for v in E) and (not own_clock or r["clock_snr"] > MIN_SNR)
    return r | dict(readable=bool(ok))


def gain_of_cues(R, c):
    """H598.4: what added cues give each layer beyond the lone clock, both against the same wild type (a sister series: against its own)."""
    v = {}
    for s in LAYERS:
        e1, b1 = kept(R[c.get("more_bundle", c["bundle"])], c["more"], c["more_control"], s, True)
        e0, b0 = kept(R[c["bundle"]], c["case"], c["control"], s, True)
        v[s] = (e1 - e0, b1 - b0)
    d = v["own"][1] - v["shared"][1]
    return dict(c, own_gain=v["own"][0], shared_gain=v["shared"][0], difference=v["own"][0] - v["shared"][0], diff_lo=np.quantile(d, .025), diff_hi=np.quantile(d, .975), diff_se=d.std())


def pool(y, se):
    """Random-effects mean, interval, one-sided p (> 0)."""
    from scipy import stats

    import a582 as A
    r = A.random_effects(np.asarray(y, float), np.asarray(se, float))
    m, s = (r["mean"], r["se"]) if isinstance(r, dict) else (r[0], r[1])
    return dict(n=len(y), estimate=m, lo=m - 1.96 * s, hi=m + 1.96 * s, p=float(stats.norm.sf(m / s)))


def main():
    from series598 import ARMS, CUES, SCALE
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    P = layers()
    print({k: len(w.genes) for k, w in P[0].items()}, "shared", len(P[1].genes))
    B = sorted({c["bundle"] for c in ARMS})
    need = {b: sorted({c[k] for c in ARMS if c["bundle"] == b for k in ("case", "control")} | {c[k] for c in CUES if c.get("more_bundle", c["bundle"]) == b for k in ("more", "more_control")}) for b in B}
    organ = {c["bundle"]: c["organ"] for c in ARMS}
    R = dict(zip(B, Parallel(a.jobs)(delayed(arms_of)(b, organ[b], P, need[b], i, SCALE.get(b)) for i, b in enumerate(B))))
    K = pd.DataFrame([row(R[c["bundle"]], c) for c in ARMS])
    K.to_csv(OUT / "kept.csv", index=False)
    show = ["study", "organ", "kind", "case", "control", "n_case", "hours_case", "clock_kept", "clock_shift_h", "clock_snr", "shared_kept", "shared_lo", "shared_hi", "own_kept", "own_lo", "own_hi", "difference", "diff_lo", "diff_hi", "shared_snr_wt",
            "own_snr_wt", "readable"]
    pd.set_option("display.width", 320, "display.max_columns", 60, "display.max_rows", 200, "display.max_colwidth", 40)
    print(K[show].round(2).to_string(index=False))
    rows = []
    both = K[K.readable & K.difference.notna()]
    for h, kind, sign in (("H598.1", "clock here only", 1), ("H598.2", "clock missing here only", -1), ("H598.3", "no clock, feeding rhythm imposed", -1), ("no clock, usual conditions", "no clock", -1)):
        g = both[both.kind == kind].groupby(["study", "organ"], dropna=False).agg(d=("difference", "mean"), se=("diff_se", "mean")).reset_index()
        if len(g):
            rows.append(dict(test=h, kind=kind, what="shared - own" if sign > 0 else "own - shared", **pool(sign * g.d, g.se)))
    G = pd.DataFrame([gain_of_cues(R, c) for c in CUES if both[(both.bundle == c["bundle"]) & (both.case == c["case"])].shape[0]])
    if len(G):
        G.to_csv(OUT / "cues.csv", index=False)
        print(G.drop(columns=["bundle"]).round(2).to_string(index=False))
        g = G.groupby(["study", "organ"], dropna=False).agg(d=("difference", "mean"), se=("diff_se", "mean")).reset_index()
        rows.append(dict(test="H598.4", kind="cues added to a lone clock", what="own - shared", **pool(g.d, g.se)))
    for kind in K.kind.unique():
        for v in LAYERS:
            q = K[(K.kind == kind) & K.readable & K[f"{v}_kept"].notna()].groupby(["study", "organ"], dropna=False).agg(e=(f"{v}_kept", "mean"), se=(f"{v}_se", "mean"))
            if len(q):
                rows.append(dict(test="descriptive", kind=kind, what=f"{v} outputs kept", **pool(q.e, q.se)))
    Q = pd.DataFrame(rows)
    Q.to_csv(OUT / "tests.csv", index=False)
    print(Q.round(3).to_string(index=False))


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    main()
