"""A521: the psoriatic lesion's own clock-gene amplitude profile, measured untimed (per-gene loadings of lesional expression
on the paired non-lesional state, errors-in-variables corrected), and the core-loop delay read with it. Registered in
docs/registered_experiments.md (A521).

    python a521.py --stage power   reverse control (non-lesional genes on the lesional state): bootstrap SD of e
    python a521.py --stage score   lesion profile, e with its bootstrap interval, delay re-read (S_amp), descriptive
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output"
EXP = HERE.parents[1]
sys.path[:0] = [str(EXP / "A347_inflamed_skin/scripts"), str(EXP / "A336_two_readouts/scripts"),
                str(EXP / "A460_shape_robustness/scripts")]
import a336_common as C  # noqa: E402
import a347 as A  # noqa: E402
import a460 as E  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync import stats as ST  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

PHASE_SIGN = 1  # loading c = amp e^{i psi} (set by the reverse-control check in the power stage, conj if -1)
N_BOOT, N_SWAP, R_STAR = 1000, 2000, {"core": 0.42, "14": 0.90}
WF14 = cs.gtex()
READOUTS = {"core": C.core(WF14), "14": WF14}


def log_expr(x: pd.DataFrame, genes, counts: bool) -> np.ndarray:
    v = x[genes].to_numpy(float)
    y = np.log((v + 0.5) / x.depth.to_numpy(float)[:, None]) if counts else v * np.log(2)
    return y - y.mean(0)


def loadings(y: np.ndarray, h: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Complex loading per gene of y (n x G) on the noisy complex state h (n,), noise variance v (n,) of |h|^2."""
    H = np.column_stack([h.real, h.imag])
    Shh = H.T @ H / len(h) - np.eye(2) * np.mean(v) / 2
    Shy = H.T @ y / len(h)
    B = np.linalg.solve(Shh, Shy)  # 2 x G
    return B[0] + 1j * B[1]


def profile(data, base, reverse=False, idx=None):
    """Pooled unit-norm loading vector over series (n-weighted). Lesional genes on the non-lesional state, or reverse."""
    g = list(base.genes)
    tot, wsum = 0, 0
    for k, (case, ref, counts) in data.items():
        a, va, b, vb = A.complex_pairs(case, ref, counts, base)
        i = slice(None) if idx is None else idx[k]
        if reverse:
            y, h, v = log_expr(ref, g, counts), a, va
        else:
            y, h, v = log_expr(case, g, counts), b, vb
        y, h, v = y[i], h[i], np.asarray(v)[i]
        y = y - y.mean(0)
        h = h - h.mean()
        c = loadings(y, h, v)
        n = len(h)
        tot = tot + n * c / np.linalg.norm(c)
        wsum += n
    return tot / wsum


def measured_waveforms(base, c):
    """(S_amp, S_full) waveforms of the measured loadings on `base`'s genes."""
    return (E.normalised(base, np.abs(c), base.psi, "lesion S_amp"),
            E.normalised(base, np.abs(c), np.angle(c * PHASE_SIGN), "lesion S_full"))


def boot_idx(data, rng):
    return {k: rng.integers(0, len(v[0]), len(v[0])) for k, v in data.items()}


def e_boot(data, base, reverse, seed):
    rng = np.random.default_rng(seed)
    out = np.empty(N_BOOT)
    for r in range(N_BOOT):
        c = profile(data, base, reverse, boot_idx(data, rng))
        out[r] = E.ellipticity(base, measured_waveforms(base, c)[0])
    return out


def power():
    b = A.builder()
    data = A.pairs_all("psoriasis", b)
    rows = []
    for ro, base in READOUTS.items():
        eb = e_boot(data, base, True, [521, 1, int(ro == "core")])
        cr = profile(data, base, reverse=True)  # convention check: reverse phases against the global acrophases
        agree = {sgn: float(np.mean(np.cos(np.angle(cr if sgn == 1 else np.conj(cr)) - base.psi))) for sgn in (1, -1)}
        rows.append(dict(readout=ro, control="reverse (non-lesional genes on lesional state)", boot_sd_e=float(eb.std()),
                         half_width90=1.645 * float(eb.std()), decidable=1.645 * float(eb.std()) < R_STAR[ro] / 2,
                         reverse_phase_agreement_c=agree[1], reverse_phase_agreement_conj=agree[-1]))
    p = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    p.to_csv(OUT / "power.csv", index=False)
    print(p.round(3).to_string(index=False))


def score():
    if not (OUT / "power.csv").exists():
        raise SystemExit("power note first")
    pw = pd.read_csv(OUT / "power.csv").set_index("readout")
    b = A.builder()
    rows, prof = [], []
    for d, dis in enumerate(A.DISEASES):
        data = A.pairs_all(dis, b)
        sizes = {k: len(v[0]) for k, v in data.items()}
        rng = np.random.default_rng([521, 2, d])
        F = {k: rng.random((N_SWAP, m)) < 0.5 for k, m in sizes.items()}
        Fid = {k: np.zeros((1, m), bool) for k, m in sizes.items()}
        for ro, base in READOUTS.items():
            w = A.weights_of(data, base, d, ro, 1000)
            c = profile(data, base)
            cr = profile(data, base, reverse=True)
            wa, wf = measured_waveforms(base, c)
            e_amp, e_full = E.ellipticity(base, wa), E.ellipticity(base, wf)
            e_rev = E.ellipticity(base, measured_waveforms(base, cr)[0])
            eb = e_boot(data, base, False, [521, 3, d, int(ro == "core")]) if dis == "psoriasis" else np.array([np.nan])
            row = dict(disease=dis, readout=ro, e_lesion_S_amp=e_amp, e_lesion_S_full=e_full, e_reverse_S_amp=e_rev,
                       e_boot_lo90=float(np.nanquantile(eb, .05)), e_boot_hi90=float(np.nanquantile(eb, .95)),
                       r_star=R_STAR[ro])
            for name, wcase in (("global (A347)", base), ("measured S_amp", wa), ("measured S_full", wf)):
                pr = {k: E.diff_pairs(*data[k], wcase, base) for k in data}
                o = A.offsets(pr, w, Fid)[0]
                p = ST.perm_p(A.offsets(pr, w, F), o, "less", tie=0.0)
                row[f"offset_{name}"], row[f"p_{name}"] = o, p
            rows.append(row)
            nb = np.abs(base.amp) / np.linalg.norm(base.amp)
            for gi, gname in enumerate(base.genes):
                prof.append(dict(disease=dis, readout=ro, gene=gname, global_rel_amp=nb[gi],
                                 lesion_rel_amp=abs(c[gi]), reverse_rel_amp=abs(cr[gi]),
                                 lesion_phase_h=(np.angle(c[gi] if PHASE_SIGN == 1 else np.conj(c[gi])) * 12 / np.pi) % 24,
                                 global_phase_h=(base.psi[gi] * 12 / np.pi) % 24))
            print(dis, ro, "done", flush=True)
    R = pd.DataFrame(rows)
    out = OUT / "score"
    out.mkdir(parents=True, exist_ok=True)
    R.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(prof).to_csv(out / "profiles.csv", index=False)
    core = R[(R.disease == "psoriasis") & (R.readout == "core")].iloc[0]
    h1 = ("PASS" if core.e_boot_hi90 < R_STAR["core"] else "FAIL") if pw.loc["core", "decidable"] else "not decidable"
    h2 = "PASS" if (core["p_measured S_amp"] < 0.05 and core["offset_measured S_amp"] <= -0.479) else "FAIL"
    pd.DataFrame([dict(H521_1=h1, H521_2=h2)]).to_csv(out / "verdicts.csv", index=False)
    print(R.round(3).T.to_string(), "\nH521.1", h1, "H521.2", h2)


def posthoc():
    """Post hoc (E): each arm read with its own measured profile (lesions: lesional genes on the non-lesional state;
    non-lesional skin: the reverse measurement), S_amp and S_full; same weights and swaps as the score stage."""
    b = A.builder()
    rows = []
    for d, dis in enumerate(A.DISEASES):
        data = A.pairs_all(dis, b)
        sizes = {k: len(v[0]) for k, v in data.items()}
        rng = np.random.default_rng([521, 2, d])
        F = {k: rng.random((N_SWAP, m)) < 0.5 for k, m in sizes.items()}
        Fid = {k: np.zeros((1, m), bool) for k, m in sizes.items()}
        for ro, base in READOUTS.items():
            w = A.weights_of(data, base, d, ro, 1000)
            les = measured_waveforms(base, profile(data, base))
            non = measured_waveforms(base, profile(data, base, reverse=True))
            for j, kind in enumerate(("S_amp", "S_full")):
                for label, (wc, wr) in (("each own", (les[j], non[j])), ("both non-lesional profile", (non[j], non[j]))):
                    pr = {k: E.diff_pairs(*data[k], wc, wr) for k in data}
                    o = A.offsets(pr, w, Fid)[0]
                    rows.append(dict(disease=dis, readout=ro, profile=kind, read=label, offset_h=o,
                                     p_delay=ST.perm_p(A.offsets(pr, w, F), o, "less", tie=0.0)))
            print(dis, ro, flush=True)
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "score" / "posthoc_own_profiles.csv", index=False)
    print(R.round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score", "posthoc"], required=True)
    a = ap.parse_args()
    limit_threads()
    {"power": power, "score": score, "posthoc": posthoc}[a.stage]()


if __name__ == "__main__":
    main()
