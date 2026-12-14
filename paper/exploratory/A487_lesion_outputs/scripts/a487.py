"""A487 (registered in paper/docs/registered_experiments.md, "A487"): in psoriatic lesions, do the rhythmic output genes keep
the lesion clock's phase or body time?  Nine A347 discovery series (`a347.pairs_all`), unit = patient.

Delta = arg(sum_k n_k r_k(L)) - arg(sum_k n_k r_k(N)) [h], r_k(S) the normalised within-skin cross-moment
sum_p z_O conj(z_K) of output (O) and clock (K) states in skin S of series k. Local clock: Delta = 0; body time:
Delta = B = -D_K (D_K the clock's lesional offset, A347 statistic with weights n_k).

  power  BLIND to lesional states: programme exclusion (pooled lesional - non-lesional mean levels), gate (|r_N| in
         non-lesional skin vs 200 matched companions), swap-null SD of Delta (10,000)          -> output/power/
  score  Delta, D_K, f = Delta / B, 2,000 patient bootstraps, companions, descriptive readouts. NOT before the power note.
  --check  score code path with lesional / non-lesional labels swapped at random within patient (no real value).

    python a487.py --stage power | score [--check]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A347_inflamed_skin/scripts"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a347 as M  # noqa: E402
from clocksync import paired as P  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, CLOCK_GENES, RESPONSIVE_GENES  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED = 487
N_SET, N_SWAP, N_BOOT = 200, 10_000, 2000
MAX_LFC, MIN_GENES = 1.0, 15
N_OUT = int(__import__("os").environ.get("A487_N_OUT", 40))  # deviation 1 (2026-12-14): 200
PROG = __import__("os").environ.get("A487_PROG", "wu")  # post hoc E6 (2026-12-14): "a488", the A488 pan-tissue programme
H = P.HOURS
WF14, CORE = M.WF14, M.READOUTS["core"]


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


def wrap(h):
    return (np.asarray(h, float) + 12.0) % 24.0 - 12.0


# ---- programmes and data -------------------------------------------------------------------------------------------------

def load():
    b = M.builder()
    data = M.pairs_all("psoriasis", b)
    means = b.gene_means()
    return data, {k: means[f"{k}|psoriasis"] for k in data}


def colmap(df):
    """canonical symbol -> column name of a series table."""
    out = {}
    for c in df.columns:
        out.setdefault(canonical(str(c)), c)
    return out


def level_lfc(data):
    """Pooled (pair-weighted) lesional - non-lesional mean log2 level per canonical gene (levels only, no phase)."""
    acc = {}
    for k, (case, ref, counts) in data.items():
        cm = colmap(case)
        genes = [c for c in cm.values() if c not in M.T.META and c not in ("condition", "sample", "dataset", "disease",
                                                                             "platform", "value_type", "n_replicates", "depth")]
        A, R = case[genes].apply(pd.to_numeric, errors="coerce"), ref[genes].apply(pd.to_numeric, errors="coerce")
        if counts:
            A = np.log2((A + 0.5).div(case.depth, axis=0))
            R = np.log2((R + 0.5).div(ref.depth, axis=0))
        d = (A.to_numpy(float) - R.to_numpy(float)).mean(0)
        for g, v in zip(genes, d):
            if np.isfinite(v):
                s = acc.setdefault(canonical(str(g)), [0.0, 0])
                s[0] += v * len(case)
                s[1] += len(case)
    return pd.Series({g: s / n for g, (s, n) in acc.items()})


def programme(fits: pd.DataFrame, lfc: pd.Series, n=N_OUT, q=0.05):
    excl = set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES)
    f = fits[(fits.q < q) & ~fits.gene.isin(excl)].sort_values("amp_log2", ascending=False).head(n).copy()
    f["lfc"] = f.gene.map(lfc)
    f["kept"] = f.lfc.abs().le(MAX_LFC)  # genes absent from every series (lfc NaN) are not kept
    return f


def a488_programme(lfc: pd.Series) -> pd.DataFrame:
    """A488 programme (GTEx genes rhythmic in >= 3 tissues, phase resultant >= 0.8; A487 E6), with the A487 level rule."""
    sys.path.insert(0, str(PAPER / "exploratory/A488_cancer_outputs/scripts"))
    import a488  # noqa: E402
    g = a488.programme()
    f = pd.DataFrame(dict(gene=g.gene, amp_log2=g.amp.to_numpy(float) / np.log(2), acrophase_h=g.acro_h.to_numpy(float)))
    f["lfc"] = f.gene.map(lfc)
    f["kept"] = f.lfc.abs().le(MAX_LFC)
    return f


def waveform(rows: pd.DataFrame, name):
    return Waveform(tuple(rows.gene), rows.amp_log2.to_numpy(float) * np.log(2),
                    rows.acrophase_h.to_numpy(float) * 2 * np.pi / 24, name=name)


def series_wf(wf: Waveform, case: pd.DataFrame):
    """The programme restricted to the genes of a series, in the series' column names (None if < MIN_GENES)."""
    cm = colmap(case)
    keep = [i for i, g in enumerate(wf.genes) if g in cm]
    if len(keep) < MIN_GENES:
        return None
    return Waveform(tuple(cm[wf.genes[i]] for i in keep), wf.amp[keep], wf.psi[keep], name=wf.name)


# ---- states and statistics -----------------------------------------------------------------------------------------------

def zstates(case, ref, counts, wf):
    """Complex states (lesional, non-lesional), not centred."""
    bL, _, bN, _ = P.cohort_states(case, ref, counts, wf)
    return bL[:, 0] + 1j * bL[:, 1], bN[:, 0] + 1j * bN[:, 1]


def rel(zo, zk):
    """Normalised cross-moment of centred states over persons (last axis)."""
    zo = zo - zo.mean(-1, keepdims=True)
    zk = zk - zk.mean(-1, keepdims=True)
    return np.sum(zo * np.conj(zk), -1) / np.sqrt(np.sum(abs(zo) ** 2, -1) * np.sum(abs(zk) ** 2, -1))


def apply_swap(zL, zN, F):
    return np.where(F, zN, zL), np.where(F, zL, zN)


def summary(S, n, F=None):
    """Delta, D_K, D_O [h] and |r_N| pooled over series. S[k] = dict(oL, oN, kL, kN); F[k] swap draws (draws x persons)."""
    cL = cN = cK = cO = 0
    for k, s in S.items():
        oL, oN, kL, kN = s["oL"], s["oN"], s["kL"], s["kN"]
        if F is not None:
            oL, oN = apply_swap(oL, oN, F[k])
            kL, kN = apply_swap(kL, kN, F[k])
        cL = cL + n[k] * rel(oL, kL)
        cN = cN + n[k] * rel(oN, kN)
        cK = cK + n[k] * rel(kL, kN)
        cO = cO + n[k] * rel(oL, oN)
    tot = sum(n.values())
    return dict(Delta=wrap(np.angle(cL / cN) * H), D_K=wrap(np.angle(cK) * H), D_O=wrap(np.angle(cO) * H),
                r_N=abs(cN) / tot, r_L=abs(cL) / tot)


def states_all(data, wf_out, wf_clock):
    S, n = {}, {}
    for k, (case, ref, counts) in data.items():
        w = series_wf(wf_out, case)
        if w is None:
            continue
        oL, oN = zstates(case, ref, counts, w)
        kL, kN = zstates(case, ref, counts, wf_clock)
        S[k], n[k] = dict(oL=oL, oN=oN, kL=kL, kN=kN), len(case)
    return S, n


def companion_states(data, means, wf_out, wf_clock, rng, n_set):
    """[set j] -> (S, n) of matched pseudo-output sets (O's amplitudes and phases on expression-matched genes)."""
    per = {}
    for k, (case, ref, counts) in data.items():
        w = series_wf(wf_out, case)
        if w is None:
            continue
        lm = means[k].reindex([c for c in means[k].index if c in case.columns]).dropna()
        keep = [i for i, g in enumerate(w.genes) if g in lm.index]  # companions match only genes with a mean
        w = Waveform(tuple(w.genes[i] for i in keep), w.amp[keep], w.psi[keep], name=w.name)
        per[k] = (P.pseudo_waveforms(lm, n_set, rng, w, "matched"), zstates(case, ref, counts, wf_clock))
    out = []
    for j in range(n_set):
        S, n = {}, {}
        for k, (ws, (kL, kN)) in per.items():
            case, ref, counts = data[k]
            oL, oN = zstates(case, ref, counts, ws[j])
            S[k], n[k] = dict(oL=oL, oN=oN, kL=kL, kN=kN), len(case)
        out.append((S, n))
    return out


def swap_draws(S, n_draw, seed):
    rng = np.random.default_rng(seed)
    return {k: rng.random((n_draw, len(s["oL"]))) < 0.5 for k, s in sorted(S.items())}


def nonlesional_gate(S, n, comps):
    """|r_N| of the programme and the companions' q95 (non-lesional skin only)."""
    def rN(S_, n_):
        c = sum(n_[k] * rel(s["oN"], s["kN"]) for k, s in S_.items())
        return abs(c) / sum(n_.values())
    obs = rN(S, n)
    cv = np.array([rN(*c) for c in comps])
    return obs, cv


# ---- stages --------------------------------------------------------------------------------------------------------------

def prepare():
    data, means = load()
    fits = pd.read_csv(OUT / "wu/fits_epidermis.csv")
    lfc = level_lfc(data)
    O = programme(fits, lfc) if PROG == "wu" else a488_programme(lfc)
    derm = programme(pd.read_csv(OUT / "wu/fits_dermis.csv"), lfc)
    prog = pd.read_csv(OUT / "wu/programmes.csv")
    G = prog[(prog.programme == "G") & (prog.q < 0.05)].copy()
    return data, means, O, derm, G


def stage_power(args):
    out = OUT / ("power" if N_OUT == 40 else f"power_n{N_OUT}")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    data, means, O, derm, G = prepare()
    O.to_csv(out / "programme_O.csv", index=False)
    derm.to_csv(out / "programme_dermis.csv", index=False)
    wfO = waveform(O[O.kept], "O")
    log(f"O: {int(O.kept.sum())} of {len(O)} genes kept (|lesional - non-lesional| <= {MAX_LFC} log2): "
        + ", ".join(O[~O.kept].gene.astype(str)) + " removed")
    rows = []
    for ro, wfK in (("14", WF14), ("core", CORE)):
        S, n = states_all(data, wfO, wfK)
        comps = companion_states(data, means, wfO, wfK, np.random.default_rng([SEED, 0]), N_SET)
        g_obs, g_c = nonlesional_gate(S, n, comps)
        F = swap_draws(S, N_SWAP, [SEED, 99])
        sw = summary(S, n, F)
        sd = float(np.sqrt(np.mean(sw["Delta"] ** 2)))
        sdk = float(np.sqrt(np.mean(sw["D_K"] ** 2)))
        rows.append(dict(readout=ro, series=len(S), pairs=sum(n.values()), genes_O=len(wfO.genes),
                         genes_per_series=";".join(f"{k}:{len(series_wf(wfO, data[k][0]).genes)}" for k in S),
                         gate_rN=g_obs, gate_comp_q95=float(np.quantile(g_c, 0.95)), gate_comp_median=float(np.median(g_c)),
                         gate_pass=bool(g_obs > np.quantile(g_c, 0.95)), sd_null_Delta_h=sd, mde_Delta_h=2.49 * sd,
                         sd_null_DK_h=sdk, decidable=bool(g_obs > np.quantile(g_c, 0.95) and sd <= 0.45)))
        log(f"{ro}: {rows[-1]}")
    pd.DataFrame(rows).to_csv(out / "power.csv", index=False)
    log(f"power done {(time.time() - t0) / 60:.1f} min")


def stage_score(args):
    out = OUT / ("check" if args.check else "score_a488" if PROG == "a488" else "score" if N_OUT == 40 else f"score_n{N_OUT}")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    data, means, O, derm, G = prepare()
    if args.check:
        data = M.smoke_swap(data, seed=SEED)
    n_set, n_boot = (20, 100) if args.check else (N_SET, N_BOOT)
    progs = {"O": waveform(O[O.kept], "O"), "dermis": waveform(derm[derm.kept], "dermis"), "G": waveform(G, "G")}
    rows, comp_rows, ser_rows = [], [], []
    for pname, wfO in progs.items():
        for ro, wfK in (("14", WF14), ("core", CORE)):
            if pname != "O" and ro == "core":
                continue
            S, n = states_all(data, wfO, wfK)
            if not S:
                continue
            obs = summary(S, n)
            rng = np.random.default_rng([SEED, 1, list(progs).index(pname), ro == "core"])
            bs = []
            for _ in range(n_boot):
                Sb = {}
                for k, s in S.items():
                    i = rng.integers(0, len(s["oL"]), len(s["oL"]))
                    Sb[k] = {kk: v[i] for kk, v in s.items()}
                bs.append(summary(Sb, n))
            bd = pd.DataFrame(bs)
            B = -obs["D_K"]
            # bootstrap intervals around the point estimate (circular-safe)
            dl = obs["Delta"] + wrap(bd.Delta - obs["Delta"])
            fb = dl / (-(obs["D_K"] + wrap(bd.D_K - obs["D_K"])))
            lo, hi = np.quantile(dl, [0.05, 0.95])
            r = dict(programme=pname, readout=ro, series=len(S), pairs=sum(n.values()), **obs, B=B, f=obs["Delta"] / B,
                     Delta_lo90=lo, Delta_hi90=hi, f_lo90=float(np.quantile(fb, 0.05)), f_hi90=float(np.quantile(fb, 0.95)),
                     DK_lo90=float(np.quantile(obs["D_K"] + wrap(bd.D_K - obs["D_K"]), 0.05)),
                     DK_hi90=float(np.quantile(obs["D_K"] + wrap(bd.D_K - obs["D_K"]), 0.95)))
            inc0, incB = lo <= 0 <= hi, lo <= B <= hi
            r["reading"] = ("follows lesion clock" if inc0 and not incB else "keeps body time" if incB and not inc0
                            else "partial" if not inc0 and not incB else "not decided")
            if pname == "O":
                comps = companion_states(data, means, wfO, wfK, np.random.default_rng([SEED, 0]), n_set)
                cs_ = pd.DataFrame([summary(*c) for c in comps])
                for col in ("Delta", "D_O", "r_N", "r_L"):
                    r[f"comp_{col}_median"] = float(np.median(cs_[col]))
                    r[f"comp_{col}_q05"], r[f"comp_{col}_q95"] = (float(x) for x in np.quantile(cs_[col], [0.05, 0.95]))
                comp_rows.append(cs_.assign(readout=ro))
                for k in S:
                    so = summary({k: S[k]}, {k: n[k]})
                    ser_rows.append(dict(readout=ro, series=k, pairs=n[k], **so))
            rows.append(r)
            log(f"{pname} {ro}: " + ", ".join(f"{a}={v:.3f}" if isinstance(v, float) else f"{a}={v}" for a, v in r.items()))
    pd.DataFrame(rows).to_csv(out / "tests.csv", index=False)
    if comp_rows:
        pd.concat(comp_rows).to_csv(out / "companions.csv", index=False)
    pd.DataFrame(ser_rows).to_csv(out / "per_series.csv", index=False)
    log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    (stage_power if args.stage == "power" else stage_score)(args)


if __name__ == "__main__":
    main()
