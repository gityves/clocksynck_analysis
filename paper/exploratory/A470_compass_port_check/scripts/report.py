"""A470 report: one row per example / control with the old value, the compass value and interval, and the registered
agreement verdict; every number is read from the compass output tables (output/<run>/) and the old output files.

Intervals: compass prints none for per-compartment contrasts (contrast run without bootstrap); those rows use
estimate +- 1.96 x the permutation-null SD (`sd_null_<axis>`), a proxy chosen after the first run (labelled).
Usage: python report.py  -> output/report.csv (aggregates only)
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from _inputs import OUT, PAPER

EXP = PAPER / "exploratory"
Z = 1.96


def table(run, name):
    f = OUT / run / f"{name}.csv"
    return pd.read_csv(f, index_col=0) if f.exists() else None


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def circ_corr(a, b):
    """Fisher-Lee circular correlation of two sets of angles given in hours."""
    x, y = np.asarray(a, float) * np.pi / 12, np.asarray(b, float) * np.pi / 12
    n = len(x)
    i, j = np.triu_indices(n, 1)
    num = np.sum(np.sin(x[i] - x[j]) * np.sin(y[i] - y[j]))
    den = np.sqrt(np.sum(np.sin(x[i] - x[j]) ** 2) * np.sum(np.sin(y[i] - y[j]) ** 2))
    return float(num / den)


def proxy(r, axis, est):
    sd = float(r[f"sd_null_{axis}"])
    return est - Z * sd, est + Z * sd


ROWS = []


def row(ex, readout, old, value, lo=np.nan, hi=np.nan, interval="", call="", agrees="", note=""):
    ROWS.append(dict(example=ex, readout=readout, old=old, compass=value, lo=lo, hi=hi, interval=interval, call=call,
                     agrees=agrees, note=note))


def c1():
    c = table("c1_manella_blko", "comparison")
    if c is None:
        return
    r = c.loc["Liver"]
    lo, hi = proxy(r, "coupling", r.d_star)
    ok = lo <= -0.287 <= hi and r.call_coupling == "down"
    row("C1", "Liver d* (BLKO vs AlbCre)", -0.287, r.d_star, lo, hi, "proxy", r.manifestation, "yes" if ok else "no",
        "13 clock genes (CLOCK absent in Lung); old 12 genes, keep-failing variant -0.325")
    f = table("c1_manella_blko_free", "comparison")
    for k in ("WAT", "Lung"):
        txt = "not read with two anchors (no leave-one-out host)"
        if f is not None:
            q = f.loc[k]
            lo, hi = proxy(q, "coupling", q.d_star)
            txt += f"; free host: d* {q.d_star:+.3f} [{lo:+.3f}, {hi:+.3f}], call '{q.manifestation}'"
        row("C1", f"{k} not called (companion)", {"WAT": -0.009, "Lung": 0.019}[k], np.nan, call=txt,
            agrees="not testable")


def c2():
    c = table("c2_xin_drf", "comparison")
    if c is None:
        return
    r = c.loc["liver"]
    lo, hi = proxy(r, "offset", r.offset_diff_h)
    ok = lo <= 8.82 <= hi and isinstance(r.call_offset, str) and r.call_offset in ("up", "down")
    row("C2", "liver offset change NRF -> DRF (h)", 8.82, r.offset_diff_h, lo, hi, "proxy", r.manifestation,
        "yes" if ok else "no", "old timed 9.22 h")
    old = pd.read_csv(EXP / "A111_feeding_controls/output/a111_h111_1.csv")
    old = old[old.dataset == "xin2021"].iloc[0]
    ts = ["VAT", "heart", "kidney", "liver"]
    r_t = circ_corr(c.loc[ts, "offset_diff_h"], [old[f"timed_{t}"] for t in ts])
    row("C2", "circular r, compass offset changes vs timed (4 tissues)", round(float(old.r_fl), 4), r_t,
        note="reported, not gating; old = untimed vs timed")


def c3():
    rd = table("c3_working_hours", "reading")
    if rd is None:
        return
    import sys
    sys.path.insert(0, str(PAPER))
    from common.benchmark import evaluate as ev
    truth = pd.read_csv(EXP / "A123_working_hours/output/truth_i.csv", index_col=0)
    est = pd.DataFrame({"amplitude": rd.rel_amplitude, "offset_h": rd.offset_h})
    te = ev.tissue_errors(est, truth)
    r = ev.circ_corr(te.offset_h, te.offset_h_true)
    rng = np.random.default_rng(0)
    b = [ev.circ_corr(te.offset_h.to_numpy()[i], te.offset_h_true.to_numpy()[i])
         for i in (rng.integers(0, len(te), len(te)) for _ in range(1000))]
    row("C3", f"circular r of offsets vs A123 truth (i), {len(te)} tissues", 0.945, r, np.nanquantile(b, .025),
        np.nanquantile(b, .975), "tissue bootstrap (A123 form)", "", "yes" if r >= 0.895 else "no",
        f"median |offset error| {te.offset_err_h.abs().median():.2f} h (old 0.35); log2 amplitude r "
        f"{np.corrcoef(te.log2_amp, te.log2_amp_true)[0, 1]:.3f} (old 0.976)")


def e1(run="e1_icu", tag=""):
    b = table(run, "body")
    c = table(run, "comparison")
    if b is None:
        return
    s = b.loc["shared rhythm"]
    lo, hi = s.get("lo", np.nan), s.get("hi", np.nan)
    called = s.verdict.startswith("quieter")
    row("E1" + tag, "body shared rhythm, log ventilated / fast (a)", -0.625, s.estimate, lo, hi, "compass",
        s.verdict, "yes" if (called and lo <= -0.625 <= hi) else "no",
        f"interval contains -0.625: {lo <= -0.625 <= hi}")
    n = b.loc["own noise"]
    row("E1" + tag, "body own noise not called (b)", "kappa -0.054", n.estimate, n.get("lo"), n.get("hi"), "compass",
        n.verdict, "yes" if not (str(n.verdict).startswith(("noisier", "steadier"))) else "no")
    bad = [k for k, r in c.iterrows() if str(r.call_volume) == "up" or str(r.call_noise) == "up"]
    q = [k for k, r in c.iterrows() if str(r.call_volume) == "down"]
    row("E1" + tag, "(c) no organ louder or noisier", "none", f"{len(bad)} of {len(c)}", call=f"quieter: {q}",
        agrees="yes" if not bad else "no", note=f"louder / noisier: {bad}")
    if "body amplitude (timed)" in b.index:
        t = b.loc["body amplitude (timed)"]
        row("E1" + tag, "timed body amplitude (reported)", "lower", t.estimate, t.get("lo"), t.get("hi"), "compass",
            t.verdict)


def e2a():
    design = pd.read_csv(EXP / "A281_lymphocyte_clock/output/design.csv").dropna(subset=["pair_lymphocyte"])
    n_shaped, n_read, lines, bounds_ok = 0, 0, [], True
    stroma = []
    for _, d in design.iterrows():
        p = table(f"e2a_{d.atlas}", "pattern")
        if p is None or d.pair_lymphocyte not in p.index:
            lines.append(f"{d.atlas}: not run")
            continue
        r = p.loc[d.pair_lymphocyte]
        n_read += 1
        shaped = r.pattern == "clock-shaped" and bool(r.get("beats_gene_sets", False))
        n_shaped += shaped
        if r.pattern != "clock-shaped":
            bounds_ok &= isinstance(r.bound_text, str) and len(r.bound_text) > 0
        lines.append(f"{d.pair_lymphocyte} C {r.C:.2f} ({r.pattern}{', beats gene sets' if shaped else ''})")
        if d.pair_stromal in p.index:
            stroma.append(p.loc[d.pair_stromal].pattern == "clock-shaped" and bool(p.loc[d.pair_stromal].beats_gene_sets))
    row("E2a", f"pair lymphocytes clock-shaped above gene sets (of {n_read} read)", "2 of 9 (p < 0.05)",
        n_shaped, call="; ".join(lines), agrees=("yes" if n_shaped <= 2 and bounds_ok else "no") if n_read == 9
        else "incomplete", note=f"stromal pair compartment clock-shaped above gene sets in {sum(stroma)} of {len(stroma)}")


def e2b():
    p = table("e2b_fetal", "pattern")
    if p is None:
        return
    want = {"heart": False, "lung": True, "liver": True}
    old = {"heart": 0.032, "lung": 0.530, "liver": 0.583}
    for k, shaped in want.items():
        if k not in p.index:
            row("E2b", f"{k} pattern", old[k], np.nan, agrees="not read")
            continue
        r = p.loc[k]
        got = r.pattern == "clock-shaped"
        row("E2b", f"{k} {'clock-shaped' if shaped else 'not detected'}", f"C {old[k]}", r.C, call=f"{r.pattern}; "
            f"n {r.n}; beats gene sets {r.get('beats_gene_sets')}", agrees="yes" if got == shaped else "no",
            note=str(r.bound_text) if not got else "")


def e3():
    rows = []
    for d in sorted(OUT.glob("e3_*")):
        if d.name in ("e3_frames", "e3_one_anchor") or not (d / "pattern.csv").exists():
            continue
        c = d.name[3:]
        p = pd.read_csv(d / "pattern.csv", index_col=0)
        rd = table(d.name, "reading")
        m = p.loc["tumour:malignant"] if "tumour:malignant" in p.index else None
        f = p.loc["tumour:fibroblast"] if "tumour:fibroblast" in p.index else None
        det = bool(rd.loc["tumour:malignant", "detached"]) if rd is not None and "detached" in rd else None
        rows.append(dict(cancer=c, n=m.n if m is not None else np.nan, C_mal=m.C if m is not None else np.nan,
                         shaped=(m is not None and m.pattern == "clock-shaped" and bool(m.beats_gene_sets)),
                         n_fib=f.n if f is not None else np.nan, C_fib=f.C if f is not None else np.nan,
                         gate=rd is not None, detached=det,
                         c_hi=rd.loc["tumour:malignant", "coupling_hi"] if rd is not None else np.nan))
    if not rows:
        return
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "e3_per_cancer.csv", index=False)
    rng = np.random.default_rng(0)

    def pooled(cn, wn):
        x = t.dropna(subset=[cn, wn])
        est = np.average(x[cn], weights=x[wn])
        b = [np.average(x[cn].to_numpy()[i], weights=x[wn].to_numpy()[i])
             for i in (rng.integers(0, len(x), len(x)) for _ in range(2000))]
        return est, np.quantile(b, .025), np.quantile(b, .975), len(x), int(x[wn].sum())
    em, lm, hm, km, nm = pooled("C_mal", "n")
    ef, lf, hf, kf, nf = pooled("C_fib", "n_fib")
    row("E3", f"(a) pooled C cancer cells ({km} cancers, {nm} patients)", 0.432, em, lm, hm,
        "proxy: patient-weighted mean of per-cancer C, cancers resampled", f"fibroblasts {ef:.3f} [{lf:.3f}, {hf:.3f}] "
        f"({kf} cancers, {nf})", "yes" if (lm <= 0.432 <= hm and em < ef) else "no",
        "old fibroblasts 0.806; on-disk A441 after dedup 0.424 / 0.807")
    sh = t[t.shaped & (t.cancer != "LUAD")]
    nd = int(sh.detached.fillna(False).astype(bool).sum())
    row("E3", "(b) detached outside LUAD (of clock-shaped above gene sets)", "z2 near 0 outside LUAD",
        f"{nd} of {len(sh)}", call="; ".join(f"{r.cancer}: c_hi {r.c_hi:.2f}{' detached' if r.detached else ''}"
                                             for r in t.itertuples() if r.cancer != "LUAD"),
        agrees="yes" if len(sh) and nd > len(sh) / 2 else "no",
        note=f"{len(t[t.cancer != 'LUAD'])} non-LUAD cancers run; clock-shaped above gene sets in {len(sh)}")
    lu = t[t.cancer == "LUAD"]
    if len(lu):
        r = lu.iloc[0]
        row("E3", "(c) LUAD not detached", "aligned", f"detached {r.detached}", call=f"c_hi {r.c_hi:.2f}; C {r.C_mal:.2f}",
            agrees="yes" if not r.detached else "no")


def e4():
    p = table("e4_psoriasis_gse154200", "pairs")
    if p is None:
        return
    r = p.iloc[0]
    from scipy.stats import norm
    se = abs(r.offset_core_h) / norm.isf(r.p_offset_core / 2)
    lo, hi = r.offset_core_h - Z * se, r.offset_core_h + Z * se
    row("E4", "core-loop paired offset, lesional - nonlesional (h)", -1.00, r.offset_core_h, lo, hi,
        "proxy: Wald from the printed p", r.offset_verdict, "yes" if (lo <= -1.0 <= hi and hi < 0) else "no",
        f"14 genes {r.offset_h:+.3f} [{r.offset_lo:+.3f}, {r.offset_hi:+.3f}] (old -1.453), beats gene sets "
        f"{r.offset_beats_gene_sets}")


def c4():
    old = pd.read_csv(EXP / "A273_pairwise_offset_truth/output/pairs.csv")
    old = pd.concat([old, pd.read_csv(EXP / "A279_aorta_pairwise_truth/output/pairs.csv")])
    runs = {"C-DC": "c4_colon_C-DC", "R-DC": "c4_colon_R-DC", "aligned": "c4_aorta_aligned"}
    for scope, arms in (("colon (A273 primary)", ["C-DC", "R-DC"]), ("aorta (A279 aligned)", ["aligned"])):
        err, tim, n = [], [], 0
        for arm in arms:
            t = table(runs[arm], "timed")
            if t is None:
                continue
            for r in old[(old.arm == arm) & old.rhythmic.astype(bool)].itertuples():
                if r.a in t.index and r.b in t.index:
                    u = wrap(t.loc[r.a, "offset_untimed_h"] - t.loc[r.b, "offset_untimed_h"])
                    v = wrap(t.loc[r.a, "offset_timed_h"] - t.loc[r.b, "offset_timed_h"])
                    err.append(wrap(u - v))
                    tim.append(v)
        if not err:
            continue
        err, tim = np.array(err), np.array(tim)
        unt = tim + err
        slope = float(np.polyfit(tim, unt, 1)[0])
        med = float(np.median(np.abs(err)))
        oldv = {"colon (A273 primary)": "0.31 h / 1.005", "aorta (A279 aligned)": "0.30 h / 1.04"}[scope]
        row("C4", f"{scope}: median |pair error| / slope ({len(err)} pairs)", oldv, f"{med:.2f} h / {slope:.3f}",
            agrees="yes" if (med <= 0.60 and 0.8 <= slope <= 1.25) else "no",
            note="compass untimed vs compass timed offsets (same data)")


def e5():
    for cond in ("t2d", "obese", "htn", "ihd", "copd", "depression", "smoking"):
        c, b = table(f"e5_{cond}", "comparison"), table(f"e5_{cond}", "body")
        if c is None:
            if cond not in ("t2d", "obese"):
                row("E5", f"{cond}: steady", "steady (A233 / A450)", np.nan, agrees="not run (machine time)")
            continue
        st = pd.read_csv(OUT / f"e5_{cond}" / "comparison.csv", index_col=0)
        decl = [k for k in st.index if str(st.loc[k, "tier"]).startswith("confirm")]
        calls = {k: r.manifestation for k, r in st.iterrows() if isinstance(r.manifestation, str) and r.manifestation
                 not in ("undecided", "steady", "") and k in decl}
        bc = {k: v for k, v in b.verdict.items() if str(v).startswith(("quieter", "louder", "noisier", "steadier",
                                                                       "less coupled", "more coupled", "reordered",
                                                                       "reorganized"))}
        steady = [k for k in decl if st.loc[k, "manifestation"] == "steady"]
        if cond == "obese":
            ok = len(steady) < len(decl)
            row("E5", "obese: not steady in every module tissue", "not equivalent after A450", f"steady in "
                f"{len(steady)} of {len(decl)} module tissues", call=f"module calls {calls}; body calls {bc}",
                agrees="yes" if ok else "no", note=f"module d*: " + ", ".join(
                    f"{k} {st.loc[k, 'd_star']:+.2f}" for k in decl))
        else:
            row("E5", f"{cond}: no module or body call", "steady (A164 / A450)", f"{len(calls)} module, {len(bc)} body "
                "calls", call=f"module calls {calls}; body calls {bc}; steady {len(steady)} of {len(decl)}",
                agrees="yes" if not calls and not bc else "no", note="module d*: " + ", ".join(
                    f"{k} {st.loc[k, 'd_star']:+.2f}" for k in decl))


def e6():
    b = table("e6_brain_death", "body")
    if b is None:
        return
    r = b.loc["order vs fast (D_rho)"] if "order vs fast (D_rho)" in b.index else None
    row("E6", "D_rho organ donors vs ventilated (descriptive)", 0.621, r.estimate if r is not None else np.nan,
        call=str(r.verdict) if r is not None else "", agrees="reported",
        note="arrangement between the arms: " + str(b.verdict.get("arrangement", "")))


def main():
    c1(), c2(), c3(), e1()
    if (OUT / "e1_icu_untimed").exists():
        e1("e1_icu_untimed", " untimed")
    e2a(), e2b(), e3(), e4(), c4(), e5(), e6()
    out = pd.DataFrame(ROWS)
    out.to_csv(OUT / "report.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 70):
        print(out.round(3).to_string())


if __name__ == "__main__":
    main()
