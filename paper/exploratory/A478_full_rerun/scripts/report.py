"""A478 report, from output files only (aggregates; GTEx tables stay in the git-ignored output/).

One row per registered readout: the original value (pre-compass analysis), the earlier compass value (A475 where A475
reran or ported the row, else A470; fast mode, refit gene-set control), the A478 value (paper mode, moments control),
the registered agreement and, for a disagreement, the cause assigned in `causes.csv` (row, readout prefix, cause,
evidence; written after the triage runs, never typed numbers: evidence names its file).

    python report.py            -> output/report.csv, output/e3_per_cancer.csv, output/lesion_pool.csv, ...
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "output"
EXP = HERE.parents[1]
PAPER = HERE.parents[2]
A470 = EXP / "A470_compass_port_check/output"
A475 = EXP / "A475_compass_port_followup/output"
sys.path.insert(0, str(PAPER))

OLD470 = pd.read_csv(A470 / "report.csv")
OLD475 = pd.read_csv(A475 / "report.csv")
REG = pd.read_csv(A475 / "regression_candidates.csv")
CALLS = ("quieter", "louder", "noisier", "steadier", "less coupled", "more coupled", "shifted", "reordered",
         "reorganized")
ROWS = []


def table(run, name, base=OUT):
    f = base / run / f"{name}.csv"
    return pd.read_csv(f, index_col=0) if f.exists() else None


def shared(run, base=OUT):
    f = base / run / "shared.csv"
    return pd.read_csv(f, header=None, index_col=0, keep_default_na=False)[1] if f.exists() else None


def settings(run):
    f = OUT / run / "settings.json"
    return json.loads(f.read_text()) if f.exists() else {}


def old(src, item, readout_start, col="compass"):
    """The earlier compass value (or `col`) of the A470 / A475 report row whose readout starts with `readout_start`."""
    if src == 470:
        t = OLD470[(OLD470.example == item) & OLD470.readout.astype(str).str.startswith(readout_start)]
    else:
        t = OLD475[(OLD475.item == item) & OLD475.readout.astype(str).str.startswith(readout_start)]
    return t.iloc[0][col] if len(t) else np.nan


def row(r, readout, original, old_v, new, lo=np.nan, hi=np.nan, call_old="", call_new="", agrees="", note="",
        source=""):
    ROWS.append(dict(row=r, readout=readout, original=original, old=old_v, old_source=source, new=new, lo=lo, hi=hi,
                     call_old=call_old, call_new=call_new, agrees=agrees, note=note))


def yn(ok):
    return "yes" if ok else "no"


def word(v):
    """First verdict word of a compass verdict / manifestation (the part before any parenthesis or ':')."""
    s = str(v).split("(")[0].split(":")[0].strip()
    return s if s not in ("nan", "") else "none"


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def circ_sd(x):
    x = pd.Series(wrap(x)).dropna()
    c = np.angle(np.exp(2j * np.pi * x / 24).mean()) * 24 / (2 * np.pi)
    return float(pd.Series(wrap(x - c)).std())


# ---- positive controls ---------------------------------------------------------------------------------------------
def c1():
    c = table("c1_manella_blko", "comparison")
    if c is None:
        return row("C1", "Liver d* (BLKO vs AlbCre)", -0.287, old(470, "C1", "Liver d*"), np.nan, agrees="pending")
    r = c.loc["Liver"]
    lo, hi = (r.d_star_lo, r.d_star_hi) if "d_star_lo" in c else (r.d_star - 1.96 * r.sd_null_coupling,
                                                                  r.d_star + 1.96 * r.sd_null_coupling)
    ok = lo <= -0.287 <= hi and r.call_coupling == "down" and str(r.manifestation).startswith("less coupled")
    row("C1", "Liver d* (BLKO vs AlbCre) [positive control: less coupled]", -0.287, old(470, "C1", "Liver d*"),
        r.d_star, lo, hi, old(470, "C1", "Liver d*", "call"), r.manifestation, yn(ok), source="A470")
    f = table("c1_manella_blko_free", "comparison")
    for k in ("WAT", "Lung"):
        if f is not None and k in f.index:
            q = f.loc[k]
            row("C1", f"{k} (free host, reported)", {"WAT": -0.009, "Lung": 0.019}[k], np.nan, q.d_star,
                q.get("d_star_lo", np.nan), q.get("d_star_hi", np.nan), old(470, "C1", f"{k} not called", "call"),
                q.manifestation, "reported", source="A470")


def c3():
    rd = table("c3_working_hours", "reading")
    if rd is None:
        return row("C3", "circular r vs A123 truth (i)", 0.945, old(475, "C3", "circular r"), np.nan, agrees="pending")
    from common.benchmark import evaluate as ev
    truth = pd.read_csv(EXP / "A123_working_hours/output/truth_i.csv", index_col=0)
    te = ev.tissue_errors(pd.DataFrame({"amplitude": rd.rel_amplitude, "offset_h": rd.offset_h}), truth)
    r = ev.circ_corr(te.offset_h, te.offset_h_true)
    ra = float(np.corrcoef(te.log2_amp, te.log2_amp_true)[0, 1])
    rng = np.random.default_rng(0)
    b = [ev.circ_corr(te.offset_h.to_numpy()[i], te.offset_h_true.to_numpy()[i])
         for i in (rng.integers(0, len(te), len(te)) for _ in range(1000))]
    old_note = str(old(475, "C3", "circular r", "note"))
    row("C3", f"circular r of offsets vs A123 truth (i), {len(te)} tissues [positive control >= 0.9]", 0.945,
        old(475, "C3", "circular r"), r, np.nanquantile(b, .025), np.nanquantile(b, .975), agrees=yn(r >= 0.9),
        note=f"A470 rule r >= 0.895: {r >= 0.895}; median |offset error| {te.offset_err_h.abs().median():.2f} h",
        source="A475")
    row("C3", "Pearson r of log2 amplitudes vs A123 truth [positive control >= 0.9]", 0.976,
        old_note.split("log2 amplitude r ")[1].split(" ")[0] if "log2 amplitude r " in old_note else np.nan, ra,
        agrees=yn(ra >= 0.9), note=f"anchors {int(table('c3_working_hours', 'anchors').anchor.sum())}", source="A475")


def e1():
    b, c = table("e1_icu_timed", "body"), table("e1_icu_timed", "comparison")
    if b is None:
        return row("E1", "body shared rhythm", -0.625, old(475, "E1 timed", "(a)"), np.nan, agrees="pending")
    s = b.loc["shared rhythm"]
    ok = word(s.verdict) == "quieter" and s.lo <= -0.625 <= s.hi
    row("E1", "(a) body shared rhythm, log ventilated / fast [positive control: quieter]", -0.625,
        old(475, "E1 timed", "(a)"), s.estimate, s.lo, s.hi, old(475, "E1 timed", "(a)", "call"), s.verdict, yn(ok),
        note=f"Holm {s.p_holm:.3g}; timed row: {str(b.verdict.get('body amplitude (timed)', ''))[:160]}",
        source="A475")
    n = b.loc["own noise"]
    row("E1", "(b) body own noise not called", "kappa -0.054", old(475, "E1 timed", "(b)"), n.estimate, n.lo, n.hi,
        old(475, "E1 timed", "(b)", "call"), n.verdict, yn(word(n.verdict) not in ("noisier", "steadier")),
        source="A475")
    bad = [k for k, r in c.iterrows() if str(r.call_volume) == "up" or str(r.call_noise) == "up"]
    q = [k for k, r in c.iterrows() if str(r.call_volume) == "down"]
    row("E1", "(c) no organ louder or noisier", "none", old(475, "E1 timed", "(c)"), f"{len(bad)} of {len(c)}",
        call_old=old(475, "E1 timed", "(c)", "call"), call_new=f"quieter: {q}", agrees=yn(not bad), source="A475")
    for k in ("coupling (d*)", "offsets (joint)"):
        if k in b.index:
            row("E1", f"body {k} (reported)", "", np.nan, b.loc[k, "estimate"], b.loc[k, "lo"], b.loc[k, "hi"],
                call_new=b.loc[k, "verdict"], agrees="reported")
    bc = table("e1_icu_timed_cal02", "body")
    if bc is not None:  # the registered caliper companion (SMD > 0.1 after default matching)
        x = bc.loc["shared rhythm"]
        row("E1", "(a) caliper 0.2 companion: body shared rhythm", "", s.estimate, x.estimate, x.lo, x.hi,
            call_old=s.verdict, call_new=x.verdict, agrees="reported",
            note=f"p {x.p:.3g}; detectable {x.mde:.2f} (default {s.mde:.2f}); "
                 f"n matched {settings('e1_icu_timed_cal02').get('n_matched', '')}")
    balance("e1_icu_timed", "E1")


# ---- matching ----------------------------------------------------------------------------------------------------
def balance(run, r, cal_word=None):
    """Balance after matching (settings['balance']: covariate -> (before, after)); the caliper companion if run."""
    bal = settings(run).get("balance")
    if not bal:
        return
    worst = max(bal.items(), key=lambda kv: abs(kv[1][1]))
    over = {k: v[1] for k, v in bal.items() if abs(v[1]) > 0.1}
    cal = settings(run + "_cal02").get("balance")
    note = f"SMD before -> after: " + ", ".join(f"{k} {v[0]:+.2f} -> {v[1]:+.2f}" for k, v in bal.items())
    if cal:
        note += "; caliper 0.2: " + ", ".join(f"{k} {v[1]:+.2f}" for k, v in cal.items())
    row(r, "balance after matching (SMD > 0.1 triggers the caliper rerun)", "", np.nan, f"max |SMD| {worst[1][1]:+.2f} "
        f"({worst[0]})", call_new="unbalanced: " + ", ".join(over) if over else "balanced",
        agrees="caliper run " + ("done" if cal else "needed") if over else "n/a", note=note)


# ---- C2, C4, E2a, E2b, E3, E4, E5, E6 ------------------------------------------------------------------------------
def c2():
    c = table("c2_xin_drf", "comparison")
    if c is None:
        return row("C2", "liver offset change", 8.82, old(470, "C2", "liver"), np.nan, agrees="pending")
    r = c.loc["liver"]
    lo, hi = (r.offset_diff_h_lo, r.offset_diff_h_hi) if "offset_diff_h_lo" in c else (np.nan, np.nan)
    inside = lo <= 8.82 <= hi if np.isfinite(lo) else False
    ok = inside and str(r.call_offset) in ("up", "down")
    row("C2", "liver offset change NRF -> DRF (h)", 8.82, old(470, "C2", "liver"), r.offset_diff_h, lo, hi,
        old(470, "C2", "liver", "call"), r.manifestation, yn(ok), source="A470")


def c4():
    old_p = pd.concat([pd.read_csv(EXP / "A273_pairwise_offset_truth/output/pairs.csv"),
                       pd.read_csv(EXP / "A279_aorta_pairwise_truth/output/pairs.csv")])
    runs = {"C-DC": "c4_colon_C-DC", "R-DC": "c4_colon_R-DC", "aligned": "c4_aorta_aligned"}
    for scope, arms in (("colon (A273 primary)", ["C-DC", "R-DC"]), ("aorta (A279 aligned)", ["aligned"])):
        err, tim = [], []
        for arm in arms:
            t = table(runs[arm], "timed")
            if t is None:
                continue
            for r in old_p[(old_p.arm == arm) & old_p.rhythmic.astype(bool)].itertuples():
                if r.a in t.index and r.b in t.index:
                    u = wrap(t.loc[r.a, "offset_untimed_h"] - t.loc[r.b, "offset_untimed_h"])
                    v = wrap(t.loc[r.a, "offset_timed_h"] - t.loc[r.b, "offset_timed_h"])
                    err.append(wrap(u - v))
                    tim.append(v)
        o = old(470, "C4", scope.split(" (")[0])
        if not err:
            row("C4", scope, "", o, np.nan, agrees="pending", source="A470")
            continue
        err, tim = np.array(err), np.array(tim)
        slope = float(np.polyfit(tim, tim + err, 1)[0])
        med = float(np.median(np.abs(err)))
        row("C4", f"{scope}: median |pair error| / slope ({len(err)} pairs)", "", o, f"{med:.2f} h / {slope:.3f}",
            agrees=yn(med <= 0.60 and 0.8 <= slope <= 1.25), source="A470")


def e2a():
    design = pd.read_csv(EXP / "A281_lymphocyte_clock/output/design.csv").dropna(subset=["pair_lymphocyte"])
    old_call = str(old(470, "E2a", "pair lymphocytes", "call"))
    old_words = {s.split(" C ")[0].strip(): s.split("(")[1].rstrip(")").split(",")[0] for s in old_call.split("; ")
                 if " C " in s and "(" in s}
    n_shaped, n_read, lines, bounds_ok, same = 0, 0, [], True, 0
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
        key = (d.pair_lymphocyte if ":" in d.pair_lymphocyte  # the compartment already names its tissue
               else f"{ATLAS_TISSUE.get(d.atlas, d.atlas)}:{d.pair_lymphocyte}")
        same += old_words.get(key) == r.pattern
        lines.append(f"{key} C {r.C:.2f} ({r.pattern}{', beats gene sets' if shaped else ''})")
    ok = n_read == 9 and n_shaped <= 2 and bounds_ok and same == n_read
    row("E2a", f"pair lymphocytes clock-shaped above gene sets (of {n_read} read)", "2 of 9 (p < 0.05)",
        old(470, "E2a", "pair lymphocytes"), n_shaped, call_old=old_call, call_new="; ".join(lines),
        agrees=yn(ok) if n_read == 9 else "incomplete",
        note=f"same pattern word as A470 in {same} of {n_read}; bounds printed for every not detected: {bounds_ok}",
        source="A470")


ATLAS_TISSUE = {"lung_hlca": "lung", "heart": "heart", "organ_breast": "breast", "organ_colon": "colon",
                "organ_optic_nerve": "optic_nerve", "kong_ileum": "ileum", "kong_colon": "colon",
                "ibd_ileum": "ileum", "ibd_rectum": "rectum"}


def e2b():
    p = table("e2b_fetal", "pattern")
    want, orig = {"heart": False, "lung": True, "liver": True}, {"heart": 0.032, "lung": 0.530, "liver": 0.583}
    for k, shaped in want.items():
        if p is None or k not in p.index:
            row("E2b", f"{k} pattern", orig[k], old(470, "E2b", k), np.nan, agrees="pending", source="A470")
            continue
        r = p.loc[k]
        row("E2b", f"{k} {'clock-shaped' if shaped else 'not detected'}", orig[k], old(470, "E2b", k), r.C,
            call_old=old(470, "E2b", k, "call"), call_new=f"{r.pattern}; n {r.n}; beats gene sets "
            f"{r.get('beats_gene_sets')}", agrees=yn((r.pattern == "clock-shaped") == shaped), source="A470")


def e3_table():
    rows = []
    for d in sorted(OUT.glob("e3_*")):
        if not (d / "pattern.csv").exists():
            continue
        p, rd = pd.read_csv(d / "pattern.csv", index_col=0), table(d.name, "reading")
        m = p.loc["tumour:malignant"] if "tumour:malignant" in p.index else None
        f = p.loc["tumour:fibroblast"] if "tumour:fibroblast" in p.index else None
        ok = rd is not None and "tumour:malignant" in rd.index
        rows.append(dict(cancer=d.name[3:], n=m.n if m is not None else np.nan, C_mal=m.C if m is not None else np.nan,
                         shaped=bool(m is not None and m.pattern == "clock-shaped" and bool(m.beats_gene_sets)),
                         n_fib=f.n if f is not None else np.nan, C_fib=f.C if f is not None else np.nan,
                         detached=bool(rd.loc["tumour:malignant", "detached"]) if ok and "detached" in rd else None,
                         c_hi=rd.loc["tumour:malignant", "coupling_hi"] if ok else np.nan))
    t = pd.DataFrame(rows)
    if len(t):
        o = pd.read_csv(A470 / "e3_per_cancer.csv")[["cancer", "C_mal", "shaped", "detached", "c_hi"]]
        t = t.merge(o.add_suffix("_a470").rename(columns={"cancer_a470": "cancer"}), on="cancer", how="left")
        t.to_csv(OUT / "e3_per_cancer.csv", index=False)
    return t


def e3():
    t = e3_table()
    if not len(t):
        return row("E3", "(a) pooled C cancer cells", 0.432, old(470, "E3", "(a)"), np.nan, agrees="pending")
    rng = np.random.default_rng(0)

    def pooled(cn, wn):
        x = t.dropna(subset=[cn, wn])
        est = np.average(x[cn], weights=x[wn])
        b = [np.average(x[cn].to_numpy()[i], weights=x[wn].to_numpy()[i])
             for i in (rng.integers(0, len(x), len(x)) for _ in range(2000))]
        return est, np.quantile(b, .025), np.quantile(b, .975), len(x), int(x[wn].sum())
    em, lm, hm, km, nm = pooled("C_mal", "n")
    ef, lf, hf, kf, nf = pooled("C_fib", "n_fib")
    row("E3", f"(a) pooled C cancer cells ({km} cancers, {nm} patients)", 0.432, old(470, "E3", "(a)"), em, lm, hm,
        call_new=f"fibroblasts {ef:.3f} [{lf:.3f}, {hf:.3f}] ({kf} cancers, {nf})",
        agrees=yn(lm <= 0.432 <= hm and em < ef), source="A470")
    nl = t[t.cancer != "LUAD"]
    sh = nl[nl.shaped]
    same = [(r.cancer, r.detached, r.detached_a470) for r in nl.itertuples()
            if bool(r.shaped) and bool(r.detached) != bool(r.detached_a470)]
    row("E3", "(b) detached outside LUAD (of clock-shaped above gene sets)", "z2 near 0 outside LUAD",
        old(470, "E3", "(b)"), f"{int(sh.detached.fillna(False).astype(bool).sum())} of {len(sh)}",
        call_new="; ".join(f"{r.cancer}: c_hi {r.c_hi:.2f}{' detached' if r.detached else ''}"
                           f"{' (shaped)' if r.shaped else ''}" for r in nl.itertuples()),
        agrees=yn(not same and sorted(sh.cancer) == sorted(nl[nl.shaped_a470.fillna(False).astype(bool)].cancer)),
        note=f"detached word differs: {same}; clock-shaped above gene sets now {sorted(sh.cancer)}, A470 "
             f"{sorted(nl[nl.shaped_a470.fillna(False).astype(bool)].cancer)}", source="A470")
    lu = t[t.cancer == "LUAD"]
    if len(lu):
        r = lu.iloc[0]
        row("E3", "(c) LUAD not detached", "aligned", old(470, "E3", "(c)"), f"detached {r.detached}",
            call_new=f"c_hi {r.c_hi:.2f}; C {r.C_mal:.2f}", agrees=yn(not r.detached), source="A470")


def e4():
    p = table("e4_psoriasis_gse154200", "pairs")
    if p is None:
        return row("E4", "core paired offset", -1.0, old(470, "E4", "core"), np.nan, agrees="pending")
    r = p.iloc[0]
    lo, hi = r.offset_core_lo, r.offset_core_hi
    row("E4", "core-loop paired offset, lesional - nonlesional (h)", -1.00, old(470, "E4", "core"), r.offset_core_h,
        lo, hi, old(470, "E4", "core", "call"), r.offset_verdict, yn(lo <= -1.0 <= hi and hi < 0),
        note=f"14 genes {r.offset_h:+.3f} [{r.offset_lo:+.3f}, {r.offset_hi:+.3f}], beats gene sets "
             f"{r.offset_beats_gene_sets}", source="A470")


def e5_words(run, base):
    st, b = table(run, "comparison", base), table(run, "body", base)
    if st is None:
        return None, None, None
    decl = [k for k in st.index if str(st.loc[k, "tier"]).startswith("confirm")]
    return st, {k: word(st.loc[k, "manifestation"]) for k in decl}, {k: word(v) for k, v in b.verdict.items()}


def e5():
    for cond in ("t2d", "obese", "htn", "ihd", "copd", "depression", "smoking"):
        run = f"e5_{cond}"
        st, mod, body = e5_words(run, OUT)
        if st is None:
            row("E5", cond, "steady", np.nan, np.nan, agrees="pending")
            continue
        _, mod0, body0 = e5_words(run, A475)
        dm = {k: (mod0.get(k), v) for k, v in mod.items() if mod0.get(k) != v}
        db = {k: (body0.get(k), v) for k, v in body.items() if k in body0 and body0.get(k) != v}
        calls = {k: v for k, v in mod.items() if v.startswith(CALLS)}
        bc = {k: v for k, v in body.items() if v.startswith(CALLS)}
        a470 = (len([k for k in mod if mod[k] == "steady"]) < len(mod)) if cond == "obese" else (not calls and not bc)
        row("E5", f"{cond}: module and body verdict words vs A475", "steady (A164 / A233 / A450)",
            old(475, "E5", f"{cond}:"), f"{len(calls)} module, {len(bc)} body calls",
            call_old=old(475, "E5", f"{cond}:", "call"), call_new=f"module {mod}; body {body}",
            agrees=yn(not dm and not db),
            note=f"changed module words {dm}; changed body words {db}; A470 rule holds: {a470}; module d*: " +
                 ", ".join(f"{k} {st.loc[k, 'd_star']:+.2f} [{st.loc[k, 'd_star_lo']:+.2f}, "
                           f"{st.loc[k, 'd_star_hi']:+.2f}]" for k in mod), source="A475")
        if (OUT / f"{run}_cal02").exists():
            stc, modc, bodyc = e5_words(f"{run}_cal02", OUT)
            diff = {k: (mod.get(k), v) for k, v in modc.items() if mod.get(k) != v}
            diff.update({k: (body.get(k), v) for k, v in bodyc.items() if body.get(k) != v})
            row("E5", f"{cond}: caliper 0.2 companion", "", np.nan, f"verdicts differing from the default run: "
                f"{len(diff)}", call_new=f"module {modc}; body {bodyc}", agrees="reported",
                note=f"differences {diff}; n matched {settings(run + '_cal02').get('n_matched', '')}")
        balance(run, "E5 " + cond)


def e6():
    b = table("e6_brain_death", "body")
    k = "order vs fast (D_rho)"
    if b is None or k not in b.index:
        return row("E6", "D_rho", 0.621, 0.810, np.nan, agrees="pending")
    r = b.loc[k]
    d = pd.read_csv(A475 / "e6_decompose.csv").set_index("variant")
    raw_old = float(d.loc["5 draws, not disattenuated", "D_rho"])
    cor_old = float(d.loc["compass (5 draws, disattenuated)", "D_rho"])
    raw = r.get("estimate_raw", np.nan)
    row("E6", "D_rho corrected (descriptive)", 0.621, cor_old, r.estimate, r.get("lo", np.nan), r.get("hi", np.nan),
        call_new=str(r.verdict)[:200], agrees=yn(abs(r.estimate - cor_old) <= 0.10), source="A475 e6_decompose")
    # compass's raw D_rho is rho_first_raw - rho_second_raw as measured; the A475 "not disattenuated" variant was a
    # hand decomposition with another second-arm value, so the two are reported side by side, not scored
    row("E6", "D_rho raw (descriptive, reported)", 0.621, raw_old, raw, agrees="reported" if np.isfinite(raw)
        else "not printed", note=f"compass raw = rho_first_raw {r.get('rho_first_raw', np.nan):.3f} - rho_second_raw "
        f"{r.get('rho_second_raw', np.nan):.3f}; A475 decomposition second arm "
        f"{float(d.loc['5 draws, not disattenuated', 'rho_organ_donor']):.3f} (another quantity)",
        source="A475 e6_decompose")


def e5_auto():
    s = OUT / "e5_obese_auto" / "summary.txt"
    s0 = A475 / "e5_obese_auto" / "summary.txt"
    if not s.exists():
        return row("E5 auto", "obese arrangement (anchors auto)", "", np.nan, np.nan, agrees="pending")
    import re
    pat = r"Organ order .*?: (.*?) \("
    w = re.search(pat, s.read_text())
    w0 = re.search(pat, s0.read_text()) if s0.exists() else None
    a, a0 = (w.group(1) if w else "none"), (w0.group(1) if w0 else "none")
    row("E5 auto", "obese arrangement word (anchors auto)", "", a0, a, agrees=yn(a == a0), source="A475")


# ---- organs, age, arrays, tumours, type offsets ---------------------------------------------------------------------
def reg(r, readout_start):
    t = REG[(REG.row.astype(str) == r) & REG.readout.astype(str).str.startswith(readout_start)]
    return t.iloc[0] if len(t) else None


def organs():
    from scipy.stats import spearmanr
    r = table("organs_fast", "reading")
    if r is None:
        return row("2.1", "organ volumes", 3.10, np.nan, np.nan, agrees="pending")
    a = pd.read_csv(EXP / "A294_floor/output/tissues.csv").set_index("tissue")
    solid = [t for t in a.index if t not in ("Whole Blood", "Testis") and t in r.index]
    S = r.loc[solid, "S"].astype(float)
    fold = float(np.sqrt(S.max() / S.min()))
    rho_s = float(spearmanr(S, a.loc[solid, "S"]).statistic)
    row("2.1", f"sqrt(max S / min S), {len(solid)} solid tissues", 3.10, reg("2.1 organ volumes", "reading").expected,
        fold, call_new=f"Spearman with A294 S {rho_s:.3f}", agrees=yn(2.48 <= fold <= 3.88 and rho_s >= 0.90),
        source="A475")
    rho = float(spearmanr(r.loc[solid, "own_amplitude"], r.loc[solid, "coupling"]).statistic)
    row("3.1", "Spearman own_amplitude vs coupling", 0.745, reg("3.1 louder follow closer (human)", "Spearman").expected,
        rho, agrees=yn(rho >= 0.595), source="A475")
    sh = shared("organs_fast")
    f = lambda k: float(sh[k]) if sh.get(k, "") != "" else np.nan  # noqa: E731
    lev, ml, qo, qr = (f(k) for k in ("person_leverage", "person_moment_leverage", "person_off_plane_q95",
                                       "person_responsive_q95"))
    v = str(sh.get("person_verdict", ""))
    # moments control (A476): the gene-set comparison is the moment leverage against the off-plane and responsive
    # 95th percentiles (compass's verdict); the registered value is the fitted leverage
    row("2.4", "stage-5 person leverage (14 genes)", 0.765, reg("2.4 person volume", "shared").expected, lev,
        call_new=f"{v}; moment leverage {ml:.3f} vs off-plane q95 {qo:.3f}, responsive q95 {qr:.3f}",
        agrees=yn(abs(lev - 0.765) <= 0.10 and v == "persons differ in a shared clock volume" and ml > max(qo, qr)),
        source="A475")


def age():
    b = table("age_old_young", "body")
    if b is None:
        return row("4.4", "age", 1.038, np.nan, np.nan, agrees="pending")
    s = b.loc["shared rhythm"]
    lo, hi = np.exp(s.lo / 2), np.exp(s.hi / 2)
    ok = (word(s.verdict) == "steady" or lo <= 1.038 <= hi) and word(s.verdict) not in ("quieter", "louder")
    row("4.4", "body shared rhythm as amplitude ratio exp(estimate / 2), old / young", 1.038,
        reg("4.4 age", "body").expected, float(np.exp(s.estimate / 2)), lo, hi, old(475, "4.4 age", "body", "call"),
        s.verdict, yn(ok), source="A475")
    balance("age_old_young", "4.4")
    if (OUT / "age_old_young_cal02").exists():
        bc = table("age_old_young_cal02", "body").loc["shared rhythm"]
        row("4.4", "caliper 0.2 companion", "", np.nan, float(np.exp(bc.estimate / 2)), np.exp(bc.lo / 2),
            np.exp(bc.hi / 2), call_new=bc.verdict, agrees="reported")


def pairs_row(run):
    p = table(run, "pairs")
    return None if p is None else p.iloc[0]


def arrays():
    r = pairs_row("muther_fat_skin")
    if r is not None:
        g = reg("1.2", "pairs.csv coherence")
        row("1.2", "fat-skin paired coherence", 0.5334, g.expected, r.coherence,
            call_new=f"offset {r.offset_h:+.2f} h; {r.offset_verdict}", agrees=yn(abs(r.coherence - 0.533) <= 0.10),
            note=f"n_pairs {r.n_pairs}; gate_p {r.gate_p}", source="A475")
    r = pairs_row("muther_fat_lcl")
    if r is not None:
        row("1.2", "fat-LCL paired coherence", 0.0424, REG[REG.row.astype(str) == "1.2"].iloc[1].expected,
            r.coherence, agrees=yn(r.coherence < 0.20), note=f"n_pairs {r.n_pairs}; gate_p {r.gate_p}",
            source="A475")
    r = pairs_row("wu_forearm")
    if r is not None:
        row("1.4", "forearm dermis vs epidermis offset (h)", -1.58, reg("1.4", "pairs").expected, r.offset_h,
            r.offset_lo, r.offset_hi, call_new=r.offset_verdict, agrees=yn(r.offset_lo <= -1.58 <= r.offset_hi),
            source="A475")
    rows = []
    for g in ("GSE16134", "GSE57218", "GSE43292", "GSE192352", "GSE151243"):
        r = pairs_row(f"lesion_{g}")
        if r is not None and np.isfinite(r.offset_h):
            rows.append(dict(series=g, n=r.n_pairs, off=r.offset_h, lo=r.offset_lo, hi=r.offset_hi,
                             se=(r.offset_hi - r.offset_lo) / 3.92))
    if rows:
        t = pd.DataFrame(rows)
        t["w"] = 1 / t.se ** 2
        est, se = float(np.sum(t.w * t.off) / t.w.sum()), float(1 / np.sqrt(t.w.sum()))
        t.to_csv(OUT / "lesion_pool.csv", index=False)
        lo, hi = est - 1.96 * se, est + 1.96 * se
        row("4.6", f"pooled lesion offset (h), inverse variance over {len(t)} series", 0.01445,
            reg("4.6", "pairs").expected, est, lo, hi, call_new="; ".join(f"{x.series} {x.off:+.2f}"
                                                                          for x in t.itertuples()),
            agrees=yn(lo <= 0.01 <= hi),  # the A475 tolerance as written
            note=f"{int(t.n.sum())} pairs; also excludes neither direction beyond +-1 h: {lo > -1 and hi < 1}",
            source="A475")
    p = table("fetal_adrenal", "pattern")
    if p is not None:
        x = p.iloc[0]
        ok = abs(x.C - 0.592) <= 0.10 and bool(x.get("beats_gene_sets", False))
        row("6.1", "fetal adrenal pattern C (14 genes)", 0.5922, reg("6.1", "pattern").expected, x.C,
            call_new=f"{x.pattern}; beats gene sets {x.get('beats_gene_sets')}; p {x.get('p_C')}", agrees=yn(ok),
            source="A475")


def tumours():
    rd = table("p51_tumour_fibroblast", "reading")
    if rd is not None:
        r = rd.loc["tumour:fibroblast"]
        ok = abs(r.coupling - 0.439) <= 0.15 and r.coupling_lo <= 0.587 and r.coupling_hi >= 0.335
        row("5.1", "tumour fibroblast coupling c", 0.439, reg("5.1", "reading").expected, r.coupling, r.coupling_lo,
            r.coupling_hi, agrees=yn(ok), note=f"n {int(r.n)}", source="A475")
    runs = [d for d in sorted(OUT.glob("e3_*")) if re.fullmatch(r"e3_[A-Z]{2,4}", d.name) and (d / "shared.csv").exists()]  # the 14 TCGA codes (A475), not e3_lung_mixed
    if runs:
        import clocksync as cs
        P = cs.pool(runs)
        P.to_dir(OUT / "p52_pool")
        s = P.summary()
        line = next((l for l in s.splitlines() if "clock-specific" in l), "")
        old_call = old(475, "5.2", "gate pairing", "call")
        new_word = "not clock-specific" if "not clock-specific" in line else ("clock-specific" if line else "none")
        per = P.shared if hasattr(P, "shared") else None
        n_beat = int((per.pairing_z > per.gene_set_q95).sum()) if per is not None else np.nan
        row("5.2", f"stroma gate pooled over {len(runs)} cancers (cs.pool)", 2.931, old(475, "5.2", "gate pairing"),
            line.strip()[:160], call_old=old_call, call_new=new_word,
            agrees=yn(new_word == "not clock-specific" and "not clock-specific" in str(old_call)),
            note=f"per cancer beyond the gene-set q95: {n_beat} of {len(runs)}", source="A475")
    rows = []
    for d in sorted(OUT.glob("p53b_*")):
        if (d / "pattern.csv").exists():
            p = pd.read_csv(d / "pattern.csv")
            p["cancer"] = d.name[5:]
            rows.append(p)
    if rows:
        name = {"tumour:malignant": "cancer_cells", "tumour:fibroblast": "fibroblast",
                "tumour:endothelial": "endothelial", "tumour:mural": "mural", "tumour:myeloid": "myeloid",
                "tumour:T_NK": "T_NK", "tumour:B_plasma": "B_plasma"}
        P = pd.concat(rows)
        P["unit"] = P[P.columns[0]].map(name)
        P = P[(P.n >= 10) & P.unit.notna()]
        P.to_csv(OUT / "p53b_per_cancer.csv", index=False)
        old53 = pd.read_csv(A475 / "p53b_pooled.csv").set_index("unit")
        for u, g in P.groupby("unit"):
            C = float(np.average(g.C, weights=g.n))
            beats = int(((g.pattern == "clock-shaped") & g.beats_gene_sets.fillna(False).astype(bool)).sum())
            e = reg("5.3b", f"pattern.csv C, {u},")
            exp = float(e.expected) if e is not None else float(old53.loc[u, "C_new"])
            row("5.3b", f"pooled pattern C {u}", float(old53.loc[u, "C_old_pooled"]), exp, C,
                call_old=f"{int(old53.loc[u, 'beats_new'])} of {int(old53.loc[u, 'cancers_new'])} above gene sets",
                call_new=f"{beats} of {len(g)} above gene sets", agrees=yn(abs(C - exp) <= 0.10) if u != "T_NK" else
                yn(abs(C - exp) <= 0.10 and beats == 0), source="A475 (T_NK: no regression candidate)")


def type_offsets():
    A437 = EXP / "celltype_organ_atlas/output"
    old_t = pd.read_csv(A437 / "a437_types.csv")
    orig = pd.read_csv(A437 / "a437_tests.csv").query("test == 'H437.1'").set_index("organ")
    for o in ("lung", "colon", "heart", "liver", "kidney"):
        r = table(f"p23_{o}", "reading")
        g = REG[(REG.row.astype(str) == "2.3") & REG.inputs.str.contains(f"pseudobulk_{o}.parquet")]
        exp = float(g.iloc[0].expected) if len(g) else np.nan
        if r is None:
            row("2.3", f"circular SD of type offsets, {o}", float(orig.loc[o, "circ_sd_clock"]), exp, np.nan,
                agrees="pending")
            continue
        types = [t for t in old_t[old_t.organ == o].type if t in r.index]
        sd = circ_sd(r.loc[types, "offset_h"])
        row("2.3", f"circular SD of type offsets, {o}", float(orig.loc[o, "circ_sd_clock"]), exp, sd,
            agrees=yn(abs(sd - exp) <= 0.30), note=f"{len(types)} of {int((old_t.organ == o).sum())} A437 types read",
            source="A475")


def regressions(out: pd.DataFrame) -> pd.DataFrame:
    """Regression candidates: every agreeing row with a numeric value, its paper-mode value and interval, and a
    proposed test. A value equal to the old fast-mode one (A470 / A475) is mode-independent (point estimates use no
    permutation or bootstrap): it is tested in fast mode, seed 0, to 1e-6 with its call word; other values are tested
    in paper mode within the registered tolerance (A475 `regression_candidates.csv` where it has one)."""
    inv = pd.read_csv(ROOT / "inventory.csv")
    num = lambda v: pd.to_numeric(pd.Series([v]), errors="coerce").iloc[0]
    rows = []
    for r in out.itertuples():
        new, old_v = num(r.new), num(r.old)
        if r.agrees != "yes" or not np.isfinite(new):
            continue
        key = str(r.row).split()[0]
        hit = inv[inv.row.astype(str).str.split("/").apply(lambda xs: any(x.split()[0] == key for x in xs))]
        reg = REG[np.isclose(pd.to_numeric(REG.expected, errors="coerce"), old_v, rtol=0, atol=1e-9)] \
            if np.isfinite(old_v) else REG.iloc[:0]
        dp = len(str(r.old).split(".")[1]) if "." in str(r.old) else 0  # old values stored rounded: compare at
        same = bool(np.isfinite(old_v) and abs(new - old_v) <= max(1e-9, 0.5 * 10.0 ** -dp))  # their precision
        fast = hit["fast wall time (s; old run)"].iloc[0] if len(hit) else np.nan
        rows.append(dict(
            row=r.row, readout=r.readout, runs=hit.runs.iloc[0] if len(hit) else "",
            driver=hit["driver call (scripts/rerun.py)"].iloc[0] if len(hit) else "",
            paper_value=new, lo=r.lo, hi=r.hi, call=r.call_new, mode_independent=same,
            tolerance=reg.tolerance.iloc[0] if len(reg) else "",
            proposed_test=(f"fast mode, seed 0: value {new:.6g} to 1e-6 and the call word (old fast run {fast} s)"
                           if same else "paper mode (slow / nightly): value within the tolerance, interval and call")))
    return pd.DataFrame(rows)


def main():
    for f in (c1, c3, e1, c2, c4, e2a, e2b, e3, e4, e5, e5_auto, e6, organs, age, arrays, tumours, type_offsets):
        try:
            f()
        except Exception as e:  # noqa: BLE001  (a missing or malformed run is a pending row, never a silent skip)
            row(f.__name__, "report error", "", np.nan, np.nan, agrees="error", note=f"{type(e).__name__}: {e}"[:300])
    out = pd.DataFrame(ROWS)
    cz = ROOT / "output" / "causes.csv"
    if cz.exists():
        c = pd.read_csv(cz)
        out["cause"] = [next((x.cause for x in c.itertuples() if str(r.row) == str(x.row)
                              and str(r.readout).startswith(str(x.readout))), "") for r in out.itertuples()]
        out["evidence"] = [next((x.evidence for x in c.itertuples() if str(r.row) == str(x.row)
                                 and str(r.readout).startswith(str(x.readout))), "") for r in out.itertuples()]
    out.to_csv(OUT / "report.csv", index=False)
    regressions(out).to_csv(OUT / "regression_candidates.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 60):
        print(out.drop(columns=["note", "call_old"]).round(3).to_string())


if __name__ == "__main__":
    main()
