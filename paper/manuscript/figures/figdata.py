"""Loaders of the tables behind Figures 2 and 3 (aggregates of scored analyses; no per-donor GTEx rows anywhere).

Each function returns a DataFrame and is documented in notes/data_fig2.md / notes/data_fig3.md. Paths are relative to paper/.
    python figdata.py     # runs every loader and prints the key numbers
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
EXP = PAPER / "exploratory"
sys.path.insert(0, str(PAPER))
HOURS = 24 / (2 * np.pi)


def csv(p, **kw):
    return pd.read_csv(PAPER / p, **kw)


def circ_r(a, b):
    """Jammalamadaka-SenGupta circular correlation of two phase vectors in hours."""
    a, b = np.asarray(a, float) / HOURS, np.asarray(b, float) / HOURS
    a0, b0 = np.angle(np.exp(1j * a).mean()), np.angle(np.exp(1j * b).mean())
    sa, sb = np.sin(a - a0), np.sin(b - b0)
    return float((sa * sb).sum() / np.sqrt((sa ** 2).sum() * (sb ** 2).sum()))


# ----------------------------------------------------------------------------------------------- Figure 2
def organ_map():
    """40-tissue organ map. Index tissue. Columns: untimed_off_h / untimed_gain (whole-day clocksync, design F: offset in the
    clocksync sign, > 0 advanced: DRAW NEGATED; gain = relative amplitude, 1 = geometric-mean-free host scale),
    timed_off_h / timed_log2amp (recorded-time truth i, same sign), system."""
    f = csv("exploratory/A123_working_hours/output/a123b/posthoc_reflect_maps.csv").query("method=='clocksync' and design=='F'")
    f = f.set_index("tissue")[["est_h", "truth_h"]]
    c = csv("presentation/output/organs/couplings_fast.csv", index_col="tissue")
    t = csv("exploratory/A123_working_hours/output/truth_i.csv", index_col="compartment")
    m = pd.DataFrame({"untimed_off_h": c.offset_h, "untimed_gain": c.rel_amplitude, "coupling": c.coupling, "n": c.n,
                      "timed_off_h": t.offset_h, "timed_gain": t.amplitude}).loc[f.index]
    m["F_est_h"], m["F_truth_h"] = f.est_h, f.truth_h
    sys.path.insert(0, str(PAPER / "presentation/scripts"))
    from _systems import gtex_system
    m["system"] = [gtex_system(i) for i in m.index]
    return m


def gain_table():
    """27 peripheral tissues of the A104 table: S (shared variance), gain = sqrt(S), own noise psi, coupling, n donors."""
    t = csv("exploratory/A294_floor/output/tissues.csv", index_col="tissue")
    o = csv("exploratory/A291_attenuation/output/tissues.csv", index_col="tissue")
    t = t.join(o[["psi", "z2", "V", "n", "c_ceil"]])
    t["gain"] = np.sqrt(t.S)
    return t


def composition():
    """A323: predicted gain G (composition x conserved class gains) against observed sqrtS, 8 tissues; tests row."""
    return csv("exploratory/A323_gain_decomposition/output/tissues.csv", index_col="tissue"), csv(
        "exploratory/A323_gain_decomposition/output/tests.csv").iloc[0]


def attenuation():
    """A356: per-tissue change of gain with ischaemic time (isch) and RIN (rin): delta (log), 90 % interval; pooled rows."""
    return csv("exploratory/A356_gain_attenuation/output/score_tissues.csv"), csv("exploratory/A356_gain_attenuation/output/score_pooled.csv")


def premrna():
    """A548: per organ volume in mRNA and in pre-mRNA (23 organs; no per-organ interval stored) + pooled slopes with 90 % CI."""
    return csv("exploratory/A548_volume_premrna/output/organs.csv", index_col="organ"), csv(
        "exploratory/A548_volume_premrna/output/estimates.csv", index_col="readout")


def sharing():
    """Stromal-vascular minus lymphocyte sharing D and T_SV / T_LY per arm with gene-set medians and calibrated p.
    Rows: A272 (H272.2 D), A274 (H274.1 D), A280 (H280.1 D), A282 (living / post-mortem D)."""
    rows = []
    t = csv("exploratory/A276_pairwise_calibration/output/a283/tests.csv").set_index("test")
    for src, test, arm in (("A272", "H283.2", "backbone"), ("A274", "H283.3", "cell-type map")):
        r = t.loc[test]
        rows += [dict(source=src, arm=arm, family="matched", D=r.clock, gene_set_median=r.matched_median, p_cal=r.matched_p_cal),
                 dict(source=src, arm=arm, family="responsive", D=r.clock, gene_set_median=r.responsive_median, p_cal=r.responsive_p_cal)]
    t = csv("exploratory/A280_celltype_replication2/output/calibrated/tests.csv")
    r = t[t.test == "H280.1 D"].iloc[0]
    rows += [dict(source="A280", arm="IBDverse", family="matched", D=r.clock, gene_set_median=r.matched_median, p_cal=r.matched_p_cal),
             dict(source="A280", arm="IBDverse", family="responsive", D=r.clock, gene_set_median=r.responsive_median, p_cal=r.responsive_p_cal)]
    t = csv("exploratory/A282_pooled_living/output/tests.csv")
    for r in t[t.statistic == "D"].itertuples():
        rows += [dict(source="A282", arm=r.arm, family="matched", D=r.clock, gene_set_median=r.matched_median, p_cal=r.matched_p_cal),
                 dict(source="A282", arm=r.arm, family="responsive", D=r.clock, gene_set_median=r.responsive_median, p_cal=r.responsive_p_cal)]
    return pd.DataFrame(rows)


def sharing_atlas():
    """Calibrated (A283) mean clock sharing per atlas and pair class (SV_SV, SV_X, SV_LY, LY_X, X_X), with the matched and
    responsive medians and calibrated p; D per atlas = SV_X - LY_X (checked against the pooled D in the printout)."""
    return csv("exploratory/A276_pairwise_calibration/output/a283/per_atlas.csv")


def sharing_pairs():
    """Pair level (A272 backbone + A274 map): r_abs of every cell-type pair, class (SV_SV, SV_X, SV_LY, LY_X, ...), matched and
    responsive medians / q95 of the same pair. Per pair values are of cell types (open and controlled-free aggregates)."""
    a = csv("exploratory/A272_backbone_pairwise/output/pairs.csv").assign(source="A272")
    b = csv("exploratory/A274_celltype_map/output/pairs.csv").assign(source="A274")
    cols = ["source", "atlas", "a", "b", "klass", "n", "r_abs", "matched_median", "matched_q95", "responsive_median", "responsive_q95"]
    return pd.concat([a[cols], b[cols]], ignore_index=True)


def classes():
    """A275: sharing of clock / gc_target / immediate_early / matched genes by pair class (LY_LY, LY_X, SV_LY, SV_SV, SV_X, X_X)."""
    return csv("exploratory/A275_shared_gene_classes/output/classes.csv")


def celltypes(organs=("lung", "heart", "liver", "kidney", "colon")):
    """Fine cell types (A429/A437): organ, type, family, donors, log_gain, offset_h (+ 90 % interval), companion 5-95 % range of
    the offset (companion_q05 / q95) and whether it lies beyond; plus the per-organ circular SD (a437_tests)."""
    t = csv("exploratory/celltype_organ_atlas/output/a437_types.csv")
    s = csv("exploratory/celltype_organ_atlas/output/a437_tests.csv").query("test=='H437.1'").set_index("organ")
    return t[t.organ.isin(organs)], s[["types", "circ_sd_clock", "circ_sd_companion_median", "circ_sd_companion_q05", "circ_sd_companion_q95"]]


def person_volume():
    """Person-volume leverage with gene sets. One row per dataset x readout: clock value, matched / responsive q95; the
    companion draws (kind, leverage) for the dots: dict dataset -> DataFrame."""
    g = csv("exploratory/A336_two_readouts/output/person_gtex.csv").set_index("gene_set")
    gc = csv("exploratory/A336_two_readouts/output/person_gtex_companions.csv")
    h = csv("exploratory/A367_hardy_agonal/output/tests.csv").set_index("gene_set")
    hc = csv("exploratory/A367_hardy_agonal/output/companions.csv")
    s = csv("exploratory/A385_sheep_person/output/b_tests_deviation.csv").set_index("test")
    sc = csv("exploratory/A385_sheep_person/output/b_sheep_companions.csv").query("design=='D1'")
    rows = [dict(dataset="human fast deaths", readout="core", value=g.loc["core", "leverage"], matched_q95=g.loc["core", "matched_q95"], responsive_q95=g.loc["core", "responsive_q95"], n=244),
            dict(dataset="human fast deaths", readout="14 genes", value=g.loc["14 genes", "leverage"], matched_q95=g.loc["14 genes", "matched_q95"], responsive_q95=g.loc["14 genes", "responsive_q95"], n=244),
            dict(dataset="human violent deaths", readout="core", value=h.loc["core", "lev_h1"], matched_q95=h.loc["core", "matched_q95_h1"], responsive_q95=h.loc["core", "responsive_q95_h1"], n=34),
            dict(dataset="sheep", readout="core", value=s.loc["H385b.1", "leverage"], matched_q95=s.loc["H385b.1", "sheep_matched_q95"], responsive_q95=s.loc["H385b.1", "sheep_responsive_q95"], n=np.nan),
            dict(dataset="sheep", readout="14 genes", value=s.loc["14 genes (reported)", "leverage"], matched_q95=s.loc["14 genes (reported)", "sheep_matched_q95"], responsive_q95=s.loc["14 genes (reported)", "sheep_responsive_q95"], n=np.nan)]
    draws = {"human fast deaths": gc, "human violent deaths": hc, "sheep": sc}
    return pd.DataFrame(rows), draws


def glucocorticoid():
    """A360 (registered model coefficients, standardised, 90 % interval): gc, ieg, rin, ischaemia, tod, n tissues; A361 core row.
    Per-donor scatter of volume against GC state is NOT available as an aggregate."""
    return csv("exploratory/A358_A360_gain_sources/output/a360_coefficients.csv"), csv("exploratory/A361_A363_volume_mechanism/output/systemic_tests.csv"), csv("exploratory/A367_hardy_agonal/output/gc.csv")


# ----------------------------------------------------------------------------------------------- Figure 3
PERIPHERY = {}


def species_tables():
    """species -> (table with own_amplitude [volume, clock amplitude], coupling, ...; peripheral tissue list)."""
    h = csv("presentation/output/organs/couplings.csv", index_col="tissue")
    b = csv("exploratory/A383_species_organisation/output/baboon_fit.csv", index_col="tissue")
    s = csv("exploratory/A378_core_shell_gain/output/sheep_fit_unread.csv", index_col="tissue")
    m = csv("exploratory/A394_mouse_organisation/output/mouse_fit.csv", index_col="tissue")
    per = {k: list(tab.index[tab.anchor.astype(bool)]) for k, tab in (("human", h), ("baboon", b), ("sheep", s), ("mouse", m))}
    return {"human": h, "baboon": b, "sheep": s, "mouse": m}, per


def coupling_volume():
    """Per species: organs with coupling, own_amplitude (volume), log_amp_rel, CIs; rho (Spearman, own_amplitude vs coupling),
    the matched / responsive q95 and the gene-set rho distributions (companion fits of A383 / A394 recomputed per set)."""
    tabs, _ = species_tables()
    tst = csv("exploratory/A383_species_organisation/output/tests_a383.csv").set_index("species")
    mt = csv("exploratory/A394_mouse_organisation/output/tests_a394.csv").iloc[0]
    comp = csv("exploratory/A383_species_organisation/output/companion_fits.csv")
    mcomp = csv("exploratory/A394_mouse_organisation/output/mouse_companion_fits.csv")
    mcomp = mcomp.loc[:, ~mcomp.columns.duplicated()]
    return tabs, tst, mt, comp, mcomp


def rho_distribution(species, tissues):
    tabs, tst, mt, comp, mcomp = coupling_volume()
    c = mcomp.assign(species="mouse") if species == "mouse" else comp[comp.species == species]
    out = []
    for (fam, st), g in c.dropna(subset=["tissue"]).groupby(["family", "set"]):
        g = g[g.tissue.isin(tissues)][["own_amplitude", "coupling"]].dropna()
        if len(g) >= 4:
            out.append(dict(family=fam, set=st, rho=spearmanr(g.own_amplitude, g.coupling).statistic))
    return pd.DataFrame(out)


def ceiling():
    """A291: per GTEx tissue c, c_ceil (what a perfectly locked tissue would read), own_amplitude; tests (rho observed / corrected)."""
    return csv("exploratory/A291_attenuation/output/tissues.csv", index_col="tissue"), csv("exploratory/A291_attenuation/output/tests.csv")


def baboon_noise():
    """A395 33 timed baboon organs: amp, psi (and corrected), phase scatter [h]; test rows (b_t, slopes)."""
    return csv("exploratory/A395_baboon_timed_gain/output/organs_14_genes.csv", index_col="organ"), csv("exploratory/A395_baboon_timed_gain/output/tests.csv")


def programme_slopes():
    """A407: b_t of 109 output-programme sets (companions_unread, passing >= 15 organs) and the clock's b_t / scatter slope."""
    c = csv("exploratory/A395_baboon_timed_gain/output/a407/companions_unread.csv")
    c = c[c.passing >= 15]
    return c, csv("exploratory/A395_baboon_timed_gain/output/a407/tests_clock.csv"), csv("exploratory/A395_baboon_timed_gain/output/a407/tests.csv")


def nightshift():
    """A257 / A261: summary (14 genes, core loop: excursion ratio, shift h, 90 % intervals), per subject (core), outputs row."""
    s = csv("presentation/output/nightshift/summary.csv", index_col="gene_set")
    p = csv("presentation/output/nightshift/per_subject.csv")
    o = csv("exploratory/A261_nightshift_programs/output/programs.csv", index_col="program").loc["ALL_RHYTHMIC"]
    return s, p, o


def feeding():
    """A322: per mouse tissue amplitude ratio (DF/AL), 90 % interval, shift, weight b on the feeding drive; A297 arms + tests."""
    r = csv("exploratory/A322_conflicting_drives/output/ratios.csv", index_col="tissue")
    f = csv("exploratory/A322_conflicting_drives/output/fit.csv").iloc[0]
    return r, f, csv("exploratory/A297_feeding_model/output/arms.csv"), csv("exploratory/A297_feeding_model/output/tests.csv")


def own_vs_shared():
    """A294b / A291: GTEx S and 2 psi per tissue for 27 peripheral tissues."""
    g = gain_table()
    g["own2psi"] = 2 * g.psi
    return g[["S", "own2psi", "psi", "coupling", "n"]]


if __name__ == "__main__":
    pd.set_option("display.width", 220)
    m = organ_map()
    print("organ_map", len(m), "tissues; circular r untimed vs timed", round(circ_r(m.untimed_off_h, m.timed_off_h), 3),
          "| design F est vs truth", round(circ_r(m.F_est_h, m.F_truth_h), 3))
    print(m.groupby("system").size().to_dict(), "gain range", m.untimed_gain.min().round(2), m.untimed_gain.max().round(2))
    g = gain_table(); print("gain_table", len(g), "tissues; gain fold", round(g.gain.max() / g.gain.min(), 2), g.gain.idxmin(), g.gain.idxmax())
    t, r = composition(); print("composition", len(t), "tissues; rho", round(r.rho, 3), "range pred/obs", round(r.range_pred, 2), round(r.range_obs, 2))
    a, p = attenuation(); print("attenuation tissues", a.groupby("covariate").size().to_dict(), "pooled", p[["covariate", "pooled_delta", "lo90", "hi90"]].round(3).to_dict("records"))
    o, e = premrna(); print("premrna", len(o), "organs; slopes", e[["s_T", "s_T_lo", "s_T_hi", "lead_h"]].round(2).to_dict("index"))
    print(sharing().round(3).to_string())
    sa = sharing_atlas(); piv = sa.pivot_table(index="atlas", columns="klass", values="clock")
    print("per-atlas SV_X - LY_X (n atlases)", int((piv.SV_X - piv.LY_X).notna().sum()), "mean", round((piv.SV_X - piv.LY_X).mean(), 3))
    sp = sharing_pairs(); print("pairs", sp.groupby(["source", "klass"]).size().to_dict())
    ct, sd = celltypes(); print("celltypes", len(ct), "types"); print(sd.round(2))
    pv, dr = person_volume(); print(pv.round(3).to_string()); print({k: len(v) for k, v in dr.items()})
    co, sysT, gc = glucocorticoid(); print(co[["term", "std_coef", "lo90", "hi90", "model"]].head(8).round(3).to_string())
    print("---- Figure 3")
    tabs, tst, mt, comp, mcomp = coupling_volume()
    _, per = species_tables()
    for sp_ in ("human", "baboon", "sheep", "mouse"):
        d = tabs[sp_].loc[per[sp_], ["own_amplitude", "coupling"]].dropna()
        rd = rho_distribution(sp_, list(d.index))
        rr = spearmanr(d.own_amplitude, d.coupling).statistic
        print(sp_, len(d), "organs rho(own_amp, coupling)", round(rr, 3), "gene-set rho q95", rd.groupby("family").rho.quantile(0.95).round(3).to_dict(), "n sets", rd.groupby("family").size().to_dict())
    print(tst[["rho", "matched_rho_q95", "responsive_rho_q95"]].round(3).to_string(), mt[["stat", "matched_q95", "responsive_q95"]].to_dict())
    c, tc = ceiling(); print("ceiling", c.c_ceil.min().round(3), c.c_ceil.max().round(3), tc[["block", "rho_obs", "rho_corrected"]].round(3).to_dict("records"))
    b, bt = baboon_noise(); print("baboon", len(b), "organs"); print(bt[["readout", "slope", "value", "lo90", "hi90", "organs"]].round(3).to_string())
    c7, tcl, tt = programme_slopes(); print("programmes", len(c7), "b_t median", round(c7.b_t.median(), 3), "clock", tcl.iloc[0][["slope", "value"]].to_dict() if len(tcl) else "")
    s, ps, o = nightshift(); print(s.round(3).to_string()); print("outputs", o[["shift_h", "ratio", "ratio_lo", "ratio_hi"]].round(3).to_dict(), "subjects", ps.groupby("gene_set").size().to_dict())
    r, f, arms, t297 = feeding(); print(r[["amp_ratio", "amp_lo90", "amp_hi90", "shift_h", "b"]].round(3).to_string()); print(f[["Q", "b_Liver", "b_WAT", "b_Lung"]].round(3).to_dict())
    print(t297[["contrast", "amp_ratio", "amp_lo90", "amp_hi90", "shift_h"]].round(3).to_string())
    ov = own_vs_shared(); print("own vs shared", len(ov), "S fold", round(ov.S.max() / ov.S.min(), 1), "2psi fold", round(ov.own2psi.max() / ov.own2psi.min(), 1))


def nightshift_states():
    """Open GEO data (Wefers 2018, GSE106800), per (condition, sampling time): mean clock-plane state z of the 14 genes (complex, in
    units of the GTEx waveform; 11 men) and the mean over subjects of the 07:00-to-19:00 change in each condition; core loop too.
    Per-subject values are open data, so rows per subject are allowed here (nothing controlled)."""
    spec = importlib.util.spec_from_file_location("a257", EXP / "A257_nightshift_muscle/scripts" / "compute_a257.py")
    A = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(A)
    smp, y = A.load()
    out = {}
    for name, wf in (("14 genes", A.WF.subset([g for g in A.WF.genes if g in y.columns])), ("core loop", A.WF.drop(("PER1", "PER2", "NR1D1")))):
        z = A.zstates(y, wf)
        d = smp.assign(z=z).groupby(["cond", "pm"]).z.agg(["mean", "size"]).reset_index()
        out[name] = d
    return out


def _states_main():
    ns = nightshift_states()
    for k, v in ns.items():
        print("nightshift states", k); print(v.round(3).to_string())
