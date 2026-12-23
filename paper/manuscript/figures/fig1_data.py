"""Aggregates for Figure 1 and its data map (notes/data_fig1.md): tissue-level GTEx offsets per orderer, identity tables
across known-time designs, per-person rotation (public repeat-biopsy data), hour-of-death sets. Writes data/fig1_*.csv.
No GTEx per-donor value is read or written (tissue aggregates only)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
import numpy as np
import pandas as pd
from _common import DATA, EXP, RESULTS

A123 = EXP / "A123_working_hours/output"
LAB = {"clocksync": "clocksync", "chiral": "CHIRAL", "cofe_clock": "CoFE clock genes", "cofe_genome": "CoFE genome", "cyclops": "CYCLOPS"}


def gtex():
    """Per tissue: recorded-time truth and each method's offset [h] (centred, best reflection), window W / whole day F."""
    m = pd.read_csv(A123 / "a123b/posthoc_reflect_maps.csv")
    r = pd.read_csv(A123 / "a123b/posthoc_reflect.csv")
    r["circ_r_best"] = r[["circ_r", "circ_r_reflected"]].max(axis=1)
    m = m.merge(r[["method", "design", "circ_r", "circ_r_best"]], on=["method", "design"])
    m["design"] = m.design.map({"W": "hospital hours (08-18 h)", "F": "whole day"})
    c = pd.read_csv(DATA / "fig1_compass_map.csv")  # clocksync: the current compass (fig1_organ_map.py), not the first pipeline
    agree = pd.read_csv(DATA / "fig1_compass_agreement.csv").query("truth == 'whole day'").set_index("design").circ_r
    for design, q in c.groupby("design"):
        k = (m.method == "clocksync") & (m.design == design)
        est = m.loc[k, "tissue"].map(q.set_index("tissue").est_h)
        turn = np.angle(np.exp(2j * np.pi * (est - m.loc[k, "truth_h"]) / 24).mean()) * 12 / np.pi
        m.loc[k, "est_h"] = (est - turn + 12) % 24 - 12
        m.loc[k, ["circ_r", "circ_r_best"]] = agree[design]
    om = pd.read_csv(A123 / "organ_map.csv")
    om["est_log2_amp"] = om.tissue.map(c[c.design.str.startswith("hospital")].set_index("tissue").log2_amp)
    amp = om.set_index("tissue")[["est_log2_amp", "chiral_log2_amp", "truth_i_log2_amp"]]
    m["log2_amp"] = np.nan
    for meth, col in (("clocksync", "est_log2_amp"), ("chiral", "chiral_log2_amp")):
        k = (m.method == meth) & (m.design.str.startswith("hospital"))
        m.loc[k, "log2_amp"] = m.loc[k, "tissue"].map(amp[col])
    m["truth_log2_amp"] = m.tissue.map(amp.truth_i_log2_amp)
    m.to_csv(DATA / "fig1_gtex_offsets.csv", index=False)
    print(m.groupby(["design", "method"]).agg(n=("tissue", "size"), circ_r_signed=("circ_r", "first"), circ_r_best=("circ_r_best", "first")).round(3))
    return m


def identity():
    rows = []
    sk = pd.read_csv(RESULTS / "figure_1/output/method/skin_truth_summary.csv").iloc[0]
    rows.append(dict(design="living skin (dermis - epidermis)", unit="layer pair", untimed=sk.offset_untimed, timed=sk.offset_timed,
                     untimed_lo=sk.offset_untimed_lo, untimed_hi=sk.offset_untimed_hi, timed_lo=sk.offset_timed_lo, timed_hi=sk.offset_timed_hi))
    p = pd.read_csv(EXP / "A273_pairwise_offset_truth/output/pairs.csv")
    p = p[p.arm.isin(["C-DC", "R-DC"]) & p.rhythmic.astype(bool)]
    for _, r in p.iterrows():
        rows.append(dict(design="mouse colon cell types", unit=f"{r.arm}:{r.a}-{r.b}", untimed=r.untimed_h, timed=r.timed_h, untimed_sd=r.jackknife_sd_h))
    q = pd.read_csv(EXP / "A279_aorta_pairwise_truth/output/pairs.csv").query("arm == 'aligned' and rhythmic")
    for _, r in q.iterrows():
        rows.append(dict(design="mouse aorta cell types", unit=f"{r.a}-{r.b}", untimed=r.untimed_h, timed=r.timed_h, untimed_sd=r.jackknife_sd_h))
    b = pd.read_csv(RESULTS / "figure_1/output/method/baboon_tissues.csv")
    for _, r in b.iterrows():
        rows.append(dict(design="baboon tissues", unit=r.compartment, untimed=r.offset_h, timed=r.timed_offset_h, coupling=r.coupling, neural=bool(r.neural)))
    c = pd.read_csv(RESULTS / "figure_1/output/species/a21_r214_phase.csv")
    for _, r in c.iterrows():
        rows.append(dict(design="colon injury shift", unit=r.compartment, untimed=r.shift_h_untimed, timed=r.shift_h_timed,
                         untimed_lo=r.shift_h_untimed_lo, untimed_hi=r.shift_h_untimed_hi, timed_lo=r.shift_h_timed_lo, timed_hi=r.shift_h_timed_hi))
    d = pd.DataFrame(rows)
    d.to_csv(DATA / "fig1_identity.csv", index=False)
    def circ_d(a): return (a + 12) % 24 - 12
    for k, g in d.groupby("design"):
        e = circ_d(g.untimed - g.timed)
        print(f"{k}: n {len(g)}, median |untimed - timed| {np.median(np.abs(e)):.2f} h, pearson {np.corrcoef(g.untimed, g.timed)[0, 1]:.3f}")
    return d


def rotation():
    """Per person: change of the clock state (14 genes, GTEx waveform) between the first biopsy and each later one, in units of the
    predicted chord (angle and modulus ratio), plus the same for 200 matched and 200 responsive pseudo-clock sets (A252 code)."""
    sys.path.insert(0, str(EXP / "A252_elapsed_time/scripts"))
    import compute_a252 as C
    out, sets = [], []
    for acc in ("GSE118280",):
        d = C.Data(acc)
        z = C.states(d.y, C.WF)
        dz = z - z[d.base]
        m = d.later
        chord = d.c
        for u, el, a, ch in zip(d.unit[m], d.el[m], dz[m], chord[m]):
            out.append(dict(dataset=acc, person=int(u), elapsed_h=el, delta_angle_h=np.angle(a / ch) * 24 / (2 * np.pi), ratio=abs(a) / abs(ch),
                            projection=(a * np.conj(ch)).real / abs(ch) ** 2))
        for kind, tag in (("matched", 3), ("responsive", 4)):
            for j, w in enumerate(d.pseudo(kind, 200, tag, C.WF)):
                s, n = d.sums(C.states(d.y, w))
                sets.append(dict(dataset=acc, kind=kind, set=j, rho=s / n))
        s, n = d.sums(z)
        sets.append(dict(dataset=acc, kind="clock", set=0, rho=s / n))
    o, s = pd.DataFrame(out), pd.DataFrame(sets)
    o.to_csv(DATA / "fig1_rotation_persons.csv", index=False)
    s.to_csv(DATA / "fig1_rotation_sets.csv", index=False)
    print(o.groupby("elapsed_h").agg(n=("person", "size"), angle_median=("delta_angle_h", "median"), proj_median=("projection", "median")).round(2))
    print(s.groupby("kind").rho.describe().round(3))
    return o, s


def hod():
    h = pd.read_csv(EXP / "A270_responsive_time/output/sets_human.csv")[["set", "kind", "n", "R", "p_R", "offset_h"]]
    h.to_csv(DATA / "fig1_hour_of_death_sets.csv", index=False)
    print(h.groupby("kind").R.describe().round(3))


if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    gtex(); identity(); hod(); rotation()
