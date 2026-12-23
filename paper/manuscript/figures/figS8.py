"""Figure S8. The brain in disease (all tests of 2026-12-23: A565, A566, A568).

A. Change of coupling to the brain's own time, cases against controls, in every collection read with compass: cell types of the cortex (A565)
   and regions of one brain (A565, A566, A568). Band: the margin of Figure 5C. E, except the primaries of A565 (declared descriptive by their
   power note) and of A568 (psychosis).
B. The bipolar lead: the bipolar donors of one brain bank and that bank's own controls, each against the controls of a second bank (A565
   check 4e, European donors aged 30-65; post hoc).
C, D. Internal time of the striatum (state shared by three regions, read without the hours) minus the recorded hour of death, controls and
   psychosis (A568; public data, GSE202537), turned by the controls' offset; density, dashed: no relation.
E. The difference of that agreement, controls minus psychosis, over 200 matched and 200 stress-responsive gene sets (A568).

    python figS8_data.py; python figS8.py
"""
import numpy as np
import pandas as pd

import paperfig as pf
from _common import BLUE, DATA, DGREY, EXP, GREY, INK, ORANGE, RED, save

A565, A566, A568 = (EXP / f"{f}/output" for f in ("A565_brain_disease", "A566_als_nygc", "A568_psych_regions_compass"))


def coupling(folder, run):
    r = pd.read_csv(folder / run / "details/body.csv", index_col=0).loc["coupling (d*)"]
    return r.estimate, r.lo, r.hi


def every_collection(ax):
    second = pd.read_csv(A565 / "posthoc/c4e_second_controls_30_65.csv").set_index("run").filter(like="HBCC BD minus MSSM", axis=0).iloc[0]
    rows = [("Alzheimer's (1)", *coupling(A565, "AD_mssm"), 0), ("Alzheimer's (2)", *coupling(A565, "AD_radc"), 0), ("Alzheimer's (3)", *coupling(A565, "AD_seaad_dlpfc"), 0),
            ("Alzheimer's (4)", *coupling(A565, "AD_seaad_mtg"), 0), ("Lewy body", *coupling(A565, "DLBD_mssm"), 0), ("Parkinson's (1)", *coupling(A565, "PD_mssm"), 0),
            ("vascular dementia", *coupling(A565, "VaD_mssm"), 0), ("schizophrenia (1)", *coupling(A565, "SCZ_mssm"), 0), ("schizophrenia (2)", *coupling(A565, "SCZ_hbcc"), 0),
            ("bipolar", *coupling(A565, "BD_hbcc"), 0),
            ("Parkinson's (2)", *coupling(A565, "PD_regions"), 1), ("ALS", *coupling(A566, "als_vs_control"), 1), ("psychosis", *coupling(A568, "psychosis"), 1),
            ("depression", *coupling(A568, "depression"), 1)]
    names, est, lo, hi, kind = zip(*rows)
    called = [n in ("schizophrenia (2)", "bipolar") for n in names]  # the only two that compass calls: one bank, see B
    y = pf.intervals(ax, names, est, lo, hi, groups=kind, colors=[ORANGE if c else BLUE for c in called], margin=0.15, group_gap=1.3, ms=4.4, filled=called)
    ax.text(-0.56, y[0] + 0.75, "cell types of the cortex", color=GREY, ha="left", va="center", fontsize=pf.small())
    ax.text(-0.56, y[10] + 0.75, "regions of one brain", color=GREY, ha="left", va="center", fontsize=pf.small())
    ax.text(0.06, (y[8] + y[9]) / 2, "one brain bank,\nsee B", color=ORANGE, ha="left", va="center", fontsize=pf.small())
    ax.set(xlim=(-0.58, 0.36), ylim=(-0.7, y[0] + 1.2), xlabel="coupling change, cases minus controls")
    ax.set_xticks([-0.4, -0.2, 0, 0.2])
    print(pd.DataFrame(rows).round(3).to_string(), "second bank", second[["d_star", "lo", "hi"]].round(3).tolist())


def second_bank(ax):
    t = pd.read_csv(A565 / "posthoc/c4e_second_controls_30_65.csv").set_index("run")
    get = lambda key: t.filter(like=key, axis=0).iloc[0]
    rows = [("bipolar donors\nof that bank", get("HBCC BD minus MSSM"), ORANGE), ("controls\nof that bank", get("HBCC control minus MSSM"), DGREY)]
    pf.intervals(ax, [r[0] for r in rows], [r[1].d_star for r in rows], [r[1].lo for r in rows], [r[1].hi for r in rows], colors=[r[2] for r in rows], ms=5, lw=1.5)
    ax.text(0, 1.72, "controls of\nanother bank", color=GREY, ha="center", va="bottom", fontsize=pf.small())
    ax.set(xlim=(-0.4, 0.75), ylim=(-0.6, 1.65), xlabel="coupling minus that of another bank's controls")
    ax.set_xticks([-0.3, 0, 0.3, 0.6])


def errors():
    """arm -> internal time minus hour of death (h), turned by the controls' mean offset."""
    d = pd.read_csv(DATA / "figS8_hours.csv")
    late = {arm: (q.internal_h - q.tod).to_numpy() for arm, q in d.groupby("arm")}
    offset = np.angle(np.exp(2j * np.pi * late["control"] / 24).mean()) * 12 / np.pi
    late = {arm: (x - offset + 12) % 24 - 12 for arm, x in late.items()}
    print({arm: (len(x), "within 4 h", round(float((abs(x) <= 4).mean()), 2)) for arm, x in late.items()})
    return late


def rose(ax, late, title, color):
    pf.rose(ax, late, color=color, bins=8, reference=1.0, rmax=3.2, start=-1.5, tick_labels=["same hour", "+6", "12 h", "-6"])
    ax.set_title(title, color=color, pad=2)


def gene_sets(ax):
    s = pd.read_csv(A568 / "hour_of_death/sets.csv")
    o = pd.read_csv(A568 / "hour_of_death/by_group.csv").set_index("group").loc["difference"]
    get = lambda f: s[s.family == f].difference.dropna().to_numpy()
    pf.null_strip(ax, [""], [o.link], {"matched": [get("matched")], "stress": [get("responsive")]}, colors=[RED], ms=6)
    ax.axvline(0, color="#cccccc", lw=0.7, zorder=0)
    ax.text(o.link, 0.1, "clock", color=RED, ha="center", va="bottom")
    ax.text(np.quantile(get("matched"), 0.95), 0.36, "95 %", color="#6E6E6E", ha="center", va="bottom", fontsize=pf.small())
    ax.text(ax.get_xlim()[0], 0.36, "matched genes", color="#8a8a8a", ha="left", va="bottom", fontsize=pf.small())
    ax.text(ax.get_xlim()[0], -0.42, "stress genes", color="#6E6E6E", ha="left", va="top", fontsize=pf.small())
    ax.set(ylim=(-0.62, 0.6), xlabel="agreement with the hour of death\nlost in psychosis")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)


def main():
    pf.use_style("journal")
    lay = pf.Layout("AABBBB;AACCDD;AAEEEE", width=pf.DOUBLE_COLUMN, row_heights=[20, 44, 22], hgap=9, wgap=8, align=None)
    ax = lay.axes
    every_collection(ax["A"])
    second_bank(ax["B"])
    late = errors()
    rose(ax["C"], late["control"], "controls", DGREY)
    rose(ax["D"], late["case"], "psychosis", RED)
    ax["C"].text(1.12, -0.03, "internal time later than the hour of death [h]", transform=ax["C"].transAxes, ha="center", va="top").set_in_layout(False)
    x, y = pf.on_clock(9.5, 0.36)
    ax["C"].text(x, y, "no\nrelation", color=INK, ha="left", va="top", fontsize=pf.small(), linespacing=0.9)
    gene_sets(ax["E"])
    save(lay.finalize(), "figS8")


if __name__ == "__main__":
    main()
