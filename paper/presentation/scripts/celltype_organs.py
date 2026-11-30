"""Slide figures (results, organisation in health, 3.2a / 3.2b): cell types of each organ on the organ's time, one by one.

Per organ (one panel), every fine cell type scored in A429 / A442 (most with >= 20 donors; 7 types with 9-19): peak time of its clock genes relative to the organ's
host [h] (+ = later; the clocksync offset, > 0 advanced, drawn negated), point and 90 % donor-bootstrap interval. Types
grouped and coloured by family (stromal-vascular, parenchyma / epithelial, myeloid / blood, lymphocyte pool).
Grey bar behind each type: what random gene sets reach for that type (5-95 % of 100 expression-matched companion sets,
same donors and pipeline). Star: the type's peak lies beyond that range (the per-type test).
A. A429 / A437 organs (lung, heart, colon, kidney, liver; companions registered in A437, H437.1: 2 of 81 beyond).
B. A442 organs (breast, small intestine, adipose, muscle, pancreas; companions post hoc, 2 of 58 beyond).
Detection power of a single shifted type at these donor counts (A443 spike-ins): 1 h 1 %, 2 h 33 %, 3 h 54 %.

Status: A437 registered (NOT BLIND for the A429 values; companions blind); A442 post hoc companion offsets (descriptive).
Data: exploratory/celltype_organ_atlas/output/{a437_types.csv, a442/a442_posthoc_types.csv, a442/a442_labels.csv}.
Output: presentation/figures/celltype_organs/celltype_organs_{a,b}.{svg,png} (wide).

    python scripts/celltype_organs.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import paperfig as pf

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/celltype_organ_atlas/output"
OUT = PAPER / "presentation" / "figures" / "celltype_organs"
TAB = sns.color_palette().as_hex()
FAMILY = {"stromal-vascular": TAB[5], "parenchyma/epithelial": TAB[4], "myeloid/blood": TAB[1], "lymphocyte": TAB[9]}
FAMILY_LABEL = {"stromal-vascular": "stromal-vascular", "parenchyma/epithelial": "parenchyma, epithelium",
                "myeloid/blood": "myeloid", "lymphocyte": "lymphocytes"}
SETS = {"a": ["lung", "heart", "colon", "kidney", "liver"],
        "b": ["breast", "small_intestine", "adipose", "muscle", "pancreas"]}
ORGAN_LABEL = {"small_intestine": "small intestine"}
SHORT = {  # long census labels shortened for the axis
    "luminal adaptive secretory precursor cell of mammary gland": "luminal progenitor",
    "luminal epithelial cell of mammary gland": "luminal epithelium",
    "luminal hormone-sensing cell of mammary gland": "luminal hormone-sensing",
    "mammary gland epithelial cell": "mammary epithelium",
    "alternatively activated macrophage": "macrophage, alternative",
    "endothelial cell of lymphatic vessel": "lymphatic endothelium",
    "vascular associated smooth muscle cell": "vascular smooth muscle",
    "skeletal muscle satellite stem cell": "satellite cell",
    "plasmacytoid dendritic cell": "plasmacytoid DC",
    "conventional dendritic cell": "conventional DC",
    "blood vessel endothelial cell": "blood vessel endothelium",
    "capillary endothelial cell": "capillary endothelium",
    "endothelial cell of artery": "arterial endothelium",
    "vein endothelial cell": "venous endothelium",
    "endothelial cell": "endothelium",
    "epithelial cell of lower respiratory tract": "lower airway epithelium",
    "CD1c-positive myeloid dendritic cell": "CD1c+ DC",
    "pancreatic acinar cell": "acinar", "pancreatic ductal cell": "ductal", "pancreatic stellate cell": "stellate",
    "pancreatic A cell": "alpha", "pancreatic D cell": "delta", "type B pancreatic cell": "beta",
}
XLIM = 6.0


def load() -> pd.DataFrame:
    a = pd.read_csv(SRC / "a437_types.csv")
    b = pd.read_csv(SRC / "a442/a442_posthoc_types.csv")
    lab = pd.read_csv(SRC / "a442/a442_labels.csv").query("enters").drop_duplicates(["organ", "fine_type"])
    b = b.merge(lab[["organ", "fine_type", "family"]], left_on=["organ", "type"], right_on=["organ", "fine_type"])
    n = pd.read_csv(SRC / "a442/a442_types.csv")[["organ", "type", "n"]].rename(columns={"n": "donors"})
    b = b.merge(n, on=["organ", "type"])
    cols = ["organ", "type", "family", "donors", "offset_h", "offset_lo", "offset_hi", "companion_q05", "companion_q95",
            "ci_excludes_0", "beyond_companions"]
    d = pd.concat([a[cols], b[cols]], ignore_index=True)
    # peak time = negated clocksync offset (interval and companion range swap ends)
    d = d.assign(peak=-d.offset_h, lo=-d.offset_hi, hi=-d.offset_lo, band_lo=-d.companion_q95, band_hi=-d.companion_q05)
    d["label"] = d.type.map(lambda t: SHORT.get(t, t))
    d["fam_rank"] = d.family.map({f: i for i, f in enumerate(FAMILY)})
    return d.sort_values(["organ", "fam_rank", "peak"], ascending=[True, True, False]).reset_index(drop=True)


def panel(ax, x: pd.DataFrame, organ: str, nmax: int):
    y = np.arange(len(x))[::-1] + (nmax - len(x))
    ax.axvline(0, color=pf.GREY, lw=0.8, ls="--", zorder=1)
    for yi, (_, r) in zip(y, x.iterrows()):
        c = FAMILY[r.family]
        ax.fill_between([max(r.band_lo, -XLIM), min(r.band_hi, XLIM)], yi - 0.38, yi + 0.38, color="#e6e6e6", lw=0,
                        zorder=0)
        ax.plot([max(r.lo, -XLIM), min(r.hi, XLIM)], [yi, yi], color=c, lw=1.4, zorder=2)
        ax.scatter([np.clip(r.peak, -XLIM, XLIM)], [yi], s=22, color=c, zorder=3)
        if r.beyond_companions:
            ax.annotate("*", (XLIM * 0.93, yi), ha="center", va="center", fontsize=13, color="#222222")
    ax.set_yticks(y, x.label, fontsize=7.5)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.8, nmax - 0.2)
    ax.set_xlim(-XLIM, XLIM)
    ax.set_xticks([-6, -3, 0, 3, 6])
    ax.set_title(ORGAN_LABEL.get(organ, organ), fontsize=12, color="#222222")
    ax.set_xlabel("peak time [h]", fontsize=10)
    for s in ("left",):
        ax.spines[s].set_visible(False)


def figure(d: pd.DataFrame, key: str):
    organs = SETS[key]
    sub = d[d.organ.isin(organs)]
    nmax = sub.organ.value_counts().max()
    lay = pf.Layout.slide("ABCDE;LLLLL", kind="wide", row_heights=[1, 0.07])
    for k, o in zip("ABCDE", organs):
        panel(lay.axes[k], sub[sub.organ == o], o, nmax)
    h = [Line2D([], [], ls="", marker="o", ms=6, color=c, label=FAMILY_LABEL[f]) for f, c in FAMILY.items()]
    h += [Patch(facecolor="#e6e6e6", lw=0, label="random gene sets, 5-95 %"),
          Line2D([], [], ls="", marker="$*$", ms=9, color="#222222", label="beyond random genes")]
    L = lay.axes["L"]
    L.legend(handles=h, loc="center", ncol=len(h), frameon=False, fontsize=10, handletextpad=0.3, columnspacing=1.2)
    L.axis("off")
    fig = lay.finalize()
    print(key, pf.collisions(fig))
    pf.save(fig, OUT / f"celltype_organs_{key}")


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    d = load()
    s = d.groupby("organ").agg(types=("type", "size"), band_lo=("band_lo", "median"), band_hi=("band_hi", "median"),
                               ci_excl0=("ci_excludes_0", "sum"), beyond=("beyond_companions", "sum"))
    print(s.round(2).to_string())
    print(d[d.beyond_companions][["organ", "type", "peak", "lo", "hi"]].round(2).to_string(index=False))
    for k in SETS:
        figure(d, k)


if __name__ == "__main__":
    main()
