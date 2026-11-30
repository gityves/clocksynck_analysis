"""Slide figures (results, organisation in health, 3.2a / 3.2b): cell types of each organ on the organ's clock face.

One half clock face per organ, as the organ map (slide 1.1): angle = peak time of a fine cell type's clock genes
relative to the organ's host [h] (+ = later, clockwise; the clocksync offset, > 0 advanced, drawn negated), radius =
relative amplitude (gain, linear). Bars: 90 % donor-bootstrap intervals (200 draws) of the peak time (arc) and of the
gain (radial). Colours: cell families (stromal-vascular, parenchyma / epithelium, myeloid, lymphocytes).
Grey wedge: typical reach of random gene sets in that organ (median over the organ's types of the 5-95 % range of 100
expression-matched companion sets per type). Black ring: type beyond its own companion range (per-type test; its own
range can be narrower than the organ's typical one). Labels: ringed types and one or two landmark types per organ
(ANCHORS); types below 20 donors carry their donor count.
A. A429 / A437 organs (lung, heart, colon, kidney, liver; companions registered in A437, H437.1: 2 of 81 beyond).
B. A442 organs (breast, small intestine, adipose, muscle, pancreas; companions post hoc, 2 of 58 beyond).

Status: A437 registered (NOT BLIND for the A429 values; companions blind); A442 post hoc companion offsets (descriptive).
Data: exploratory/celltype_organ_atlas/output/{a437_types.csv, a437_boot.parquet, a442/a442_types.csv,
a442/a442_boot.parquet, a442/a442_posthoc_types.csv, a442/a442_labels.csv}.
Output: presentation/figures/celltype_faces/celltype_faces_{a,b}.{svg,png} (wide);
presentation/output/celltype_faces/types.csv (per-type aggregates as drawn).

    python scripts/celltype_faces.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Wedge

import paperfig as pf
from celltype_organs import FAMILY, FAMILY_LABEL, ORGAN_LABEL, SETS, SHORT, load
from gtex_organ_map import HOURS, face

PAPER = Path(__file__).resolve().parents[2]
SRC = PAPER / "exploratory/celltype_organ_atlas/output"
OUT = PAPER / "presentation" / "figures" / "celltype_faces"
TAB_OUT = PAPER / "presentation" / "output" / "celltype_faces"
RMAX = 2.8
ANCHORS = {  # landmark types labelled per organ (one stromal, one parenchymal; user, 2026-11-30), plus Kupffer cells
    "lung": ("fibroblast", "AT2"), "heart": ("fibroblast", "ventricular myocyte"), "colon": ("fibroblast", "colonocyte"),
    "kidney": ("endothelial cell", "proximal tubule"), "liver": ("hepatocyte MZ", "Kupffer cell"),
    "breast": ("fibroblast",), "small_intestine": ("fibroblast", "enterocyte"),
    "adipose": ("endothelial cell", "adipocyte"), "muscle": ("fibroblast", "fast myofibre"),
    "pancreas": ("pancreatic stellate cell", "pancreatic acinar cell"),
}


def wrap(h):
    return (np.asarray(h, float) + 12) % 24 - 12


def gains() -> pd.DataFrame:
    """Point log gain and its 90 % bootstrap interval per organ x type."""
    pts = pd.concat([pd.read_csv(SRC / "a437_types.csv")[["organ", "type", "log_gain"]],
                     pd.read_csv(SRC / "a442/a442_types.csv")[["organ", "type", "log_gain"]]])
    boot = pd.concat([pd.read_parquet(SRC / "a437_boot.parquet"), pd.read_parquet(SRC / "a442/a442_boot.parquet")])
    b = boot.merge(pts, on=["organ", "type"], suffixes=("_b", ""))
    b["dev"] = b.log_gain_b - b.log_gain
    q = b.groupby(["organ", "type"]).dev.quantile([0.05, 0.95]).unstack()
    out = pts.set_index(["organ", "type"]).join(q)
    return out.assign(gain=np.exp(out.log_gain), gain_lo=np.exp(out.log_gain + out[0.05]),
                      gain_hi=np.exp(out.log_gain + out[0.95]))[["gain", "gain_lo", "gain_hi"]].reset_index()


def xy(peak_h, r):
    th = np.asarray(peak_h) / HOURS  # peak time, clockwise from the top
    return np.asarray(r) * np.sin(th), np.asarray(r) * np.cos(th)


def callouts(ax, lab: pd.DataFrame):
    """Labels in a column on each side of the face (left: earlier peaks), stacked top-down, joined by leader lines."""
    lab = lab.assign(px=xy(lab.peak, lab.gain)[0], py=xy(lab.peak, lab.gain)[1])
    for side, part in ((-1, lab[lab.peak < 0]), (1, lab[lab.peak >= 0])):
        part = part.sort_values("py", ascending=False)
        for i, r in enumerate(part.itertuples()):
            tx, ty = side * 1.02 * RMAX, (0.95 - 0.2 * i) * RMAX
            text = f"{r.label} ({r.donors} donors)" if r.donors < 20 else r.label
            ax.annotate(text, (r.px, r.py), xytext=(tx, ty), ha="right" if side < 0 else "left", va="center",
                        fontsize=9.5, color="#222222", zorder=5, annotation_clip=False,
                        arrowprops=dict(arrowstyle="-", color="#555555", lw=0.6, shrinkA=2, shrinkB=4))


def panel(ax, x: pd.DataFrame, organ: str):
    face(ax, RMAX, label_h=5.0, labelled=(1.0, 2.0))
    lo, hi = x.band_lo.median(), x.band_hi.median()
    ax.add_patch(Wedge((0, 0), RMAX, 90 - hi / HOURS * 180 / np.pi, 90 - lo / HOURS * 180 / np.pi, color="#efefef",
                       lw=0, zorder=0))
    for r in x.itertuples():
        c = FAMILY[r.family]
        ax.plot(*xy([r.peak] * 2, [r.gain_lo, min(r.gain_hi, RMAX)]), color=c, lw=0.9, alpha=0.45, zorder=2)
        u = np.linspace(max(r.lo, -6), min(r.hi, 6), 30)
        ax.plot(*xy(u, np.full_like(u, r.gain)), color=c, lw=0.9, alpha=0.45, zorder=2)
    px, py = xy(x.peak, x.gain)
    ax.scatter(px, py, s=36, c=[FAMILY[f] for f in x.family], edgecolor="white", lw=0.4, zorder=3)
    ring = x[x.beyond_companions]
    rx, ry = xy(ring.peak, ring.gain)
    ax.scatter(rx, ry, s=90, facecolor="none", edgecolor="#222222", lw=1.1, zorder=4)
    lab = x[x.beyond_companions | x.type.isin(ANCHORS.get(organ, ()))]
    callouts(ax, lab)
    ax.set_title(ORGAN_LABEL.get(organ, organ), fontsize=12, color="#222222")


def figure(d: pd.DataFrame, key: str):
    lay = pf.Layout.slide("ABC;DEL", kind="wide")
    for k, o in zip("ABCDE", SETS[key]):
        panel(lay.axes[k], d[d.organ == o], o)
    h = [Line2D([], [], ls="", marker="o", ms=6, color=c, label=FAMILY_LABEL[f]) for f, c in FAMILY.items()]
    h += [Patch(facecolor="#efefef", lw=0, label="random gene sets, typical 5-95 %"),
          Line2D([], [], ls="", marker="o", ms=9, mfc="none", mec="#222222", label="beyond its random genes")]
    L = lay.axes["L"]
    L.legend(handles=h, loc="center", ncol=1, frameon=False, fontsize=11, handletextpad=0.4)
    L.axis("off")
    fig = lay.finalize()
    print(key, pf.collisions(fig))
    pf.save(fig, OUT / f"celltype_faces_{key}")


def main():
    pf.use_style("slide")
    OUT.mkdir(parents=True, exist_ok=True)
    TAB_OUT.mkdir(parents=True, exist_ok=True)
    d = load().merge(gains(), on=["organ", "type"], how="left")
    assert d.gain.notna().all()
    d.drop(columns=["fam_rank"]).to_csv(TAB_OUT / "types.csv", index=False)
    print(f"{len(d)} types; gain {d.gain.min():.2f}-{d.gain.max():.2f}; gain_hi > RMAX: {(d.gain_hi > RMAX).sum()}")
    for k in SETS:
        figure(d, k)


if __name__ == "__main__":
    main()
