"""Slide figures (results, organisation in health, 3.2a / 3.2b): cell types of each organ on the organ's clock face.

One half clock face per organ, as the organ map (slide 1.1): angle = peak time of a fine cell type's clock genes
relative to the organ's host [h] (+ = later, clockwise; the clocksync offset, > 0 advanced, drawn negated), radius =
relative amplitude (gain, linear). Bars: 90 % donor-bootstrap intervals (200 draws) of the peak time (arc) and of the
gain (radial). Colours: cell families (stromal-vascular, parenchyma / epithelium, myeloid, lymphocytes).
Grey wedge: typical reach of random gene sets in that organ (median over the organ's types of the 5-95 % range of 100
expression-matched companion sets per type). Black ring and label: type beyond its own companion range (per-type test;
its own range can be narrower than the organ's typical one).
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
    for r in x[x.beyond_companions].itertuples():
        p = xy(r.peak, r.gain)
        ax.scatter(*p, s=90, facecolor="none", edgecolor="#222222", lw=1.1, zorder=4)
        ax.annotate(r.label, p, xytext=(14 if r.peak > 0 else -14, 16), textcoords="offset points",
                    ha="left" if r.peak > 0 else "right", fontsize=10, color="#222222",
                    arrowprops=dict(arrowstyle="-", color="#222222", lw=0.6, shrinkA=1, shrinkB=5))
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
