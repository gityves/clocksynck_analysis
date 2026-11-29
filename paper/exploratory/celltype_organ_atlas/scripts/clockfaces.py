"""A429 exploratory figure: one clock face per organ (angle = phase offset relative to the organ, clockwise = later;
radius = gain), fine types coloured by family, 90 % intervals as arcs and radial bars. Descriptive (A429 gates not met).

    python clockfaces.py
Output: ../output/a429_clockfaces.png
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "output"
COL = {"stromal-vascular": "#1b7837", "parenchyma/epithelial": "#2166ac", "myeloid/blood": "#d6604d",
       "lymphocyte": "#888888"}


def main():
    s = pd.read_csv(OUT / "score_types.csv")
    lab = pd.read_csv(OUT / "a429_labels.csv").drop_duplicates(["organ", "fine_type"]).set_index(["organ", "fine_type"]).family
    s["family"] = [lab.get((o, t), "lymphocyte" if t == "lymphocytes" else "parenchyma/epithelial")
                   for o, t in zip(s.organ, s.type)]
    organs = list(dict.fromkeys(s.organ))
    fig, axes = plt.subplots(1, len(organs), figsize=(4.2 * len(organs), 5), subplot_kw=dict(projection="polar"))
    for ax, o in zip(axes, organs):
        x = s[s.organ == o]
        ax.set_theta_zero_location("N"), ax.set_theta_direction(-1)
        for _, r in x.iterrows():
            th = 2 * np.pi * r.offset_h / 24
            g = np.exp(r.log_gain)
            c = COL.get(r.family, "#2166ac")
            if np.isfinite(r.offset_lo) and np.isfinite(r.offset_hi):
                ax.plot(np.linspace(2 * np.pi * r.offset_lo / 24, 2 * np.pi * r.offset_hi / 24, 30), [g] * 30, c=c, lw=0.8,
                        alpha=0.5)
            ax.plot([th, th], [np.exp(r.log_gain_lo), np.exp(r.log_gain_hi)], c=c, lw=0.8, alpha=0.5)
            ax.scatter(th, g, s=14 + r.donors / 4, c=c, zorder=3)
            if g > 1.4 or g < 0.7 or abs(r.offset_h) > 1.2:
                ax.text(th, g * 1.08, r.type, fontsize=6.5, ha="center", va="bottom", color=c)
        ax.set_rmax(2.6), ax.set_rticks([0.5, 1, 2]), ax.set_rlabel_position(135)
        ax.set_xticks(2 * np.pi * np.arange(0, 24, 3) / 24)
        ax.set_xticklabels([f"{h:+d} h" if h <= 12 else f"{h - 24:+d} h" for h in range(0, 24, 3)], fontsize=7)
        ax.tick_params(labelsize=7)
        ax.set_title(f"{o} ({len(x)} types)", fontsize=10)
    hs = [plt.Line2D([], [], marker="o", ls="", c=c, label=k) for k, c in COL.items()]
    fig.legend(handles=hs, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("A429 (descriptive): clock phase (angle, relative to organ) and gain (radius) per cell type", fontsize=11)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    fig.savefig(OUT / "a429_clockfaces.png", dpi=150)


if __name__ == "__main__":
    main()
