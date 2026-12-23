"""Shared by the manuscript figures: paths, entity colours, saving. One colour per entity in every figure
(skill paper-figures)."""
from pathlib import Path

import pandas as pd
import seaborn as sns

import paperfig as pf

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
EXP, RESULTS, PRESENTATION = PAPER / "exploratory", PAPER / "results", PAPER / "presentation"
OUT, DATA = HERE / "output", HERE / "data"  # figures; aggregates computed for figures only (never per GTEx donor)
TAB = sns.color_palette().as_hex()
BLUE, ORANGE, GREEN, RED, PURPLE, BROWN, PINK, DGREY, OLIVE, CYAN = TAB
INK, GREY, LIGHT, NULL_MATCHED, NULL_RESPONSIVE = "#222222", "#7f7f7f", "#cccccc", "#BBBBBB", "#6E6E6E"

# compass manifestations: the same colour and marker wherever they are named
MANIFESTATION = {"steady": DGREY, "quieter": CYAN, "noisier": OLIVE, "shifted": ORANGE, "reordered": RED,
                 "detached": PURPLE, "unpatterned": LIGHT}
CELL = {"stromal-vascular": BROWN, "macrophage": ORANGE, "lymphocyte": CYAN, "epithelial": GREEN,
        "cancer": PURPLE, "other": OLIVE}


def csv(path, **kw) -> pd.DataFrame:
    """Read an output table; `path` relative to paper/."""
    return pd.read_csv(PAPER / path, **kw)


def save(fig, name: str):
    """svg, pdf and png of a finished figure; prints what still collides."""
    OUT.mkdir(exist_ok=True)
    found = pf.collisions(fig)
    print(name, "collisions:", found if found else "none", "| outside the axes (panel, marks, intervals):", pf.clipped(fig) or "none")
    pf.save(fig, OUT / name, formats=["svg", "pdf", "png"])
