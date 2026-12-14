"""A496 stage 1 (mouse data only; no tumour or human expression read): clock-driven vs system-driven output genes from
Manella et al. 2021 (GSE159135; hepatocyte Bmal1 KO (Alb-Cre Bmal1 fl/fl, BLKO) vs Alb-Cre controls, ad libitum,
ZT0-22 every 2 h, 2 mice per point, liver).

Per gene: cosinor on log2(CPM + 1) in each genotype (F-test p, half-amplitude a in log2, acrophase).
  clock-driven : control p < 0.01, a_ctrl >= 0.25; BLKO p > 0.05 or a_KO < a_ctrl / 3 (the rhythm needs the hepatocyte clock)
  system-driven: control p < 0.01, a_ctrl >= 0.25; BLKO p < 0.01, a_KO >= a_ctrl / 2, |phase difference| <= 3 h
Genes: mean log2 CPM >= 3 in controls; clock, clock-like and responsive genes removed; human symbol = upper-cased mouse
symbol (A48 convention, `clocksync.genes.canonical`).
Waveform in the human clock frame: amplitude = a_ctrl x ln 2; acrophase = mouse acrophase + offset, offset = circular mean
over the 14 clock genes (rhythmic in controls) of (GTEx waveform phase - mouse control acrophase).

    python -I classes.py   -> output/classes/{cosinor.csv, classes.csv, offset.csv}
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A401_cancer_timekeeping/scripts"))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import a401 as U  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES  # noqa: E402
from clocksync.genes import CLOCK_GENES, canonical  # noqa: E402

DATA = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/manella2021")
OUT = HERE.parents[1] / "output" / "classes"
FILES = {"ctrl": "GSE159135_Liver_AlbCre_reads.xlsx", "ko": "GSE159135_Liver_BLKO_reads.xlsx"}
BASE = U.BASE
EXCLUDE = set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES)


def read(geno: str) -> tuple[pd.DataFrame, np.ndarray]:
    x = pd.read_excel(DATA / FILES[geno], index_col=0)
    cols = [c for c in x.columns if c.endswith(".raw") and "_AL_" in c]
    X = x[cols].astype(float)
    X = X.groupby(X.index.astype(str)).sum()
    zt = np.array([float(c.split("_AL_")[1].split(".")[0][:-1]) for c in cols])
    return X, zt


def cosinor(X: pd.DataFrame, zt: np.ndarray) -> pd.DataFrame:
    Y = np.log2(X / X.sum(0) * 1e6 + 1).to_numpy()
    w = 2 * np.pi * zt / 24
    M = np.column_stack([np.ones(len(zt)), np.cos(w), np.sin(w)])
    B, *_ = np.linalg.lstsq(M, Y.T, rcond=None)
    fit = M @ B
    rss1 = ((Y.T - fit) ** 2).sum(0)
    rss0 = ((Y.T - Y.T.mean(0)) ** 2).sum(0)
    n = len(zt)
    F = ((rss0 - rss1) / 2) / (rss1 / (n - 3))
    return pd.DataFrame({"mean": B[0], "amp": np.hypot(B[1], B[2]), "acro_h": (np.arctan2(B[2], B[1]) * 12 / np.pi) % 24,
                         "p": stats.f.sf(F, 2, n - 3)}, index=X.index)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (Xc, zc), (Xk, zk) = read("ctrl"), read("ko")
    c, k = cosinor(Xc, zc), cosinor(Xk, zk)
    T = c.add_suffix("_ctrl").join(k.add_suffix("_ko"), how="inner")
    T["human"] = [canonical(str(g).upper()) for g in T.index]
    T.to_csv(OUT / "cosinor.csv")
    # offset: GTEx waveform phase minus mouse control acrophase over the clock genes rhythmic in controls
    psi = dict(zip(BASE.genes, BASE.psi))
    ck = T[T.human.isin(BASE.genes) & (T.p_ctrl < 0.01)]
    d = np.array([psi[h] - a * np.pi / 12 for h, a in zip(ck.human, ck.acro_h_ctrl)])
    off = float(np.angle(np.mean(np.exp(1j * d))))
    pd.DataFrame([dict(offset_h=off * 12 / np.pi, resultant=float(abs(np.mean(np.exp(1j * d)))), clock_genes=len(ck))]).to_csv(
        OUT / "offset.csv", index=False)
    E = T[(T.mean_ctrl >= 3) & ~T.human.isin(EXCLUDE)].copy()
    rhy = (E.p_ctrl < 0.01) & (E.amp_ctrl >= 0.25)
    dph = np.abs(((E.acro_h_ko - E.acro_h_ctrl + 12) % 24) - 12)
    E["class"] = np.where(rhy & ((E.p_ko > 0.05) | (E.amp_ko < E.amp_ctrl / 3)), "clock_driven",
                          np.where(rhy & (E.p_ko < 0.01) & (E.amp_ko >= E.amp_ctrl / 2) & (dph <= 3), "system_driven", ""))
    C = E[E["class"] != ""].copy()
    C["amp"] = C.amp_ctrl * np.log(2)
    C["acro_h"] = (C.acro_h_ctrl + off * 12 / np.pi) % 24
    C = C.reset_index(names="mouse").drop_duplicates("human")
    C[["human", "mouse", "class", "amp", "acro_h", "amp_ctrl", "amp_ko", "p_ctrl", "p_ko", "mean_ctrl"]].rename(
        columns={"human": "gene"}).to_csv(OUT / "classes.csv", index=False)
    print(f"offset {off * 12 / np.pi:.2f} h over {len(ck)} clock genes; expressed {len(E)}; rhythmic {int(rhy.sum())}")
    print(C["class"].value_counts().to_string())
    print(C.groupby("class").amp.describe().round(3).to_string())


if __name__ == "__main__":
    main()
