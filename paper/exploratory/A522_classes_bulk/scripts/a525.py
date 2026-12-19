"""A525: oesophageal cancer's high bulk pairing beside detached cancer cells: a tension or the precision of 13 pairs?

Registered in paper/docs/registered_experiments.md (A525). The A138 H138.4 / A401 bulk pairing (TCGA tumour vs matched
normal, recount3) for ESCA and STAD, rebuilt by the A401 path; excess = statistic minus its own pairing-null mean.
H525.1: patient bootstrap of the excess (2,000 per cancer), ESCA minus STAD. Descriptive: histology counts and the
ESCA adenocarcinoma-only pairing.

    python a525.py      -> output/a525/{tests,bootstrap,histology}.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "output" / "a525"
EXP = HERE.parents[1]
PAPER = EXP.parent
sys.path[:0] = [str(PAPER), str(EXP / "A138_cancer_estimability/scripts"), str(PAPER / "results/figure_5/scripts/cancer")]
import q3_lib as q  # noqa: E402
import _shared as sh  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import cohort_states  # noqa: E402

PAIR_I = {"STAD": 10, "ESCA": 11}  # A401 seed indices of the pairing nulls
N_BOOT, N_PERM = 2000, 10_000
MD = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/tcga/recount3/ESCA/tcga.tcga.ESCA.MD.gz")
ADENO, SQUAMOUS = {"8140/3", "8480/3"}, {"8070/3", "8071/3", "8083/3"}
SC_ESCA = EXP / "A470_compass_port_check/output/e3_frames/ESCA.parquet"


def stat_null(case, rf, rng=None, n_perm=0):
    bt, vt, bn, vn = cohort_states(case, rf, True, q.WF)
    za, zb = q.centred_complex(bt), q.centred_complex(bn)
    obs = q.corr_stat(za, vt, zb, vn)
    null = q.perm_null(za, vt, zb, vn, n_perm, rng) if n_perm else None
    return obs, null


def main():
    limit_threads()
    OUT.mkdir(parents=True, exist_ok=True)
    b = sh.tcga_builder()
    frames, rows, boots = {}, [], {}
    for c, i in PAIR_I.items():
        samples, _ = b.build([c])
        case, rf = sh.pair_frames(samples, c)
        frames[c] = (case, rf)
        obs, null = stat_null(case, rf, np.random.default_rng([138, 4, 0, i]), N_PERM)  # A401 stream: reproduces
        nm = float(np.nanmean(null))
        rng = np.random.default_rng([525, 1, i])
        bs = np.empty(N_BOOT)
        n = len(case)
        for r in range(N_BOOT):
            k = rng.integers(0, n, n)
            ck, rk = case.iloc[k].copy(), rf.iloc[k].copy()
            ck.index = rk.index = [f"b{j}" for j in range(n)]
            bs[r] = stat_null(ck, rk)[0] - nm
        boots[c] = bs
        rows.append(dict(cancer=c, pairs=n, statistic=obs, null_mean=nm, excess=obs - nm,
                         excess_lo90=float(np.quantile(bs, .05)), excess_hi90=float(np.quantile(bs, .95))))
    t = pd.DataFrame(rows)
    d = boots["ESCA"] - boots["STAD"]
    diff = dict(cancer="ESCA - STAD", excess=float(t.excess[t.cancer == "ESCA"].iloc[0] - t.excess[t.cancer == "STAD"].iloc[0]),
                excess_lo90=float(np.quantile(d, .05)), excess_hi90=float(np.quantile(d, .95)))
    diff["H525_1"] = "within precision" if diff["excess_lo90"] <= 0 <= diff["excess_hi90"] else "tension stands"
    t = pd.concat([t, pd.DataFrame([diff])], ignore_index=True)

    # histology (counts only) and the adenocarcinoma-only pairing
    md = pd.read_csv(MD, sep="\t", low_memory=False, usecols=["tcga_barcode", "cgc_case_icd_o3histology"])
    md["unit"] = md.tcga_barcode.str[:12]
    hist = md.drop_duplicates("unit").set_index("unit").cgc_case_icd_o3histology
    case, rf = frames["ESCA"]
    h = hist.reindex(case.index)
    adeno = h.index[h.isin(ADENO)]
    hrows = [dict(side="TCGA bulk pairs", group="adenocarcinoma", n=int(h.isin(ADENO).sum())),
             dict(side="TCGA bulk pairs", group="squamous", n=int(h.isin(SQUAMOUS).sum())),
             dict(side="TCGA bulk pairs", group="other / missing", n=int((~h.isin(ADENO | SQUAMOUS)).sum()))]
    sc = pd.read_parquet(SC_ESCA, columns=["donor", "compartment"])
    sc = sc[sc.compartment.str.startswith("tumour")]
    coh = sc.drop_duplicates("donor").donor.str.split("|").str[0].value_counts()
    for k, v in coh.items():
        hrows.append(dict(side="single-cell ESCA (E3 frame)", group={"GSE160269": "squamous (ESCC cohort)",
                          "SRP567887": "mixed, poorly labelled"}.get(k, "unlabelled"), cohort=k, n=int(v)))
    pd.DataFrame(hrows).to_csv(OUT / "histology.csv", index=False)
    if len(adeno) >= 10:
        obs, null = stat_null(case.loc[adeno], rf.loc[adeno], np.random.default_rng([525, 2]), N_PERM)
        x = null[np.isfinite(null)]
        ad = dict(cancer="ESCA adenocarcinoma only", pairs=len(adeno), statistic=obs, null_mean=float(x.mean()),
                  excess=obs - float(x.mean()), p=float((1 + np.sum(x >= obs)) / (len(x) + 1)))
        t = pd.concat([t, pd.DataFrame([ad])], ignore_index=True)
    t.to_csv(OUT / "tests.csv", index=False)
    pd.DataFrame(boots).to_csv(OUT / "bootstrap.csv", index=False)
    print(t.round(4).to_string(index=False))
    print(pd.DataFrame(hrows).to_string(index=False))


if __name__ == "__main__":
    main()
