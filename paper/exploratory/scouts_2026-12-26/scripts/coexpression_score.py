"""Hollis, Francis and Anafi 2022 (doi 10.3389/fphys.2022.942704) read a "disrupted organisation" of the core clock in ventilated GTEx donors: clock genes agree less well with their
usual pattern of co-expression (delta-CCD, clock correlation distance). We read a weaker clock. Do the two disagree? Descriptive check of a published table, 2026-12-26, not registered.

    python coexpression_score.py        # ../output/coexpression_score.csv, one minute; aggregates per tissue only

1 The same score on our table of the same donors (deaths within an hour, Hardy 1 and 2, against ventilated ones, Hardy 0). 2 Sudden deaths alone, with the clock weakened by hand: the
variation of the 14 clock genes along the clock's plane is reduced as if the rhythm shared with the body fell to the share measured in ventilated donors (A549) while the organ's own
variation stayed; everything else is left as it is. 3 For comparison: genes that no longer vary together at all."""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
OUT = HERE.parents[1] / "output"
sys.path[:0] = [str(EXP.parent)]
warnings.filterwarnings("ignore")
import clocksync as cs  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gtex  # noqa: E402
from common.benchmark.ccd import reference  # noqa: E402
from scipy.stats import rankdata, spearmanr  # noqa: E402

PUBLISHED = {  # their Table 2: delta-CCD; True: significant with their stricter test (11 tissues). Cultured fibroblasts (0.08) are not in our table
    "Colon - Transverse": (1.67, True), "Adipose - Visceral (Omentum)": (1.66, True), "Esophagus - Gastroesophageal Junction": (1.46, True), "Esophagus - Mucosa": (1.35, True),
    "Colon - Sigmoid": (1.28, True), "Esophagus - Muscularis": (1.06, True), "Thyroid": (1.05, True), "Prostate": (1.03, False), "Breast - Mammary Tissue": (.93, False),
    "Artery - Coronary": (.91, False), "Muscle - Skeletal": (.90, True), "Heart - Atrial Appendage": (.86, False), "Heart - Left Ventricle": (.85, True), "Liver": (.83, False),
    "Skin - Not Sun Exposed (Suprapubic)": (.75, True), "Lung": (.71, False), "Adipose - Subcutaneous": (.71, True), "Artery - Aorta": (.68, False), "Artery - Tibial": (.62, False),
    "Nerve - Tibial": (.38, False), "Skin - Sun Exposed (Lower leg)": (.32, False), "Testis": (.31, False), "Whole Blood": (.04, False), "Adrenal Gland": (-.90, False)}
REF = reference()
UPPER = np.triu_indices(len(REF), 1)
TARGET = REF.to_numpy()[UPPER]
MEDIAN_COUPLING = 0.69                                                        # sudden deaths (A349); organs of the compass run have their own


def score(x: np.ndarray) -> float:
    """Distance of the genes' rank correlations from the reference; 0 = the usual pattern (as common.benchmark.ccd)."""
    return float(np.sqrt(((np.corrcoef(np.apply_along_axis(rankdata, 0, x).T)[UPPER] - TARGET) ** 2).sum()))


def main() -> None:
    limit_threads(4)
    pb, donors = gtex.load(tissues=list(PUBLISHED), hardy=(0, 1, 2), require_tod=False)
    waveform = cs.gtex()
    genes = list(waveform.genes)
    twelve = [genes.index(g) for g in REF.index]
    plane = np.asarray(waveform.X, float) @ np.linalg.pinv(np.asarray(waveform.X, float))
    e = np.log2(1e6 * pb[genes].to_numpy(float) / pb.depth.to_numpy(float)[:, None] + .5)
    sudden, tissue = pb.donor.map(donors.hardy).isin([1, 2]).to_numpy(), pb.compartment.to_numpy(str)
    run = EXP / "A478_full_rerun/output/e1_icu_timed/comparison.csv"
    coupling = pd.read_csv(run).set_index("compartment").c_fast
    left = pd.read_csv(EXP / "A549_quieting_fingerprint/output/estimates.csv").query("design == 'icu' and genes == '14 genes' and model == 'arms apart'").iloc[0]
    left = np.exp([left.shared, left.shared_lo, left.shared_hi])
    rows = []
    for t, (published, called) in PUBLISHED.items():
        a, v = (e[(tissue == t) & m] for m in (sudden, ~sudden))
        a = a - a.mean(0)
        clock, rest, start = a @ plane, a - a @ plane, score(a[:, twelve])
        weaker = [score((np.sqrt(1 - coupling.get(t, MEDIAN_COUPLING) * (1 - x)) * clock + rest)[:, twelve]) - start for x in left]
        rows.append(dict(tissue=t, sudden=len(a), ventilated=len(v), published=published, called=called, ours=score(v[:, twelve]) - start, sudden_score=start,
                         weaker=weaker[0], weaker_most=weaker[1], weaker_least=weaker[2], no_pattern=np.sqrt((TARGET ** 2).sum() + len(TARGET) / len(a)) - start))
    T = pd.DataFrame(rows).set_index("tissue")
    T.to_csv(OUT / "coexpression_score.csv")
    solid = T.drop(index="Whole Blood")
    print(T.round(2).to_string())
    print(f"rhythm left in ventilated donors: {left[0]:.2f} ({left[1]:.2f} to {left[2]:.2f})")
    print("means over 23 solid tissues:", solid[["published", "ours", "weaker", "weaker_least", "weaker_most", "no_pattern"]].mean().round(2).to_dict())
    print("means over the tissues they call:", solid[solid.called][["published", "ours", "weaker", "weaker_least", "weaker_most", "no_pattern"]].mean().round(2).to_dict())
    rho = lambda x, y: tuple(np.round(spearmanr(x, y), 3))
    print("our table against theirs (24 tissues): rho, p", rho(T.published, T.ours))
    print("their change against the score of sudden deaths (low: clearest pattern):", rho(solid.published, solid.sudden_score))
    c = pd.read_csv(run).set_index("compartment")
    loss = (-(c.log_V_ratio + c.log_z2_ratio)).drop("Whole Blood")
    both = solid.index.intersection(loss.index)
    print(f"loss of shared rhythm per organ (compass, living brain) against their change, {len(both)} organs:", rho(loss[both], solid.published[both]))
    print(c.loc[both, ["log_z2_ratio", "p_log_z2"]].assign(published=solid.published[both], loss=loss[both]).sort_values("published", ascending=False).round(3).to_string())


if __name__ == "__main__":
    main()
