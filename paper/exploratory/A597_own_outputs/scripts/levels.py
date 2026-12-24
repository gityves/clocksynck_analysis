"""Absolute level (CPM) for the three new cohorts deposited as log ratios against a pool, from a sequenced cohort of the same tissue: expressed genes and
expression-matched companions need it (as for ipf2_gse53845, A596). Written after the first scoring of A597, which had left this step out by mistake;
both scorings are reported (first one: output/first_scoring_without_levels).

    python levels.py      # writes level.csv into the bundles
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import pandas as pd  # noqa: E402
from bundle import ROOT  # noqa: E402

FROM = {"c97_colon_uc_gse11223": "c97_colon_ibd_gse165512", "c97_colon_ibd_gse179285": "c97_colon_ibd_gse165512", "c97_eso_barrett_gse28302": "c97_eso_eoe_gse242303"}

if __name__ == "__main__":
    for b, source in FROM.items():
        x = pd.read_parquet(ROOT / source / "expr.parquet")
        cpm = (1e6 * x.div(x.sum(axis=1), axis=0)).mean(axis=0).rename("cpm")
        cpm.round(4).to_csv(ROOT / b / "level.csv")
        p = ROOT / b / "PROVENANCE.md"
        line = f"\n- level.csv: mean CPM of `{source}` (sequenced, same tissue), written by `A597_own_outputs/scripts/levels.py`\n"
        if "level.csv" not in p.read_text():
            p.write_text(p.read_text().rstrip() + "\n" + line)
        here = pd.read_parquet(ROOT / b / "expr.parquet").columns
        print(b, "from", source, x.shape, "genes in both", len(set(here) & set(cpm.index)), "of", len(here), "level >= 1 CPM", int((cpm.reindex(here) >= 1).sum()))
