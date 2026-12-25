"""A622, step 2: a cautious word filter, then the abstracts in parts of about 20,000 tokens for the readers.

    python -I parts.py            # ../output/screen/part_XX.txt, ../output/filtered.csv (why each paper stayed or left)

A paper stays if its title or abstract names people or human material, and a readout of genes, proteins or a reporter, unless it speaks of animals only."""
import warnings
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore")
OUT = Path(__file__).resolve().parents[1] / "output"
PEOPLE = r"\bpatients?\b|individuals with|subjects with|women with|men with|people with|adults with|children with|persons with|obese|obesity|post-?mortem|diabetic|\bdonors?\b|participants|biops|human|leuk?ocytes|pbmc|mononuclear|whole blood|fibroblasts|hair follicle|tissue samples|samples from"
READ = r"express|mrna|transcript|\brna\b|rna-seq|microarray|protein|pcr|immunohisto|western|biolumines|luciferase|clock genes?|clock-genes?|circadian genes?|rhythmic genes?|cycling genes?"
ANIMAL = r"\bmice\b|\bmouse\b|\brats?\b|murine|zebrafish|drosophila|hamster|piglets?|broiler|\bcows?\b|sheep|chicken|\bfish\b"
HUMAN = r"\bpatients?\b|individuals with|subjects with|women|\bmen\b|donors?\b|people with|adults with|children|persons|human|participants|post-?mortem"
GENETIC = r"polymorphism|\bsnps?\b|genotyp|genetic variants?|gene variants?|mendelian randomi"

if __name__ == "__main__":
    d = pd.read_csv(OUT / "records.csv", dtype=str).fillna("")
    a = (d.title + " " + d.abstract).str.lower()
    has = lambda p: a.str.contains(p)                                    # noqa: E731
    d["left_out"] = ""
    d.loc[has(GENETIC) & ~has(r"express|mrna|transcript|rna-seq|microarray"), "left_out"] = "genotypes only"
    d.loc[~has(READ), "left_out"] = "no gene, protein or reporter readout"
    d.loc[has(ANIMAL) & ~has(HUMAN), "left_out"] = "animals only"
    d.loc[~has(PEOPLE), "left_out"] = "no people or human material"
    d.drop(columns="abstract").to_csv(OUT / "filtered.csv", index=False)
    k = d[d.left_out == ""]
    (OUT / "screen").mkdir(exist_ok=True)
    for f in (OUT / "screen").glob("part_*.txt"):
        f.unlink()
    part, size, n = [], 0, 0
    for i, r in enumerate(k.itertuples()):
        t = f"### {r.id} | {r.year} | {r.journal}\nTITLE: {r.title}\nABSTRACT: {r.abstract}\n\n"
        part.append(t)
        size += len(t)
        if size > 72000 or i == len(k) - 1:
            (OUT / "screen" / f"part_{n:02d}.txt").write_text("".join(part))
            part, size, n = [], 0, n + 1
    print("papers", len(d), "| left out", d.left_out[d.left_out != ""].value_counts().to_dict(), "| to read", len(k), "in", n, "parts")
