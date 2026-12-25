"""A622, step 2: a cautious word filter, then the abstracts in parts of about 20,000 tokens for the readers.

    python -I parts.py            # ../output/screen/part_XX.txt, ../output/filtered.csv (why each paper stayed or left)
    python -I parts.py again      # further parts with the abstracts that a first version of search.py had cut

A paper stays if its title or abstract names people or human material, and a readout of genes, proteins or a reporter, unless it speaks of animals only."""
import json
import re
import sys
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


def write(k, first):
    """Abstracts of the table k in files part_<first>.txt and following."""
    part, size, n = [], 0, first
    for i, r in enumerate(k.itertuples()):
        t = f"### {r.id} | {r.year} | {r.journal}\nTITLE: {r.title}\nABSTRACT: {r.abstract}\n\n"
        part.append(t)
        size += len(t)
        if size > 72000 or i == len(k) - 1:
            (OUT / "screen" / f"part_{n:02d}.txt").write_text("".join(part))
            part, size, n = [], 0, n + 1
    return n


def left_out(d):
    a = (d.title + " " + d.abstract).str.lower()
    has = lambda p: a.str.contains(p)                                    # noqa: E731
    out = pd.Series("", index=d.index)
    out[has(GENETIC) & ~has(r"express|mrna|transcript|rna-seq|microarray")] = "genotypes only"
    out[~has(READ)] = "no gene, protein or reporter readout"
    out[has(ANIMAL) & ~has(HUMAN)] = "animals only"
    out[~has(PEOPLE)] = "no people or human material"
    return out


if __name__ == "__main__":
    d = pd.read_csv(OUT / "records.csv", dtype=str).fillna("")
    d["left_out"] = left_out(d)
    old = OUT / "records_cut.csv"
    if sys.argv[1:] == ["again"]:                                        # after the clean-up of the abstracts was corrected: those that were cut, or that pass the filter only now
        plain = lambda s: re.sub(r"\W+", "", s.lower())                  # noqa: E731
        a = pd.read_csv(old, dtype=str).fillna("").set_index("id")
        done = {r["id"] for f in (OUT / "screen").glob("read_*.jsonl") for r in map(json.loads, f.read_text().splitlines())}
        longer = pd.Series([len(plain(x)) - len(plain(a.abstract.get(i, ""))) > 15 for i, x in zip(d.id, d.abstract)], index=d.index)
        k = d[(d.left_out == "") & (longer | ~d.id.isin(done))]
        first = 1 + max(int(f.stem[5:]) for f in (OUT / "screen").glob("part_*.txt"))
        n = write(k, first)
        print(len(k), "abstracts to read again or for the first time:", int((~k.id.isin(done)).sum()), "new; parts", first, "to", n - 1, "| read before and now left out:", len(done & set(d.id[d.left_out != ""])), "| gone from the search:", len(done - set(d.id)))
    else:
        (OUT / "screen").mkdir(exist_ok=True)
        n = write(d[d.left_out == ""], 0)
        print("papers", len(d), "| to read", int((d.left_out == "").sum()), "in", n, "parts")
    d.drop(columns="abstract").to_csv(OUT / "filtered.csv", index=False)
    print("left out", d.left_out[d.left_out != ""].value_counts().to_dict())
