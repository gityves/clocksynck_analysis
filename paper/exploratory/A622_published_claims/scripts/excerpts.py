"""A622, step 3 of the list: what each paper that is kept says about the hours of its samples and about its test of the rhythm.

    python -I excerpts.py          # ../output/kept.csv (readings after review.csv); ../output/extracts/ex_XX.txt (abstract and passages of the full text)

Passages: every sentence of the full text (references left out) that speaks of hours, of how the samples were taken, of tests of a rhythm or between groups,
or of where the data lie, with its neighbours."""
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "output"
csv.field_size_limit(10**8)
HOUR = r"\b\d{1,2}(?::\d\d)?\s?(?:a\.?m\.?|p\.?m\.?|h\b|hours?\b|hrs?\b|o.clock)|\bZT\s?\d|\bCT\s?\d|time[- ]?points?|time of (?:death|day|collection|sampling)|\bTOD\b|morning|midnight|\bnoon\b|afternoon|evening|zeitgeber"
SAMPLE = r"(?:biops|blood|tissue|sample|specimen|swab|hair|cells?|brains?)[^.]{0,80}\b(?:taken|collected|obtained|drawn|harvested|sampled|removed|resected|isolated)|(?:synchroni[sz]|serum shock|dexamethasone|forskolin)"
TEST = r"cosinor|cosine|jtk|rain\b|lomb|limorhyde|circacompare|dodr|amplitude|acrophase|mesor|rhythmic|rhythmicity|two-way|repeated.measures|mixed.(?:effects|model)|anova|t[- ]test|mann|wilcoxon|kruskal|limma|deseq|edger|period length"
DATA = r"accession|deposited|data availab|gene expression omnibus|arrayexpress|\bGSE\d|dbgap|\bEGA|zenodo|figshare|upon request|on request"
MAX = 9500


def kept():
    """Readings after my review: (id -> row) of the papers that count; `same_as` papers are counted once."""
    rows = {r["id"]: r for r in csv.DictReader(open(OUT / "read.csv"))}
    rec = {r["id"]: r for r in csv.DictReader(open(OUT / "records.csv"))}
    for v in csv.DictReader(open(HERE / "review.csv")):
        r = rows[v["id"]]
        r["include"] = v["include"]
        for kv in filter(None, re.split(r";(?=\w+=)", v["set"])):          # "genes_down=PER1; PER2" keeps its own semicolons
            k, x = kv.split("=", 1)
            r[k] = x.replace("hair/swab/other", "hair, swab or other")
    assert all(r["include"] in ("yes", "no") for r in rows.values()), [i for i, r in rows.items() if r["include"] == "unclear"]
    return {i: dict(r, year=rec[i]["year"], journal=rec[i]["journal"], doi=rec[i]["doi"], pmcid=rec[i]["pmcid"], title=rec[i]["title"]) for i, r in rows.items() if r["include"] == "yes"}, rec


def passages(t):
    t = re.sub(r"\s+", " ", t)
    s = re.split(r"(?<=[.!?])\s+(?=[A-Z(\[])", t)
    score = [3 * bool(re.search(HOUR, a, re.I)) + 2 * bool(re.search(SAMPLE, a, re.I)) + 2 * bool(re.search(TEST, a, re.I)) + 3 * bool(re.search(DATA, a, re.I)) for a in s]
    keep, size = set(), 0
    for i in sorted(range(len(s)), key=lambda i: (-score[i], i)):
        if score[i] == 0 or size > MAX:
            break
        for j in (i - 1, i, i + 1):
            if 0 <= j < len(s) and j not in keep:
                keep.add(j)
                size += min(len(s[j]), 500)
    out, last = [], -2
    for j in sorted(keep):
        out.append(("" if j == last + 1 else "[...] ") + s[j][:500])
        last = j
    return " ".join(out)


if __name__ == "__main__":
    K, rec = kept()
    cols = ["id", "year", "journal", "doi", "pmcid", "title", "disease", "group", "material", "tissue", "compared_with", "readout", "hours", "n_cases", "n_controls", "result", "kinds", "genes_down", "genes_up", "reuse", "quote"]
    with open(OUT / "kept.csv", "w", newline="") as f:
        w = csv.DictWriter(f, cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(K.values(), key=lambda r: (r["group"], r["disease"], r["year"], r["id"])))
    (OUT / "extracts").mkdir(exist_ok=True)
    full = [i for i, r in K.items() if r["pmcid"] and (OUT / "fulltext" / f"{r['pmcid']}.txt").exists()]
    n = max(1, round(len(full) / 26))
    for k in range(n):
        with open(OUT / "extracts" / f"ex_{k:02d}.txt", "w") as f:
            for i in full[k::n]:
                f.write(f"### {i} | {K[i]['year']} | {K[i]['disease']} | {K[i]['tissue']}\nTITLE: {K[i]['title']}\nABSTRACT: {rec[i]['abstract']}\nPASSAGES: {passages((OUT / 'fulltext' / (K[i]['pmcid'] + '.txt')).read_text())}\n\n")
    print("papers that count", len(K), "| full text", len(full), "in", n, "parts")
