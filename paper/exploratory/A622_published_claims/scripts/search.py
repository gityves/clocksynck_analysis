"""A622, step 1: every record of Europe PMC that may claim a changed clock in a human disease. Abstracts only; no data of ours is read.

    python -I search.py            # ../output/records.csv (one row per paper), prints the recall on papers known beforehand

The query was fixed before any abstract was sorted. It asks for a clock word in the title, a clock gene (or rhythmic genes) in the abstract, people with a
condition, and a word of change; papers with cancer in the title and reviews are left out."""
import csv
import html
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "output"
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"


def any_of(field, words):
    return f"({field}:(" + " OR ".join(f'"{w}"' for w in words) + "))"


CLOCK = ["circadian", "clock gene", "clock genes", "core clock", "molecular clock", "biological clock", "peripheral clock", "peripheral clocks", "clock", "BMAL1", "ARNTL", "REV-ERB",
         "NR1D1", "PER1", "PER2", "PER3", "CRY1", "CRY2", "period genes", "diurnal rhythm", "diurnal rhythms", "diurnal", "molecular rhythms", "rhythmicity", "daily rhythms", "24-hour", "24-h", "24 h"]
GENE = ["clock gene", "clock genes", "circadian gene", "circadian genes", "core clock", "core-clock", "molecular clock", "clock-gene", "BMAL1", "ARNTL", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1",
        "REV-ERB", "rhythmic genes", "rhythmic transcripts", "rhythmic gene expression", "circadian transcripts", "cycling genes", "diurnal rhythms", "circadian clock"]
PEOPLE = ["patients", "patient", "individuals with", "subjects with", "women with", "men with", "donors with", "people with", "adults with", "children with", "persons with", "postmortem", "post-mortem",
          "human samples", "human tissue", "human tissues", "human brain", "human skeletal muscle", "human adipose tissue", "human islets", "biopsies", "obese", "diabetic", "human liver", "human lung", "human skin",
          "human heart", "human hearts", "donors"]
CHANGE = ["disrupted", "disruption", "disruptions", "altered", "alterations", "alteration", "dampened", "impaired", "dysregulated", "dysregulation", "reduced", "decreased", "lower", "attenuated", "blunted", "loss",
          "abnormal", "downregulated", "down-regulated", "deregulated", "upregulated", "up-regulated", "differentially expressed", "disturbed", "disturbances", "differed", "different", "difference", "differences",
          "changes", "changed", "weaker", "suppressed", "diminished", "intact", "preserved", "maintain"]
CANCER = ["cancer", "cancers", "carcinoma", "tumor", "tumour", "tumors", "tumours", "glioma", "glioblastoma", "leukemia", "leukaemia", "lymphoma", "melanoma", "adenocarcinoma", "neoplasm", "myeloma", "sarcoma",
          "osteosarcoma", "metastasis", "oncology", "neuroblastoma", "pan-cancer"]
QUERY = " AND ".join([any_of("TITLE", CLOCK), any_of("ABSTRACT", GENE), any_of("ABSTRACT", PEOPLE), any_of("ABSTRACT", CHANGE), "(SRC:MED OR SRC:PPR)"]) + \
    " NOT " + any_of("TITLE", CANCER) + ' NOT (PUB_TYPE:"review" OR PUB_TYPE:"systematic review" OR PUB_TYPE:"editorial" OR PUB_TYPE:"comment")'

KNOWN = {"30737520": "Stenvers 2019 diabetes, fat", "34669477": "Gabriel 2021 diabetes, muscle cells", "21411511": "Otway 2011 diabetes, fat (no change)", "27756900": "Hansen 2016 myotubes",
         "23671070": "Li 2013 depression, brain", "31399567": "Seney 2019 schizophrenia, brain", "25365257": "Vieira 2014 obesity, fat", "33888702": "Maury 2021 obesity, fat", "18974966": "Ando 2009 diabetes, blood",
         "31964806": "Petrenko 2020 diabetes, islets", "25905433": "Yao 2015 COPD", "24025728": "Hwang 2014 smoke, COPD", "40337332": "Li 2025 COPD", "28401936": "Ehlers 2018 asthma", "19444745": "Leibetseder 2009 heart",
         "37075492": "Crnko 2023 heart failure", "18301395": "Yang 2009 bipolar, fibroblasts", "40057615": "Rivera-Alvarez 2025 diabetes, fat", "42934231": "Kolind 2026 schizophrenia, hair", "31613643": "Sardon Puig 2020 obesity, muscle"}


def fetch(query):
    cursor, out = "*", []
    while True:
        u = URL + urllib.parse.urlencode(dict(query=query, format="json", resultType="core", pageSize=500, cursorMark=cursor))
        with urllib.request.urlopen(u, timeout=120) as r:
            d = json.load(r)
        out += d["resultList"]["result"]
        if d.get("nextCursorMark") in (None, cursor) or not d["resultList"]["result"]:
            return out, d["hitCount"]
        cursor = d["nextCursorMark"]
        time.sleep(1)


def text(s):
    """Tags out, "P < 0.05 ... > 0.05" kept (a first version cut the text between such signs: 2026-12-26)."""
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"</?[a-zA-Z][a-zA-Z0-9]*(\s[^<>]*)?/?>", " ", html.unescape(s or "")))).strip()


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    R, n = fetch(QUERY)
    rows, seen = [], set()
    for r in R:
        title = text(r.get("title"))
        key = re.sub(r"\W", "", title.lower())
        rows.append(dict(id=r.get("pmid") or r["id"], source=r["source"], year=r.get("pubYear"), journal=(r.get("journalInfo") or {}).get("journal", {}).get("title") or (r.get("bookOrReportDetails") or {}).get("publisher", ""),
                         doi=r.get("doi", ""), pmcid=r.get("pmcid", ""), open=r.get("isOpenAccess", ""), cited=r.get("citedByCount", 0), title=title, abstract=text(r.get("abstractText")), key=key))
    rows.sort(key=lambda r: (r["source"] != "MED", r["id"]))
    keep = [r for r in rows if not (r["key"] in seen or seen.add(r["key"]))]                    # a preprint and its paper have one title: the paper stays
    for r in keep:
        r.pop("key")
    with open(OUT / "records.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(keep[0]))
        w.writeheader()
        w.writerows(keep)
    (OUT / "query.txt").write_text(QUERY + "\n")
    ids = {r["id"] for r in keep}
    print("hits", n, "| papers after one title each", len(keep))
    print("known before the search and found:", sum(k in ids for k in KNOWN), "of", len(KNOWN), "| missed:", [v for k, v in KNOWN.items() if k not in ids])
