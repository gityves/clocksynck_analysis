"""A622, step 3: open full texts of the papers that were kept, and the data they name.

    python -I fulltext.py          # ../output/fulltext/PMC*.txt (plain text), ../output/accessions.csv (paper x accession, with the words around it)

Accessions come from the text itself and from the links PubMed keeps to GEO. Whether a data set is the paper's own or one it reuses is decided by reading."""
import csv
import html
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "output"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ACC = r"\bGSE\d{3,6}\b|\bE-(?:MTAB|GEOD|MEXP|TABM)-\d+\b|\bPRJ(?:NA|EB|DB|CA)\d+\b|\b[SED]RP\d{5,}\b|\bEGA[SD]\d+\b|\bphs\d{6}\b|\bsyn\d{6,}\b|\bHRA\d{6}\b|\bGTEx\b"


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "literature-audit/1.0"}), timeout=90) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:                                           # noqa: BLE001
            err = str(e)
            if "404" in err:
                return ""
            time.sleep(2 + 3 * i)
    print("failed", url[:120], err)
    return ""


def plain(x):
    x = re.sub(r"<ref-list.*?</ref-list>", " ", x, flags=re.S)
    x = re.sub(r"</(p|title|sec|td|th|caption|label)>", "\n", x)
    return re.sub(r"[ \t]+", " ", html.unescape(re.sub(r"<[^>]+>", " ", x)))


if __name__ == "__main__":
    kept = [r for r in csv.DictReader(open(OUT / "read.csv")) if r["include"] != "no"]
    rec = {r["id"]: r for r in csv.DictReader(open(OUT / "records.csv"))}
    (OUT / "fulltext").mkdir(exist_ok=True)
    rows, n = [], 0
    for r in kept:
        p = rec[r["id"]]["pmcid"]
        f = OUT / "fulltext" / f"{p}.txt"
        if p and not f.exists():                                         # NCBI also holds author manuscripts that are free but not open access
            x = get(NCBI + f"efetch.fcgi?db=pmc&retmode=xml&id={p[3:]}")
            if "<body" not in x and rec[r["id"]]["open"] == "Y":
                x = get(EPMC + p + "/fullTextXML")
            if "<body" in x:
                f.write_text(plain(x))
            else:
                print("no full text", r["id"], p, flush=True)
            time.sleep(.5)
        if p and f.exists():
            n += 1
            t = f.read_text()
            for m in re.finditer(ACC, t):
                rows.append(dict(id=r["id"], accession=m.group(0), source="text", words=re.sub(r"\s+", " ", t[max(0, m.start() - 160):m.end() + 100])))
    med = [r["id"] for r in kept if r["id"].isdigit()]
    for i in range(0, len(med), 40):                                     # one id parameter per paper keeps the links apart
        q = urllib.parse.urlencode([("dbfrom", "pubmed"), ("db", "gds"), ("retmode", "json"), *[("id", k) for k in med[i:i + 40]]])
        x = get(NCBI + "elink.fcgi?" + q)
        time.sleep(1)
        for s in json.loads(x or "{}").get("linksets", []):
            for b in s.get("linksetdbs", []):
                ids = [str(k) for k in b["links"] if str(k).startswith("200")]        # 200...: series
                for k in ids:
                    rows.append(dict(id=str(s["ids"][0]), accession=f"GSE{int(k[3:])}", source="PubMed link", words=""))
    seen, keep = set(), []
    for r in rows:
        if (r["id"], r["accession"], r["source"]) not in seen:
            seen.add((r["id"], r["accession"], r["source"]))
            keep.append(r)
    with open(OUT / "accessions.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "accession", "source", "words"])
        w.writeheader()
        w.writerows(keep)
    print("papers kept", len(kept), "| with PMC number", sum(bool(rec[r["id"]]["pmcid"]) for r in kept), "| full text read", n, "| papers that name data", len({r["id"] for r in keep}), "| accessions", len({r["accession"] for r in keep}))
