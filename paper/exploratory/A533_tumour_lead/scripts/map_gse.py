"""GSE -> SRA via GEO DataSets elink; append to a441_srx.csv."""
import io, time, urllib.request, urllib.parse, re
import pandas as pd
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url):
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=180) as r: return r.read().decode()
        except Exception: time.sleep(2 + 3 * k)
    return ""
old = pd.read_csv("a441_srx.csv"); old = old[~old.src.str.startswith("GSE")]
rows = []
for a in sorted({s for s in pd.read_csv("a441_sources.csv").src if s.startswith("GSE")}):
    q = get(E + "esearch.fcgi?" + urllib.parse.urlencode(dict(db="gds", term=f"{a}[ACCN] AND gse[ETYP]")))
    uid = re.findall(r"<Id>(\d+)</Id>", q)
    srx = set()
    if uid:
        l = get(E + "elink.fcgi?" + urllib.parse.urlencode(dict(dbfrom="gds", db="sra", id=uid[0])))
        ids = re.findall(r"<Id>(\d+)</Id>", l)[1:]
        for i in range(0, len(ids), 200):
            ri = get(E + "efetch.fcgi?" + urllib.parse.urlencode(dict(db="sra", id=",".join(ids[i:i+200]), rettype="runinfo", retmode="text")))
            if ri.strip():
                t = pd.read_csv(io.StringIO(ri), low_memory=False)
                if "Experiment" in t: srx |= set(t.Experiment.dropna())
            time.sleep(0.4)
    rows += [dict(src=a, srx=x) for x in srx] or [dict(src=a, srx=None)]
    print(a, len(uid), len(srx), flush=True); time.sleep(0.4)
pd.concat([old, pd.DataFrame(rows)]).to_csv("a441_srx.csv", index=False)
