"""Map A441 source accessions (GSE / SRP / ERP) to SRX via NCBI E-utilities runinfo; intersect with scBaseCount Velocyto."""
import io, sys, time, urllib.request, urllib.parse
import pandas as pd
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(url):
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r: return r.read().decode()
        except Exception as e: time.sleep(2 + 3 * k)
    return ""
src = pd.read_csv("a441_sources.csv")
acc = sorted({s for s in src.src if s[:3] in ("GSE", "SRP", "ERP")})
rows = []
for a in acc:
    q = get(E + "esearch.fcgi?" + urllib.parse.urlencode(dict(db="sra", term=f"{a}[All Fields]", usehistory="y", retmax=0)))
    try:
        we = q.split("<WebEnv>")[1].split("<")[0]; qk = q.split("<QueryKey>")[1].split("<")[0]; n = int(q.split("<Count>")[1].split("<")[0])
    except Exception: n = 0
    srx = set()
    if n:
        ri = get(E + "efetch.fcgi?" + urllib.parse.urlencode(dict(db="sra", query_key=qk, WebEnv=we, rettype="runinfo", retmode="text")))
        if ri.strip():
            t = pd.read_csv(io.StringIO(ri), low_memory=False)
            if "Experiment" in t: srx = set(t.Experiment.dropna())
    rows += [dict(src=a, srx=x) for x in srx] or [dict(src=a, srx=None)]
    print(a, n, len(srx), flush=True); time.sleep(0.4)
pd.DataFrame(rows).to_csv("a441_srx.csv", index=False)
