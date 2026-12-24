"""Bundle: MSCCR IBD biopsies, several gut regions per person, inflamed and not (GSE193677), from the local files (not downloaded again)."""
import gzip, json, re, time
from pathlib import Path
import numpy as np, pandas as pd
import bundle as B

n = "gut_msccr_gse193677"
D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/ibd_bulk/GSE193677")
fx, fm = D / "GSE193677_MSCCR_Biopsy_adjcounts.txt.gz", D / "GSE193677_series_matrix.txt.gz"
sha = {"GSE193677_MSCCR_Biopsy_adjcounts.txt.gz": "76aa714aebda64cb2834778832fcfc2696bcdbc28f13bdb6c9e52f4b400db0db",
       "GSE193677_series_matrix.txt.gz": "7b155e6b1c7d1c39343c06f39b1ca4cff8af2d6ea7e92ed2e057f42c49bac362"}
import hashlib
log = {}
for f in (fx, fm):
    h = hashlib.sha256(f.read_bytes()).hexdigest()
    assert h == sha[f.name], f
    log[f.name] = dict(url=str(f) + " (local copy of the GEO file)", date=time.strftime("%F"), bytes=f.stat().st_size, sha256=h)
(B.raw(n) / "downloads.json").write_text(json.dumps(log, indent=1))
a = B.fetch(n, f"{B.NCBI}/annot/Human.GRCh38.p13.annot.tsv.gz")

# series matrix, parsed locally
rows, chars = {}, {}
for line in gzip.open(fm, "rt", errors="replace"):
    if line.startswith("!series_matrix_table_begin"):
        break
    if not line.startswith("!Sample_"):
        continue
    key, *v = line.rstrip("\n").split("\t")
    v, key = [s.strip().strip('"') for s in v], key[len("!Sample_"):]
    if key.startswith("characteristics_ch"):
        for i, s in enumerate(v):
            if ":" in s:
                k, b = s.split(":", 1)
                chars.setdefault(k.strip().lower(), {})[i] = b.strip()
    elif key in ("title", "geo_accession"):
        rows[key] = v
m = pd.DataFrame(rows).set_index("geo_accession")
for k, d in chars.items():
    m[k] = [d.get(i, "") for i in range(len(m))]
key = m.title.str.split(",").str[0]           # e.g. MSCCR_reGRID_1_Biopsy_1
m["key"] = key
m["person"] = key.str.replace(r"_Biopsy_\d+$", "", regex=True)

x = pd.read_csv(fx, sep=r"\s+", index_col=0, quotechar='"').T
x.index = x.index.str.strip('"')
ann = pd.read_csv(a, sep="\t", dtype=str, usecols=["EnsemblGeneID", "Symbol"]).dropna().drop_duplicates("EnsemblGeneID").set_index("EnsemblGeneID").Symbol
x.columns = B._symbols(ann.reindex(x.columns).fillna(""))
x = B._collapse(x.astype(np.float32), "max")
x.index = x.index.map(dict(zip(m.key, m.index)))
x = x[x.index.notna()]

num = lambda c: pd.to_numeric(m[c], errors="coerce")
inflamed = m["typere"] == "I"
ctl = (m["ibd_disease"] == "Control") | ~inflamed
m = m.assign(tissue=m["regionre"], arm=np.where(ctl, "control", "case"),
             condition=m["diseasetypere"], ibd_status=m["ibd_disease"], inflamed=inflamed.astype(int),
             severity=num("ghas_sum7"), age=num("study_eligibility_age_at_endo"), sex=m["demographics_gender"].str.lower(),
             ghas=num("ghas_sum7"), nancy=num("nancyindex"), mayo=num("ibdmesuc_mayo_score"), ses_cd=num("ibdsescd_totalsescd"),
             endo_severity=m["ibd_endoseverity_4levels"], crp_log2=num("crp_jjmgl_log2"), calprotectin_log2=num("log2_fecalcalpro_mgperg"))
B.save(n, x, m.drop(columns=["key"]), acc="GSE193677", disease_class="gut", kind="log2",
       title="MSCCR IBD and control biopsies, several gut regions per person, inflamed and non-inflamed",
       notes="Authors' batch-adjusted, TMM-normalised log2 values (not raw counts; GRCh37 Ensembl ids mapped to symbols). Person = reGRID id from titles; "
             "several regions (tissue) per person, and for IBD persons inflamed (I) and non-inflamed (NonI) biopsies, i.e. paired: arm = case for "
             "inflamed biopsies, control for non-inflamed IBD biopsies AND for non-IBD controls (ibd_status and inflamed columns separate them; "
             "condition = diseasetype.I/NonI). severity = GHAS (histology, only on a subset). Single study, authors adjusted for batch (not given); "
             "controls are non-IBD people undergoing endoscopy. 31 samples repeat a person-region pair (two biopsies of the same region; the person-count per arm overlaps because IBD persons contribute to both arms).")
