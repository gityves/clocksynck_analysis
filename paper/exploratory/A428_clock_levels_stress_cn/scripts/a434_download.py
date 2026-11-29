"""A434 download: TCGA HumanMethylation450 beta values (UCSC Xena TCGA hub, open access, per project) the Illumina HM450 manifest (GEO GPL13534) and the Zhou et al. HM450
probe masks into $SCCC_DATA/tcga_methylation/. Writes bytes only (never executes or unpacks them); appends sha256 to a manifest
that is then copied into PROVENANCE.md.   python a434_download.py"""
import hashlib
import sys
import urllib.request
from pathlib import Path

DEST = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/tcga_methylation")
PROJECTS = ["BRCA", "COAD", "ESCA", "KICH", "KIRC", "KIRP", "LIHC", "LUAD", "LUSC", "PRAD", "STAD", "THCA", "UCEC"]
UA = "Mozilla/5.0 (compatible; dl)"
FILES = [(f"https://tcga.xenahubs.net/download/TCGA.{p}.sampleMap/HumanMethylation450.gz", DEST / "raw" / f"TCGA-{p}.HumanMethylation450.gz")
         for p in PROJECTS]
FILES.append(("https://zhouserver.research.chop.edu/InfiniumAnnotation/20180909/HM450/HM450.hg19.manifest.tsv.gz",
              DEST / "annotation" / "HM450.hg19.manifest.tsv.gz"))
FILES.append(("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534&targ=self&form=text&view=full",
              DEST / "annotation" / "GPL13534.soft"))   # Illumina HM450 manifest (UCSC_RefGene_Name / Group, SNP columns)
for url, f in FILES:
    f.parent.mkdir(parents=True, exist_ok=True)
    if not f.exists():
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req) as r, open(f.with_suffix(f.suffix + ".part"), "wb") as o:
            while b := r.read(1 << 22):
                o.write(b)
        f.with_suffix(f.suffix + ".part").rename(f)
    h = hashlib.sha256()
    with open(f, "rb") as i:
        while b := i.read(1 << 24):
            h.update(b)
    print(f"{h.hexdigest()}  {f.stat().st_size}  {f.relative_to(DEST)}  {url}", flush=True)
