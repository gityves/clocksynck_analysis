"""Download GEO series matrix + named supplementary files into a fresh dir. usage: fetch_other.py ACC outdir [suppl names...]"""
import sys,os,urllib.request,hashlib,datetime
acc,out=sys.argv[1],sys.argv[2]; files=sys.argv[3:]
os.makedirs(out,exist_ok=True)
base=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/"
todo=[(base+f"matrix/{acc}_series_matrix.txt.gz",f"{acc}_series_matrix.txt.gz")]+[(base+"suppl/"+f,f) for f in files]
with open(os.path.join(out,"PROVENANCE.md"),"a") as pv:
    for u,f in todo:
        p=os.path.join(out,f)
        r=urllib.request.Request(u,headers={'User-Agent':'python-client'})
        with urllib.request.urlopen(r,timeout=600) as a,open(p,'wb') as o:
            while (b:=a.read(1<<20)): o.write(b)
        h=hashlib.sha256(open(p,'rb').read()).hexdigest()
        pv.write(f"- {u}\n  - date {datetime.date.today()}, sha256 {h}, size {os.path.getsize(p)}\n")
        print(f,os.path.getsize(p))
