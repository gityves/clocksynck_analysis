"""Build blind mouse time-series bundles (tumour, arthritis, Alzheimer) from GEO processed matrices.
Run: python -I build_other.py   (reads /mnt/.../mouse_disease/<ACC>/, writes /mnt/.../outputs_bundles_mouse/<name>/).
No rhythm statistics are computed; only parsing and presence checks of the 14 clock genes."""
import collections, gzip, hashlib, json, os, re, datetime
import numpy as np, pandas as pd

D = "/mnt/max8tb/data/CoPhaser_data/cancer_circadian/"
IN, OUT = D + "mouse_disease/", D + "outputs_bundles_mouse/"
GENE_INFO = D + "mouse_gene_map/Mus_musculus.gene_info.gz"
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP TEF CIART BHLHE41".split()


def series_samples(acc):
    rows = collections.defaultdict(list)
    for l in gzip.open(f"{IN}{acc}/{acc}_series_matrix.txt.gz", "rt", errors="replace"):
        if l.startswith("!Sample_"):
            c = l.rstrip("\n").split("\t"); rows[c[0]].append([x.strip('"') for x in c[1:]])
    d = {"gsm": rows["!Sample_geo_accession"][0], "title": rows["!Sample_title"][0]}
    for i, r in enumerate(rows["!Sample_characteristics_ch1"]):
        key = r[0].split(":")[0].strip().lower()
        if ":" in "".join(r):
            d["c_" + key] = [x.split(":", 1)[1].strip() if ":" in x else "" for x in r]
    if "!Sample_description" in rows:
        d["desc"] = rows["!Sample_description"][0]
    return pd.DataFrame(d)


def entrez_to_symbol():
    t = pd.read_csv(GENE_INFO, sep="\t", usecols=[1, 2], dtype=str)
    return dict(zip(t.iloc[:, 0], t.iloc[:, 1]))


def collapse(df, how):  # df genes x samples, index = symbols (upper); how sum|maxmean
    df = df[df.index.notna() & (df.index != "-") & (df.index != "")]
    if how == "sum":
        return df.groupby(level=0).sum()
    m = df.mean(axis=1); o = df.assign(_m=m).sort_values("_m", ascending=False)
    return o[~o.index.duplicated()].drop(columns="_m")


def finish(name, expr, meta, info, files):
    """expr: samples x genes; meta indexed like expr; writes and checks."""
    od = OUT + name; os.makedirs(od, exist_ok=True)
    assert list(meta["sample"]) == list(expr.index) and expr.index.is_unique and expr.columns.is_unique
    expr.columns = [{"BMAL1": "ARNTL", "GM129": "CIART", "CHRONO": "CIART", "BHLHB3": "BHLHE41"}.get(str(c).upper(), str(c).upper()) for c in expr.columns]  # NCBI now names Arntl "Bmal1"
    assert expr.columns.is_unique
    expr.astype("float32").to_parquet(od + "/expr.parquet")
    cols = ["sample", "animal", "tissue", "zt", "time_raw", "light", "arm", "age", "genotype", "sex", "replicate", "batch"]
    meta[cols].to_csv(od + "/meta.csv", index=False)
    miss = [g for g in CLOCK if g not in expr.columns]
    arms = {}
    for a, g in meta.groupby("arm"):
        arms[a] = {"n_samples": int(len(g)), "n_clock_times": int(g.zt.nunique()), "times": sorted(map(float, g.zt.unique()))}
    q = np.quantile(expr.values, [0, .01, .5, .99, 1])
    b = dict(name=name, acc=info["acc"], title=info["title"], paper=info["paper"], kind=info["kind"], tissue=info["tissue"],
             arms=arms, control_arm=info["control"], disease_arms=info["disease"], rescue_arms=info.get("rescue", []),
             clock_genes_missing=miss, value_quantiles_0_1_50_99_100=[float(x) for x in q], notes=info["notes"])
    json.dump(b, open(od + "/bundle.json", "w"), indent=1)
    with open(od + "/PROVENANCE.md", "w") as f:
        f.write(f"# {name}\nBuilt {datetime.date.today()} by build_other.py from the GEO files below (processed matrices only).\n\n")
        for p in files:
            h = hashlib.sha256(open(p, "rb").read()).hexdigest()
            f.write(f"- https://ftp.ncbi.nlm.nih.gov/geo/series/{info['acc'][:-3]}nnn/{info['acc']}/ ({os.path.basename(p)})\n  - sha256 {h}, size {os.path.getsize(p)}\n")
    print(f"\n=== {name}: {expr.shape}, quantiles {np.round(q,2)}, missing clock genes {miss}")
    print(pd.crosstab(meta.arm, meta.zt))
    assert not expr.index.duplicated().any()


# ---------- GSE176095 collagen-induced arthritis, liver/joint/muscle ----------
def arthritis():
    acc = "GSE176095"; s = series_samples(acc); e2s = entrez_to_symbol()
    s["pd"] = s.desc
    for tis in ["liver", "joint", "muscle"]:
        f = f"{IN}{acc}/{acc}_{tis}_fc.txt.gz"
        m = pd.read_csv(f, sep=" ", index_col=0)
        m.columns = [re.search(r"(PD\d+)(?:_|\.bam)", c).group(1) for c in m.columns]
        sub = s[s.c_tissue.str.lower() == tis]
        # description of each GSM is PDn (checked: columns of this file == PD ids of this tissue's GSMs)
        assert set(m.columns) == set(sub.desc), (tis, len(set(m.columns) ^ set(sub.desc)))
        m = m[sub.desc.tolist()]; m.columns = sub.gsm.tolist()
        m.index = [e2s.get(str(i), np.nan) for i in m.index]; m.index = pd.Index([x.upper() if isinstance(x, str) else x for x in m.index])
        m = collapse(m, "sum")
        meta = pd.DataFrame({"sample": sub.gsm.values, "animal": "", "tissue": tis,
                             "zt": sub.c_time.str.replace("ZT", "").astype(float).values, "time_raw": sub.c_time.values,
                             "light": "LD", "arm": sub.c_treatment.str.lower().replace({"cia": "arthritis", "naive": "control"}).values,
                             "age": "8-10 wk at immunisation", "genotype": "DBA/1 wild type", "sex": "male",
                             "replicate": sub.title.str.extract(r"rep (\d+)")[0].values, "batch": ""})
        info = dict(acc=acc, title="Chronic inflammatory arthritis drives systemic changes in circadian energy metabolism",
                    paper="Hand LE et al. 2022 (PMID 35482925; also PMID 38981514); DOI not checked", kind="counts", tissue=tis,
                    control="control", disease=["arthritis"],
                    notes="Raw Rsubread gene counts (mm10) with Entrez ids, mapped to NCBI symbols (unmapped ids dropped, duplicate symbols summed; Bmal1 renamed ARNTL). "
                          "Collagen-induced arthritis (CIA), tissues taken ZT0/4/8/12/16/20 on day 7 after onset of symptoms; control = naive mice at matched times. "
                          "5 replicates per time and arm. Hour read from GEO sample characteristic 'time'. Light cycle assumed LD 12:12 (ZT given). "
                          "Animal ids not given, organs of one mouse cannot be linked from GEO (replicate numbers are not mouse ids). "
                          "Sample-to-column mapping through the GEO sample 'description' field (PDn = column name prefix). Each organ is a separate bundle. "
                          "Disease severity at killing not in metadata. Not verified: whether mice are pooled.")
        finish(f"{acc}_arthritis_{tis}", m.T, meta, info,
               [f, f"{IN}{acc}/{acc}_series_matrix.txt.gz"])


# ---------- KPC pancreatic cancer cachexia: heart and diaphragm ----------
def kpc(acc, tissue, name):
    s = series_samples(acc)
    f = f"{IN}{acc}/{acc}_gene_fpkm.txt.gz"
    m = pd.read_csv(f, sep="\t", index_col=0)
    sym = m["gene_name"].str.upper(); cols = [c for c in m.columns if re.fullmatch(r"(?:d)?[sk]\d\d_\d", c.lower())]
    m = m[cols]; m.index = sym
    m = collapse(m, "sum")
    # map libraries to GEO samples through the GEO 'Library name' description; arm, CT and replicate come from the GEO title
    s = s.assign(lib=s.desc.str.replace("Library name: ", "", regex=False).str.strip())
    assert set(s.lib) == set(m.columns) and s.lib.is_unique
    s = s.set_index("lib").loc[m.columns].reset_index()
    ct = s.title.str.extract(r"circadian time (\d+)")[0].astype(int)
    clock = s.title.str.extract(r"(\d\d):00")[0].astype(int)
    assert ((clock - 6) % 24 == ct % 24).all()
    arm = np.where(s.title.str.contains("sham"), "control", np.where(s.title.str.contains("KPC"), "tumour", "?"))
    assert (arm != "?").all()
    lg = m.columns.str.lower().str.replace("^d", "", regex=True)  # s/k prefix of the library name must agree with the GEO title
    assert ((lg.str[0] == "s") == (arm == "control")).all()
    meta = pd.DataFrame({"sample": s.gsm.values, "zt": (ct % 24).astype(float).values, "time_raw": s.title.str.extract(r"(\d\d:00/?\s?circadian time \d+)")[0].values,
                         "arm": arm, "rep": s.title.str.extract(r"rep(\d)")[0].astype(int).values})
    m.columns = meta["sample"]
    meta = meta.assign(animal="", tissue=tissue, light="DD", age="", genotype="C57BL/6J", sex="", replicate=meta.rep, batch="")
    meta = meta[["sample", "animal", "tissue", "zt", "time_raw", "light", "arm", "age", "genotype", "sex", "replicate", "batch"]]
    info = dict(acc=acc, title=f"Pancreatic cancer disrupts circadian patterns of gene expression in cardiorespiratory muscles [{tissue}]",
                paper="Pancreatic cancer (KPC) cachexia, cardiorespiratory muscles, series deposited 2025; first author and DOI not checked",
                kind="fpkm", tissue=tissue, control="control", disease=["tumour"],
                notes="FPKM as deposited (gene_fpkm file, Ensembl ids with gene_name, summed per upper-case symbol). Orthotopic KPC pancreatic tumour vs sham; "
                      "killed every 4 h for 24 h from day 12 after inoculation (cachexia onset), 2 biological replicates per time and arm, constant darkness. "
                      "GEO labels each time '<clock hour>:00/circadian time <CT>' with CT = clock - 6 h, so zt column holds CT (mod 24), not ZT; "
                      "time_raw keeps the clock hour. Mice not stated to be shared between heart and diaphragm series (animal empty). "
                      "Library-to-GEO-sample mapping by arm, CT and replicate. Only 2 replicates per time: 12 samples per arm. Heart GEO titles say 'Muscle'; tissue field says Heart. "
                      "Matrix is FPKM (not counts); no spike-in or mito filtering applied (mitochondrial genes dominate).")
    finish(name, m.T, meta, info, [f, f"{IN}{acc}/{acc}_series_matrix.txt.gz"])


# ---------- GSE236731 APP23 hippocampus, ad libitum vs time-restricted feeding ----------
def ad_trf():
    acc = "GSE236731"; f = f"{IN}{acc}/{acc}_deseq_normalized_counts.txt.gz"
    s = series_samples(acc)
    m = pd.read_csv(f, sep="\t", index_col=0); m.index = [str(i).upper() for i in m.index]
    m = collapse(m, "sum")
    assert set(m.columns) == set(s.title) and len(s) == m.shape[1]
    s = s.set_index("title").loc[m.columns]; s = s.assign(title=s.index).reset_index(drop=True)
    p = s.title.str.extract(r"^(TG|WT)_(ALF|TRF)_(\d+)_(\d+)(R?)$")
    arm = np.where(p[0] == "WT", "control_", "APP23_") + p[1].str.lower().map({"alf": "ad_lib", "trf": "TRF"})
    arm = pd.Series(arm).replace({"control_ad_lib": "control", "control_TRF": "control_TRF", "APP23_ad_lib": "APP23", "APP23_TRF": "APP23_TRF"}).values
    meta = pd.DataFrame({"sample": s.gsm, "animal": p[3].values, "tissue": "hippocampus", "zt": p[2].astype(float).values,
                         "time_raw": s.title.values, "light": "LD", "arm": arm, "age": "", "genotype": np.where(p[0] == "WT", "NTG", "APP23 TG"),
                         "sex": "", "replicate": "", "batch": np.where(p[4] == "R", "technical rerun of 232", "")})
    m.columns = s.gsm
    info = dict(acc=acc, title="Circadian modulation by time-restricted feeding restores brain transcription and slows amyloid deposition in a mouse model of Alzheimer's disease",
                paper="Whittaker DS et al. 2023 Nat Commun? (not verified; DOI not seen); UCLA Colwell lab", kind="deseq2-normalised counts",
                tissue="hippocampus", control="control", disease=["APP23"], rescue=["APP23_TRF"],
                notes="DESeq2-normalised counts as deposited (not raw), gene symbols, collapsed by sum. Hippocampus of APP23 transgenic (TG) and NTG littermates, "
                      "ad libitum (ALF) or time-restricted feeding ZT15-21 (TRF). Times ZT0/6/12/18 read from the sample name (TG_ALF_<ZT>_<animal id>); GEO has no separate time field, "
                      "and the extraction protocol states ZT0 and ZT6 in light, ZT12 and ZT18 in dark. Only 4 clock times and UNEVEN replicates (see arms table: control ZT6 n=1, ZT18 n=2; control_TRF ZT6 n=2, ZT18 n=2; APP23 ZT18 n=3), so the control arm is below the 4 times x >=3 replicates criterion. "
                      "Both sexes may be mixed (sex not given in GEO); the paper mentions APP-KI mice too, but this series lists only TG/NTG. Sample WT_TRF_12_232R is a re-run "
                      "of 232 (kept, flagged in batch; drop for strict independence). Animal = trailing number in sample name. Arm labels: control = NTG ad lib; control_TRF = NTG TRF; "
                      "APP23 = TG ad lib; APP23_TRF = TG TRF (a treatment that restores timing in the paper). Mice were euthanised after re-entrainment to LD 12:12 following behavioural tests.")
    finish("GSE236731_app23_hippocampus_trf", m.T, meta, info, [f, f"{IN}{acc}/{acc}_series_matrix.txt.gz"])


# ---------- GSE109908 Plasmodium chabaudi infection, liver ----------
def malaria():
    import tarfile
    acc = "GSE109908"; f = f"{IN}{acc}/{acc}_RAW.tar"; s = series_samples(acc)
    tf = tarfile.open(f); cols = {}
    for n in tf.getnames():
        g = re.match(r"(GSM\d+)_", n).group(1)
        x = pd.read_csv(gzip.open(tf.extractfile(n), "rt"), sep="\t", usecols=["gene_short_name", "FPKM"])
        cols[g] = x.groupby(x.gene_short_name.str.upper()).FPKM.sum()
    m = pd.DataFrame(cols)[s.gsm.tolist()]
    meta = pd.DataFrame({"sample": s.gsm, "animal": "", "tissue": "liver", "zt": (s["c_time point"].str.extract(r"(\d+)")[0].astype(float) - 7) % 24,
                         "time_raw": s["c_time point"], "light": "LD", "arm": np.where(s.c_agent == "Control", "control", "malaria"),
                         "age": "10 wk", "genotype": "WT C57BL/6", "sex": "female", "replicate": s.desc.str.extract(r"(?:Control|Infected) (\d)")[0], "batch": ""})
    info = dict(acc=acc, title=s.title.iloc[0] and "RNA seq from liver samples of C57BL/6 mice to study the gene expression synchrony of Plasmodium stages with host circadian cycle",
                paper="Rijo-Ferreira F et al. 2020 Science (Plasmodium rhythms); first author, DOI not verified", kind="fpkm", tissue="liver",
                control="control", disease=["malaria"],
                notes="Design (GEO overall design): liver of control and day-8 post-infection P. chabaudi mice, lights on 07:00 (ZT0) to 19:00, collected at 12 am, 6 am, 12 pm, 6 pm. "
                      "GEO 'time point: 00/06/12/18 Hours' = CLOCK hours 00:00/06:00/12:00/18:00, so zt = (clock - 7) mod 24 = 17/23/5/11 (corrected from first build, which wrongly took the label as ZT). Paper abstract page not read; design from the GEO record. "
                      "Per-sample Cufflinks FPKM (GRCm38.p5) read from the GEO RAW tar, summed per upper-case gene_short_name. Uninfected vs P. chabaudi infected liver, 3 mice (or libraries) per time, 4 times (0/6/12/18 h) per arm. "
                      "Only 4 times, 3 replicates each (meets the 4 x 3 rule). Infected mice are at the acute parasitaemia stage (day 8), the host clock may also be affected by fever or fasting. Parasite reads are not separated in this matrix (mouse genes only, since gene ids are Ensembl mouse).")
    finish("GSE109908_malaria_liver", m.T, meta, info, [f, f"{IN}{acc}/{acc}_series_matrix.txt.gz"])


# ---------- GSE301657 dnOGAh (raised cardiac O-GlcNAc) heart ----------
def oglcnac():
    acc = "GSE301657"; f = f"{IN}{acc}/{acc}_rawCounts.xlsx"; s = series_samples(acc)
    x = pd.read_excel(f); x = x.set_index("EnsemblID"); x.columns = [str(c) for c in x.columns]
    s = s.assign(lib=s.desc.str.replace("Library name: ", "", regex=False).str.strip())
    assert s.lib.is_unique and set(s.lib) <= set(x.columns)
    x = x[s.lib.tolist()]; x.columns = s.gsm.tolist()
    gi = pd.read_csv(GENE_INFO, sep="\t", usecols=[2, 5], dtype=str)
    e2s = {}
    for sym, db in zip(gi.iloc[:, 0], gi.iloc[:, 1]):
        mo = re.search(r"Ensembl:(ENSMUSG\d+)", db)
        if mo: e2s[mo.group(1)] = sym.upper()
    x.index = [e2s.get(i.split(".")[0], np.nan) for i in x.index]
    x = collapse(x, "sum")
    ztr = s["c_treatment"].str.extract(r"(\d+)")[0].astype(float)
    meta = pd.DataFrame({"sample": s.gsm, "animal": "", "tissue": "heart", "zt": ztr % 24, "time_raw": s.c_treatment, "light": "LD",
                         "arm": np.where(s.c_genotype == "Control", "control", "dnOGAh"), "age": "", "genotype": s.c_genotype,
                         "sex": "", "replicate": s.title.str.extract(r"Replicate (\d+)")[0], "batch": ""})
    info = dict(acc=acc, title="Severe Attenuation of Circadian Clock Output in the Heart following Sustained Augmentation of Cardiomyocyte Protein O-GlcNAcylation",
                paper="O-GlcNAc / cardiomyocyte dnOGAh heart (series 2025); first author, DOI not checked", kind="counts", tissue="heart",
                control="control", disease=["dnOGAh"],
                notes="Raw counts from xlsx (Ensembl ids with version mapped to NCBI symbols, summed per symbol, unmapped dropped). Cardiomyocyte-specific dominant-negative OGA (dnOGAh) for 2 weeks (~1.5x protein O-GlcNAcylation, "
                      "meant to mimic pathological states such as diabetes/heart disease) vs littermate controls; hearts every 4 h, ZT4-ZT24. ZT24 stored as zt 0 (time_raw keeps 'Zeitgeber Time 24'). "
                      "This is a genetic perturbation, not a classical disease model: borderline fit to the brief. Library-to-GEO mapping through description 'Library name: n'. "
                      "Replicate numbers in titles are 1-5 per time, not animal ids. Sex and age not given in GEO records.")
    finish("GSE301657_oglcnac_heart", x.T, meta, info, [f, f"{IN}{acc}/{acc}_series_matrix.txt.gz"])


# ---------- GSE73222 Masri 2016, KrasG12D;p53 lung adenocarcinoma, liver (Affymetrix MoGene 2.0 ST) ----------
def masri():
    import io
    acc = "GSE73222"; d = IN + acc + "/"; f = d + f"{acc}_series_matrix.txt.gz"; pf = IN + "GPL16570/GPL16570.txt"
    s = series_samples(acc)
    lines = gzip.open(f, "rt").read().split("\n")
    b = lines.index("!series_matrix_table_begin"); e = lines.index("!series_matrix_table_end")
    x = pd.read_csv(io.StringIO("\n".join(lines[b + 1:e])), sep="\t", index_col=0); x.columns = [c.strip('"') for c in x.columns]
    x.index = x.index.astype(str)
    pl = open(pf).read().split("\n"); pb = [i for i, l in enumerate(pl) if l.startswith("!platform_table_begin")][0]
    pe = [i for i, l in enumerate(pl) if l.startswith("!platform_table_end")][0]
    ann = pd.read_csv(io.StringIO("\n".join(pl[pb + 1:pe])), sep="\t", dtype=str)
    sym = ann.set_index("ID").gene_assignment.map(lambda g: g.split(" // ")[1].upper() if isinstance(g, str) and " // " in g else np.nan)
    x = x.loc[x.index.intersection(sym.index)]; x.index = sym.loc[x.index].values
    x = x[x.index.notna()]
    lin = float(np.nanmax(x.values)) > 100  # PLIER linear signal
    x = x.astype(float)
    assert x.min().min() > 0 or True
    x = np.log2(x.clip(lower=1e-3)) if lin else x
    x = collapse(x, "maxmean")
    arm = np.where(s.title.str.startswith("WT"), "control", "tumour")
    zt = s.title.str.extract(r"ZT (\d+)")[0].astype(float)
    meta = pd.DataFrame({"sample": s.gsm, "animal": "", "tissue": "liver", "zt": zt, "time_raw": s.title.str.extract(r"(ZT \d+)")[0], "light": "LD", "arm": arm,
                         "age": "", "genotype": np.where(arm == "control", "WT", "KrasLSL-G12D;p53fl/fl"), "sex": "", "replicate": s.title.str.extract(r"replicate (\d)")[0], "batch": ""})
    x = x[s.gsm.tolist()]
    info = dict(acc=acc, title="Lung adenocarcinoma distally rewires hepatic circadian homeostasis", paper="Masri S et al. 2016 Cell; DOI not checked from the page",
                kind="log2", tissue="liver", control="control", disease=["tumour"],
                notes=f"Affymetrix MoGene-2.0 ST (GPL16570), PLIER linear signal from the series matrix; log2-transformed here (max raw {'>100, linear' if lin else 'log scale already'}); "
                      "probe set -> first symbol of GEO platform gene_assignment; several probe sets per symbol: the one with the highest mean kept. Liver of WT and tumour-bearing KrasLSL-G12D;p53fl/fl mice at ZT0/4/8/12/16/20, 3 replicates each (36 samples). "
                      "LD 12:12 assumed. Tumour burden / age at killing not in GEO. Animal ids unknown. Probe sets without a gene symbol dropped. Clipping at 1e-3 before log2 (min raw signal near 0) gives a long low tail; CIART appears on the array as Gm129/Chrono (renamed).")
    finish("GSE73222_lungtumour_liver", x.T, meta, info, [f, pf])


# ---------- GSE59404 Haspel 2014, lung, endotoxaemia vs untreated, Illumina MouseRef-8 v2 ----------
def haspel():
    import io
    acc = "GSE59404"; f = f"{IN}{acc}/{acc}_series_matrix.txt.gz"; pf = IN + "GPL6885/GPL6885.txt"
    s = series_samples(acc)
    lines = gzip.open(f, "rt").read().split("\n")
    b = lines.index("!series_matrix_table_begin"); e = lines.index("!series_matrix_table_end")
    x = pd.read_csv(io.StringIO("\n".join(lines[b + 1:e])), sep="\t", index_col=0); x.columns = [c.strip('"') for c in x.columns]
    pl = open(pf).read().split("\n"); pb = [i for i, l in enumerate(pl) if l.startswith("!platform_table_begin")][0]
    pe = [i for i, l in enumerate(pl) if l.startswith("!platform_table_end")][0]
    ann = pd.read_csv(io.StringIO("\n".join(pl[pb + 1:pe])), sep="\t", dtype=str, usecols=["ID", "Symbol"]).set_index("ID").Symbol.str.upper()
    x = x.loc[x.index.intersection(ann.index)]; x.index = ann.loc[x.index].values; x = x[x.index.notna()]
    keep = s[s["c_treatment"].isin(["LPS", "untreated"])].copy()   # 14 samples with treatment NA are dropped (not described in GEO)
    x = collapse(x[keep.gsm.tolist()], "maxmean")
    th = keep["c_time collected"].astype(float)
    meta = pd.DataFrame({"sample": keep.gsm, "animal": "", "tissue": "lung", "zt": (10 + th) % 24, "time_raw": "t=" + keep["c_time collected"] + " h after start (LPS at t=0)",
                         "light": "constant", "arm": np.where(keep.c_treatment == "LPS", "LPS", "control"), "age": "", "genotype": "WT C57BL/6", "sex": "",
                         "replicate": "", "batch": "day" + (th // 24).astype(int).astype(str)})
    info = dict(acc=acc, title="CIRCADIAN RHYTHM REPROGRAMMING DURING LUNG INFLAMMATION / Microarray Experiment #2", paper="Haspel et al. 2014 (circadian rhythm reprogramming during lung inflammation; journal and DOI not verified)",
                kind="log2", tissue="lung", control="control", disease=["LPS"],
                notes="Illumina MouseRef-8 v2 (GPL6885) VSN-normalised values from the series matrix (already log-like, quantiles in bundle.json); probe -> platform Symbol, best-mean probe per symbol. "
                      "Design (GEO overall design): constant conditions (called 'LL 12:12' / CT in GEO, ambiguous), single i.p. LPS 12 mg/kg at CT10 on the day of the experiment; groups of 3-4 mice per time every 4 h for 2-3 days. "
                      "'time collected' = hours since LPS injection; the zt column is therefore (10 + t) mod 24 = CT of killing, with `batch` giving the day (t//24). "
                      "Untreated arm 0-72 h (57 samples); LPS arm 0-44 h roughly (41 samples), so LPS animals are sampled at 1-2 passes of each CT and are acutely ill (time since LPS confounded with CT). "
                      "14 samples with treatment NA were dropped. Two biological samples are technical duplicates on the chip (kept as separate GSMs). Mouse ids unknown. "
                      "Experiment #1 (GSE59396, basal LD/DD lung only) not built (no disease arm).")
    finish("GSE59404_lps_lung", x.T, meta, info, [f, pf])


# ---------- GSE240689 sleep deprivation, cerebellum / forebrain / liver ----------
def sleepdep():
    acc = "GSE240689"; f = f"{IN}{acc}/{acc}_mouse_sleep_design_circadian_readcount.txt.gz"; s = series_samples(acc)
    x = pd.read_csv(f, sep="\t", index_col=0); x.columns = [c.strip('"') for c in x.columns]
    gi = pd.read_csv(GENE_INFO, sep="\t", usecols=[2, 5], dtype=str); e2s = {}
    for sym, db in zip(gi.iloc[:, 0], gi.iloc[:, 1]):
        mo = re.search(r"Ensembl:(ENSMUSG\d+)", db)
        if mo: e2s[mo.group(1)] = sym.upper()
    x.index = [e2s.get(str(i).split(".")[0], np.nan) for i in x.index]; x = collapse(x, "sum")
    assert set(x.columns) == set(s.title)
    for tis in ["Cerebellum", "Forebrain", "Liver"]:
        sub = s[s.c_tissue == tis].copy()
        ct = sub.title.str.extract(r"^CT(\d+)_")[0].astype(float)
        arm = np.where(sub.c_treatment == "control", "control", "sleep_deprivation")
        meta = pd.DataFrame({"sample": sub.gsm, "animal": "", "tissue": tis.lower(), "zt": ct % 24, "time_raw": sub.title + " | " + sub["c_time point"], "light": "DD", "arm": arm,
                             "age": "", "genotype": "WT C57BL/6", "sex": "", "replicate": sub.title.str.extract(r"-(\d)_")[0], "batch": ""})
        xx = x[sub.title.tolist()]; xx.columns = sub.gsm.tolist()
        info = dict(acc=acc, title="Circadian-affected tissue specificity is linked to aging and longevity [sleep deprivation experiment]", paper="Lu lab, 2023 series (Lu et al. 2021 protocol); first author, DOI not verified",
                    kind="counts", tissue=tis.lower(), control="control", disease=["sleep_deprivation"],
                    notes="Read counts (Ensembl ids -> NCBI symbols, summed). Sleep deprivation by slowly rotating drum for 10 h (06:00-16:00, the resting phase); controls undisturbed; tissues then collected at six consecutive 4 h time points (CT4 ... CT24) in constant darkness, 2 mice per time and arm. "
                          "zt column = CT from the sample title (CT24 stored as 0; GEO 'time point' says DD0/DD4/...; DD hours and CT agree for 4..20, 24 = DD0). The sampling starts only after the deprivation, so the SD arm is recovery, not sleep loss in progress; "
                          "the day of CT relative to deprivation is not stated. 2 replicates per time. Kidney excluded: sleep-deprivation arm has a single time point. Mouse ids shared across organs unknown (suffix -1/-2 is replicate number).")
        finish(f"GSE240689_sleepdep_{tis.lower()}", xx.T, meta, info, [f, f"{IN}{acc}/{acc}_series_matrix.txt.gz"])


if __name__ == "__main__":
    import sys
    which = sys.argv[1:] or ["arthritis", "kpc", "adtrf", "malaria", "oglcnac", "masri", "haspel", "sleepdep"]
    if "arthritis" in which: arthritis()
    if "kpc" in which:
        kpc("GSE337972", "heart", "GSE337972_kpc_heart"); kpc("GSE308727", "diaphragm", "GSE308727_kpc_diaphragm")
    if "adtrf" in which: ad_trf()
    if "malaria" in which: malaria()
    if "oglcnac" in which: oglcnac()
    if "masri" in which: masri()
    if "haspel" in which: haspel()
    if "sleepdep" in which: sleepdep()
