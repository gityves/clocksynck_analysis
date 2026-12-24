"""Build blind mouse bundles: clock removed / restored in one organ (A598). Parsing and presence checks only; no rhythm statistic.
Usage: python -I build.py NAME [NAME ...]   (reads <bundle>/raw/ of each bundle directory, writes expr.parquet, meta.csv, bundle.json, PROVENANCE.md)"""
import sys, os, re, json, gzip, hashlib, datetime, io
sys.path.insert(0, '/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A592_mouse_disease/scripts')
import numpy as np, pandas as pd
from gsm import read_series

OUT = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/outputs_bundles_mouse/'
CLOCK = "ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP TEF CIART BHLHE41".split()
COLS = ['sample', 'animal', 'tissue', 'zt', 'time_raw', 'light', 'arm', 'age', 'diet', 'feeding', 'genotype', 'sex', 'replicate', 'batch', 'clock_here', 'clock_elsewhere']
ALIAS = {"BMAL1": "ARNTL", "GM129": "CIART", "CHRONO": "CIART", "BHLHB3": "BHLHE41"}

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()

def tidy(df, kind):
    """df: samples x genes (columns symbols, any case). Upper-case, alias, collapse duplicates."""
    df = df.loc[:, [isinstance(c, str) and c not in ('', '-', 'nan') for c in df.columns]]
    df.columns = [ALIAS.get(c.upper(), c.upper()) for c in df.columns]
    if not df.columns.is_unique:
        if kind == 'counts': df = df.T.groupby(level=0).sum().T
        else:
            order = np.argsort(-df.mean(axis=0).values, kind='stable'); seen = set(); sel = []
            for i in order:
                if df.columns[i] not in seen: seen.add(df.columns[i]); sel.append(i)
            df = df.iloc[:, sorted(sel)]
    return df

def finish(name, acc, title, paper, kind, tissue, expr, meta, control, notes, files, urls, platform):
    meta = meta.copy()
    for c in COLS:
        if c not in meta.columns: meta[c] = ''
    meta = meta[COLS]
    assert list(meta['sample']) == list(expr.index) and expr.index.is_unique and expr.columns.is_unique
    assert meta['zt'].astype(float).between(0, 24).all()
    od = OUT + name; os.makedirs(od, exist_ok=True)
    expr = expr.astype('float32'); expr.to_parquet(od + '/expr.parquet'); meta.to_csv(od + '/meta.csv', index=False)
    miss = [g for g in CLOCK if g not in expr.columns]
    assert len(CLOCK) - len(miss) >= 11, miss
    q = np.nanquantile(expr.values[:, ::max(1, expr.shape[1] // 3000)], [0, .01, .25, .5, .75, .99, 1])
    tab = pd.crosstab(meta['arm'], meta['zt'].astype(float))
    arms = {}
    for a, g in meta.groupby('arm', sort=False):
        arms[a] = dict(n_samples=int(len(g)), n_clock_times=int(g.zt.astype(float).nunique()), times=sorted(map(float, g.zt.unique())),
                       animals_per_hour={str(k): int(v) for k, v in g.groupby(g.zt.astype(float)).size().items()},
                       clock_here=g.clock_here.iloc[0], clock_elsewhere=g.clock_elsewhere.iloc[0], feeding=g.feeding.iloc[0], light=g.light.iloc[0])
    b = dict(name=name, acc=acc, title=title, paper=paper, kind=kind, platform=platform, tissue=tissue, n_samples=len(meta), n_genes=int(expr.shape[1]), arms=arms,
             control_arm=control, clock_genes_missing=miss, value_quantiles_0_1_25_50_75_99_100=[float(x) for x in q], notes=notes)
    json.dump(b, open(od + '/bundle.json', 'w'), indent=1)
    with open(od + '/PROVENANCE.md', 'w') as f:
        f.write(f'# {name} ({acc})\nDownloaded {datetime.date.today()}; untrusted data, parsed only.\n\n')
        for u in urls: f.write(f'- URL: {u}\n')
        f.write('\n| file | size bytes | sha256 |\n|---|---|---|\n')
        for p in files: f.write(f'| {os.path.basename(p)} | {os.path.getsize(p)} | {sha(p)} |\n')
    print(f'=== {name}: {expr.shape} missing {miss}\nquantiles {np.round(q, 3)}\n{tab.to_string()}\n')

def geo(acc): return f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}'
def ftp(acc, f, sub='suppl'): return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{sub}/{f}'
def raw(name, f): return f'{OUT}{name}/raw/{f}'
def read_tab(path, **kw): return pd.read_csv(path, **kw)

def rec(sample, animal, tissue, zt, raw_t, arm, geno, clock_here, clock_else, feeding, light='LD', sex='', age='', diet='chow', batch=''):
    return dict(sample=sample, animal=animal, tissue=tissue, zt=float(zt), time_raw=raw_t, light=light, arm=arm, age=age, diet=diet, feeding=feeding,
                genotype=geno, sex=sex, replicate=animal, batch=batch, clock_here=clock_here, clock_elsewhere=clock_else)

# ------------------------------------------------------------------ Koronowski 2019
def GSE117134_liver():
    n = 'GSE117134_liver'; f = raw(n, 'GSE117134_casava_gene_expression.tsv.gz')
    X = read_tab(f, sep='\t', index_col=0).T
    m, _ = read_series(raw(n, 'GSE117134_series_matrix.txt.gz')); gsm = dict(zip(m['Sample_description'], m.index))
    assert set(gsm) == set(X.index), set(gsm) ^ set(X.index)
    spec = {'WT': ('WT', 'WT', 'yes', 'all'), 'KO': ('KO', 'Bmal1-stop-flox KO', 'no', 'none'), 'Liver-RE': ('LiverRE', 'Bmal1-stop-flox, Alb-Cre (liver reconstituted)', 'yes', 'none')}
    rows = []
    for s in X.index:
        g, z, r = re.match(r'(.+)_ZT(\d+)_BR(\d)', s).groups(); arm, geno, ch, ce = spec[g]
        rows.append(rec(gsm[s], f'{arm}_ZT{z}_{r}', 'liver', int(z), f'ZT{int(z)}', arm, geno, ch, ce, 'ad libitum', sex='female', age='8-12 weeks'))
    X.index = [gsm[s] for s in X.index]; X = tidy(X, 'tpm')
    notes = ['Replicate label BR1-3 = biological replicate (one liver per mouse; n=3 per arm per ZT per the series design text).',
             'Values: casava gene expression table (FPKM-like, units not stated in the series; kind=tpm by the rule for FPKM).',
             'Bmal1-stop-FL: a transcriptional stop cassette; reads upstream of the cassette may still map to Arntl, not verified.']
    finish(n, 'GSE117134', 'Dissecting the autonomy of the liver circadian clock', 'Koronowski 2019 Cell (title/accession match; DOI not read)', 'tpm', 'liver', X, pd.DataFrame(rows), 'WT', notes,
           [f, raw(n, 'GSE117134_series_matrix.txt.gz')], [geo('GSE117134'), ftp('GSE117134', 'GSE117134_casava_gene_expression.tsv.gz')], 'Illumina RNA-seq (platform not read)')

# ------------------------------------------------------------------ Greco 2021
def GSE158600_liver():
    n = 'GSE158600_liver'; f = raw(n, 'GSE158600_genes_fpkm.csv.gz')
    X = read_tab(f, index_col=0).T
    m, _ = read_series(raw(n, 'GSE158600_series_matrix.txt.gz'))
    key = {}
    for g, t in zip(m.index, m['Sample_title']):
        mm = re.match(r'(AL|TRF) (WT|KO|RE) TP(\d+) REP ?(\d)', t); feed, ge, tp, r = mm.groups(); key[(feed, ge, int(tp), int(r))] = g
    spec = {'WT': ('WT', 'WT', 'yes', 'all'), 'KO': ('KO', 'Bmal1-stop-flox KO', 'no', 'none'), 'RE': ('LiverRE', 'Bmal1-stop-flox, Alb-Cre (liver reconstituted)', 'yes', 'none')}
    rows = []; idx = []
    for s in X.index:
        feed, ge, tp, r = re.match(r'(AL|TRF|NF)_(WT|KO|RE)(\d+)_(\d)', s).groups(); feed = 'TRF' if feed == 'NF' else feed
        arm0, geno, ch, ce = spec[ge]; fe = 'ad libitum' if feed == 'AL' else 'night'
        arm = f'{arm0}' if feed == 'AL' else f'{arm0}_nightfed'
        # file replicate index (0-2) vs title REP (1-3): within a group (arm, ZT) the three animals are exchangeable; GSM matched by position
        rows.append(rec(None, f'{arm}_ZT{tp}_{r}', 'liver', int(tp), f'TP{tp}', arm, geno, ch, ce, fe, sex='male', age='8-12 weeks')); idx.append((feed, ge, int(tp), int(r)))
    # assign GSM within group in sorted order
    grp = {}
    for i, (feed, ge, tp, r) in enumerate(idx): grp.setdefault((feed, ge, tp), []).append((r, i))
    for (feed, ge, tp), lst in grp.items():
        lst.sort(); gs = sorted(g for (fd, gg, t, rr), g in key.items() if (fd, gg, t) == (feed, ge, tp)); assert len(gs) == len(lst), (feed, ge, tp, len(gs), len(lst))
        for (r, i), g in zip(lst, gs): rows[i]['sample'] = g
    X.index = [r['sample'] for r in rows]; X = tidy(X, 'tpm')
    notes = ['Feeding: AL ad libitum; TRF in the file names = NF, feeding restricted to ZT12-24 for 2 weeks (series design text). Times TP0..TP20 = ZT0..20 (design text: livers at ZT0,4,8,12,16,20).',
             'GSM-to-column assignment within one arm x hour group is by sorted order (animals of one group are exchangeable; the within-group labelling of the file columns 0-2 vs titles REP1-3 not resolved).',
             'Values FPKM (Cufflinks-style tracking_id); kind=tpm by the FPKM rule. Bmal1-stop-FL allele: reads upstream of the stop cassette may still map to Arntl, not verified.']
    finish(n, 'GSE158600', 'Impact of circadian time, feeding-fasting rhythm and the autonomous clock on the transcriptome', 'Greco 2021 Sci Adv (title/accession match; DOI not read)', 'tpm', 'liver', X, pd.DataFrame(rows), 'WT', notes,
           [f, raw(n, 'GSE158600_series_matrix.txt.gz')], [geo('GSE158600'), ftp('GSE158600', 'GSE158600_genes_fpkm.csv.gz')], 'Illumina RNA-seq (platform not read)')

# ------------------------------------------------------------------ Smith-lab series (liver + muscle RE, ad libitum)
def lmre(tissue):
    n = f'GSE197455_{tissue}'; f = raw(n, 'GSE197455_genes.fpkm_table.csv.gz')
    X = read_tab(f, index_col=0).T
    pre = 'mus' if tissue == 'muscle' else 'liver'
    X = X.loc[[s for s in X.index if s.startswith(pre + '_')]]
    m, _ = read_series(raw(n, 'GSE197455_series_matrix.txt.gz'))
    spec = {'WT_Dub': ('WT', 'WT', 'yes', 'all'), 'LMRE': ('BothRE', 'Bmal1-stop-flox, Alb-Cre and Hsa-Cre (liver + muscle reconstituted)', 'yes', 'liver and muscle only')}
    rows = []
    for s in X.index:
        g, z, r = re.match(rf'{pre}_(WT_Dub|LMRE)_ZT(\d+)_(\d)', s).groups(); arm, geno, ch, ce = spec[g]
        if arm == 'BothRE': ce = 'liver and muscle only'
        rows.append(rec(s, f'{arm}_ZT{z}_{r}', tissue, int(z), f'ZT{int(z)}', arm, geno, 'yes', ce, 'ad libitum'))
    X = tidy(X, 'tpm')
    notes = ['Sample id = column name of the FPKM table; the GSM titles (Tissue arm ZT-rep) cannot be matched one-to-one to column replicate indices (title replicate numbers 1-6 vs file indices 0-2), so GSM ids are not used. Animals in one arm x hour group are exchangeable.',
             'clock_here=yes in both arms: for BothRE the clock is restored in liver and in skeletal muscle (this series); the other organs stay clockless. The KO and single-organ RE arms of this series are not in this GEO record (muscle-only RE in GSE197726; liver-only RE in GSE117134/GSE158600).',
             'FPKM (tracking_id); kind=tpm. Light-dark 12:12, ad libitum (series design text).']
    finish(n, 'GSE197455', 'Interaction of muscle and liver circadian clocks on the transcriptome', 'Greco/Koronowski/Sassone-Corsi line (Smith 2023 Cell Rep Med? not verified; accession title only)', 'tpm', tissue, X, pd.DataFrame(rows), 'WT', notes,
           [f, raw(n, 'GSE197455_series_matrix.txt.gz')], [geo('GSE197455'), ftp('GSE197455', 'GSE197455_genes.fpkm_table.csv.gz')], 'Illumina RNA-seq (platform not read)')
def GSE197455_liver(): lmre('liver')
def GSE197455_muscle(): lmre('muscle')

def GSE197726_muscle():
    n = 'GSE197726_muscle'
    m, _ = read_series(raw(n, 'GSE197726_series_matrix.txt.gz'))
    gs = {}
    for g, t in zip(m.index, m['Sample_title']):
        mm = re.match(r'(WT|KO|mRE)[_ ]+ZT ?(\d+)-(\d+)', t); gs[(mm.group(1), int(mm.group(2)), int(mm.group(3)))] = g
    spec = {'WT': ('WT', 'WT', 'yes', 'all', 'WT'), 'KO': ('KO', 'Bmal1-stop-flox KO', 'no', 'none', 'KO'), 'RE': ('MuscleRE', 'Bmal1-stop-flox, Hsa-Cre (muscle reconstituted)', 'yes', 'none', 'mRE')}
    frames = []; rows = []; fl = []
    for k, (arm, geno, ch, ce, tt) in spec.items():
        f = raw(n, f'GSE197726_expression{k}.tsv.gz'); fl.append(f)
        X = read_tab(f, sep='\t', index_col=0).T
        for s in X.index:
            z, r = re.match(r'ZT_(\d+)_REP_(\d+)', s).groups()
            rows.append(rec(gs[(tt, int(z), int(r))], f'{arm}_ZT{z}_{r}', 'gastrocnemius muscle', int(z), f'ZT{int(z)}', arm, geno, ch, ce, 'ad libitum'))
        X.index = [gs[(tt, int(re.match(r'ZT_(\d+)_REP_(\d+)', s).group(1)), int(re.match(r'ZT_(\d+)_REP_(\d+)', s).group(2)))] for s in X.index]; frames.append(tidy(X, 'tpm'))
    X = pd.concat(frames, axis=0, join='inner'); X = tidy(X, 'tpm')
    notes = ['Title replicate numbers (1-6) are animal labels across the 6 hours; GSM matched on (arm, ZT, replicate) in titles = file column names.',
             'Gastrocnemius; FPKM per file (units not stated); kind=tpm. Light-dark 12:12, ad libitum (series design text). Inner join of genes across the 3 files.']
    finish(n, 'GSE197726', 'Interrogating the diurnal transcriptome of the muscle autonomous clock in vivo', 'Greco/Koronowski/Sassone-Corsi line (Smith 2023 not verified; accession title only)', 'tpm', 'gastrocnemius muscle', X, pd.DataFrame(rows), 'WT', notes,
           fl + [raw(n, 'GSE197726_series_matrix.txt.gz')], [geo('GSE197726')] + [ftp('GSE197726', f'GSE197726_expression{k}.tsv.gz') for k in spec], 'Illumina RNA-seq (platform not read)')

# ------------------------------------------------------------------ gene maps
GENE_INFO = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/mouse_gene_map/Mus_musculus.gene_info.gz'
def maps():
    t = pd.read_csv(GENE_INFO, sep='\t', usecols=[1, 2, 5], dtype=str)
    ens = {}
    for sym, x in zip(t['Symbol'], t['dbXrefs']):
        for e in str(x).split('|'):
            if e.startswith('Ensembl:'): ens[e[8:]] = sym
    return ens, dict(zip(t['GeneID'], t['Symbol']))

def by_ensembl(X):
    """X samples x ENSMUSG; returns samples x symbol (unmapped dropped)."""
    ens, _ = maps(); keep = [c for c in X.columns if str(c).split('.')[0] in ens]
    X = X[keep].copy(); X.columns = [ens[str(c).split('.')[0]] for c in keep]; return X

def zt_of(s): return float(re.search(r'(\d+(?:\.\d+)?)', str(s)).group(1))

# ------------------------------------------------------------------ whole-body Bmal1 KO with night feeding (Tsc1/Raptor liver KO series)
def GSE301899_liver():
    n = 'GSE301899_liver'; f = raw(n, 'GSE301899_Table1_13rhythms_counts.txt.gz')
    X = pd.read_csv(f, sep='\t', index_col=0).T
    spec = {  # prefix_feeding_treatment -> arm, genotype, clock_here, clock_else, feeding
        'WT_LB_Ctrl': ('WT_adlib', 'WT', 'yes', 'all', 'ad libitum'), 'WT_NF_Ctrl': ('WT_nightfed', 'WT', 'yes', 'all', 'night'),
        'WT_AF_Ctrl': ('WT_arrhythmicfed', 'WT', 'yes', 'all', 'arrhythmic (fed at varying times)'),
        'BMKO_NF_Ctrl': ('KO_nightfed', 'whole-body Bmal1 KO', 'no', 'none', 'night'),
        'AC_NF_Ctrl': ('AlbCre_nightfed', 'Alb-Cre control', 'yes', 'all', 'night'),
        'TSKO_NF_Tsc1LKO': ('Tsc1LKO_nightfed', 'liver Tsc1 KO (clock intact)', 'yes', 'all', 'night'),
        'RPLKO_NF_RaptorLKO': ('RaptorLKO_nightfed', 'liver Raptor KO (clock intact)', 'yes', 'all', 'night')}
    rows = []; keep = []
    for s in X.index:
        mm = re.match(r'(.+)_ZT(\d+)_[Rr]ep(\d)$', s); g, z, r = mm.groups()
        if g not in spec: continue
        arm, geno, ch, ce, fe = spec[g]; keep.append(s)
        rows.append(rec(s, f'{arm}_rep{r}', 'liver', int(z), f'ZT{z}', arm, geno, ch, ce, fe, sex='male', batch=''))
    X = X.loc[keep]
    X = tidy(X, 'tpm')
    notes = ['Table1 holds 13 rhythm groups; kept: untreated arms (WT ad libitum / night-fed / arrhythmically fed, whole-body Bmal1 KO night-fed, Alb-Cre control night-fed, liver Tsc1 KO and Raptor KO night-fed). Dropped: vehicle, rapamycin and AZD8055 injected arms (drug treated).',
             'Times ZT02,06,...,22 (every 4 h, offset by 2 h); 3 replicates per hour (replicate = Rep1-3, animal pairing across hours not stated). QuantSeq 3-prime FWD library; values are decimal (normalised) counts, normalisation not stated: kind=tpm (linear).',
             'Whole-body KO under night feeding gives the imposed feeding rhythm. Bmal1 KO allele (exons deleted?) not verified.']
    finish(n, 'GSE301899', 'mTOR signaling contributes to system-driven rhythmic gene expression in mouse liver', 'accession title only (paper not identified)', 'tpm', 'liver', X, pd.DataFrame(rows), 'WT_nightfed', notes,
           [f] + [raw(n, x) for x in os.listdir(f'{OUT}{n}/raw') if 'series_matrix' in x], [geo('GSE301899'), ftp('GSE301899', 'GSE301899_Table1_13rhythms_counts.txt.gz')], 'Illumina (QuantSeq 3-prime)')

# ------------------------------------------------------------------ Weger 2021
def GSE135898_liver():
    n = 'GSE135898_liver'; f = raw(n, 'GSE135898_counts_v4.txt.gz')
    X = pd.read_csv(f, sep='\t', index_col=0).T
    m, _ = read_series(raw(n, 'GSE135898_series_matrix.txt.gz'))
    spec = {('Bmal1', 'WT'): ('Bmal1WT', 'WT (Bmal1)', 'yes', 'all'), ('Bmal1', 'KO'): ('Bmal1KO', 'whole-body Bmal1 KO', 'no', 'none'),
            ('CRY', 'WT'): ('CryWT', 'WT (Cry1/2)', 'yes', 'all'), ('CRY', 'KO'): ('CryKO', 'whole-body Cry1/2 double KO', 'no', 'none')}
    titles = {t.replace('KO_1', 'KO1'): g for g, t in zip(m.index, m['Sample_title'])}; rows = []
    for s in X.index:
        mm = re.match(r'(Bmal1|CRY)_(WT|KO)(\d+)_(AL|RF)_RNA_zt(\d+)_?$', s); line, g, a, fd, z = mm.groups()
        arm0, geno, ch, ce = spec[(line, g)]; arm = f'{arm0}_{"adlib" if fd == "AL" else "nightfed"}'
        gsm = titles[f'Liver, {line}_{g}{a}_{fd}_RNA_zt{int(z):02d}']
        rows.append(rec(gsm, f'{arm}_{a}', 'liver', int(z), f'zt{int(z):02d}', arm, geno, ch, ce, 'ad libitum' if fd == 'AL' else 'night', sex='', age='12-16 weeks'))
    X.index = [r['sample'] for r in rows]
    X = by_ensembl(X); X = tidy(X, 'counts')
    notes = ['One liver per animal per hour; "animal" = the series number in the column name (e.g. KO1, KO8 = two animals per arm and hour). Feeding RF = night-restricted feeding, AL = ad libitum (series title/design). Column zt0_ read as ZT0.',
             'Counts v4 by Ensembl gene id; mapped to symbols via NCBI gene_info (Ensembl cross-references), unmapped dropped. Exon deletion in the KO alleles (Bmal1 exon 8? Cry1/2) not checked.']
    finish(n, 'GSE135898', 'Temporal profiles of gene expression in Cry1/2 KO, Bmal1 KO under night restricted feeding and ad libitum feeding regimen', 'Weger 2021 (title/accession match; DOI not read)', 'counts', 'liver', X, pd.DataFrame(rows), 'Bmal1WT_adlib', notes,
           [f, raw(n, 'GSE135898_series_matrix.txt.gz')], [geo('GSE135898'), ftp('GSE135898', 'GSE135898_counts_v4.txt.gz')], 'Illumina RNA-seq (platform not read)')

# ------------------------------------------------------------------ Guan 2020 (hepatocyte Rev-erb a/b KO)
def GSE143524_liver():
    n = 'GSE143524_liver'; fl = []; frames = []; rows = []
    m, _ = read_series(raw(n, 'GSE143524_series_matrix.txt.gz'))
    gs = {t: g for g, t in zip(m.index, m['Sample_title'])}
    for tag, fname, fe in [('Ad_lib', 'GSE143524_Ad_lib_feeding_counts.txt.gz', 'ad libitum'), ('RPF', 'GSE143524_Reverse_Phase_Feeding_counts.txt.gz', 'day (reverse-phase: fed in the light phase)')]:
        f = raw(n, fname); fl.append(f); d = pd.read_csv(f, sep='\t', index_col=0)
        sym = d['Annotation/Divergence'].astype(str).str.split('|').str[0]
        d = d.iloc[:, 7:]; d.index = sym.values; X = d.T
        for s in X.index:
            mm = re.match(r'(GFP|CRE)(\d)_ZT(\d+)$', s) or re.match(r'ZT(\d+)_(GFP|CRE)(\d)$', s)
            g = [x for x in mm.groups()]
            if mm.re.pattern.startswith('ZT'): z, ge, r = g
            else: ge, r, z = g
            arm = f'{"Control" if ge == "GFP" else "HepRevErbKO"}_{"adlib" if tag == "Ad_lib" else "dayfed"}'
            geno = 'AAV-GFP control' if ge == 'GFP' else 'hepatocyte Rev-erb a/b double KO (AAV-Cre)'
            t = f'RNAseq_{tag}_{"WT" if ge == "GFP" else "KO"}_ZT{z}_rep{r}'
            rows.append(rec(gs[t], f'{arm}_{r}', 'liver', int(z), f'ZT{z}', arm, geno, 'yes' if ge == 'GFP' else 'no', 'all', fe, sex='male'))
        X.index = [gs[f'RNAseq_{tag}_{"WT" if re.search("GFP", s) else "KO"}_ZT{re.search(r"ZT(\d+)", s).group(1)}_rep{re.search(r"(?:GFP|CRE)(\d)|(?:GFP|CRE)(\d)", s).group(1) or re.search(r"(?:GFP|CRE)(\d)", s).group(1)}'] for s in X.index]
        frames.append(tidy(X, 'counts'))
    X = pd.concat(frames, axis=0, join='inner')
    notes = ['Hepatocyte-specific Rev-erb alpha/beta double KO (AAV Cre) vs GFP control; whole liver RNA; 8 hours ZT1,4,...,22, n=3 per hour. Two feeding schedules: ad libitum and reverse-phase (day) feeding.',
             'HOMER-style tag counts per RefSeq transcript (half-integers occur), summed per gene symbol (first token of the Annotation column); GSM assigned via title (Ad_lib/RPF, WT=GFP, KO=CRE, ZT, rep). Rev-erb KO is hepatocyte-only: other liver cells keep the clock; Rev-erb loss is not loss of the whole clock. Allele exon deletion not checked.',
             'Other files of the series (EC, KC counts) are not liver bulk and not used.']
    finish(n, 'GSE143524', 'The Hepatocyte Clock and Feeding Interdependently Control Chrono-Homeostasis of Multiple Liver Cell Types (RNA-seq)', 'Guan 2020 Mol Cell (title/accession match; DOI not read)', 'counts', 'liver', X, pd.DataFrame(rows), 'Control_adlib', notes,
           fl + [raw(n, 'GSE143524_series_matrix.txt.gz')], [geo('GSE143524')] + [ftp('GSE143524', x) for x in ['GSE143524_Ad_lib_feeding_counts.txt.gz', 'GSE143524_Reverse_Phase_Feeding_counts.txt.gz']], 'Illumina RNA-seq (platform not read)')

# ------------------------------------------------------------------ kidney tubule Bmal1 cKO
def GSE216252_kidney():
    import tarfile
    n = 'GSE216252_kidney'; tf = raw(n, 'GSE216252_RAW.tar'); m, _ = read_series(raw(n, 'GSE216252_series_matrix.txt.gz'))
    suff = dict(zip(m['Sample_description'], m.index)); cols = {}
    with tarfile.open(tf) as t:
        for mem in t.getmembers():
            g = mem.name.split('_')[0]; d = pd.read_csv(io.BytesIO(gzip.decompress(t.extractfile(mem).read())), sep='\t', index_col=0); cols[g] = d.iloc[:, 0]
    X = pd.DataFrame(cols).T
    rows = []
    for g in X.index:
        r = m.loc[g]; geno = r['ch:genotype']; ko = 'cKO' in r['Sample_title'] or 'Conditional' in geno
        z = zt_of(r['ch:zeitgeber time']); rep = re.search(r'rep (\d)', r['Sample_title']).group(1)
        arm = 'tubuleKO' if ko else 'Control'
        rows.append(rec(g, f'{arm}_{rep}', 'kidney (renal tubule)', z, r['ch:zeitgeber time'], arm, 'renal tubule Arntl (Bmal1) conditional KO' if ko else 'control genotype', 'no' if ko else 'yes', 'all', 'ad libitum', sex='male'))
    X = by_ensembl(X); X = tidy(X, 'counts')
    notes = ['Renal tubule RNA; 5 animals per genotype and hour (rep label in titles = animal index per hour); sample count files named by GSM; "processed_counts" per sample, summed to symbols via NCBI Ensembl cross-references.',
             'Feeding not stated in the record (assumed ad libitum, 12:12 LD per design text). The Cre driver and the deleted exon are not read here; the Arntl reads of the cKO may persist upstream of the deletion.']
    finish(n, 'GSE216252', 'Multiomics reveals multilevel control of renal and systemic metabolism by the renal tubular circadian clock', 'accession title (paper not identified here)', 'counts', 'kidney', X, pd.DataFrame(rows), 'Control', notes,
           [tf, raw(n, 'GSE216252_series_matrix.txt.gz')], [geo('GSE216252'), ftp('GSE216252', 'GSE216252_RAW.tar')], 'Illumina RNA-seq (platform not read)')

# ------------------------------------------------------------------ Dyar 2014 (muscle-specific Bmal1 KO), Affy ST custom CDF
def muscle_dyar(tag, tissue_name):
    n = f'GSE43071_{tag}'; m, t = read_series(raw(n, 'GSE43071_series_matrix.txt.gz')); _, ent = maps()
    m = m[m['ch:tissue'].str.contains(tissue_name)]
    t = t[m.index].copy(); t.index = [str(i).replace('_at', '') for i in t.index]
    t = t.loc[[i for i in t.index if i in ent]]; t.index = [ent[i] for i in t.index]
    X = t.T; X = tidy(X, 'log2')
    rows = []
    for g in X.index:
        r = m.loc[g]; ko = 'knockout' in r['ch:genotype/variation']
        z = zt_of(r['ch:time point']); arm = 'muscleKO' if ko else 'Control'
        rows.append(rec(g, str(r['ch:source animal id']), tissue_name + ' muscle', z, r['ch:time point'], arm, 'muscle-specific Bmal1 KO (mKO)' if ko else 'Cre-negative littermate control', 'no' if ko else 'yes', 'all', 'ad libitum', light='LD (assumed)', sex='male', age='5 months', batch=str(r['ch:strain background'])))
    notes = ['Rows are Entrez-gene probe sets ("<GeneID>_at", custom-CDF style): mapped via NCBI gene_info Entrez id -> symbol. RMA log2 (series processing text). Soleus and tibialis anterior were taken from the same animals (source animal id) and are two bundles.',
             'Feeding not stated in the record (ad libitum assumed; 12:12 LD per design text not read in full). Muscle-specific Cre (Acta1/HSA) deletes Bmal1 exon 8; Affy ST probes sit on several exons so residual signal can exist (not verified).']
    finish(n, 'GSE43071', 'Circadian transcriptome of fast tibialis anterior (TA) and slow soleus (SOL) skeletal muscles from muscle-specific Bmal1 KO and control Cre- littermates', 'Dyar 2014 Mol Metab (title/accession match; DOI not read)', 'log2', tissue_name + ' muscle', X, pd.DataFrame(rows), 'Control', notes,
           [raw(n, 'GSE43071_series_matrix.txt.gz')], [geo('GSE43071')], 'Affymetrix GPL13730 (custom CDF, Entrez ids)')
def GSE43071_soleus(): muscle_dyar('soleus', 'soleus')
def GSE43071_tibialis(): muscle_dyar('tibialis', 'tibialis anterior')

# ------------------------------------------------------------------ Young lab cardiomyocyte Bmal1 KO heart
def GSE43073_heart():
    n = 'GSE43073_heart'; m, t = read_series(raw(n, 'GSE43073_series_matrix.txt.gz'))
    rows_ = []; on = False
    for l in gzip.open(raw(n, 'GPL6885.annot.gz'), 'rt', errors='replace'):
        if l.startswith('!platform_table_begin'): on = True; hdr = next(gzip.open(raw(n, 'GPL6885.annot.gz'), 'rt')); continue
    ann = pd.read_csv(raw(n, 'GPL6885.annot.gz'), sep='\t', comment='!', skiprows=27, usecols=['ID', 'Gene symbol'], dtype=str)
    ann = ann.dropna(subset=['Gene symbol']); sm = dict(zip(ann['ID'], ann['Gene symbol']))
    t = t.loc[[i for i in t.index if i in sm]]; t.index = [sm[i] for i in t.index]
    X = t.T; X = tidy(X, 'tpm')
    rows = []
    for g in X.index:
        r = m.loc[g]; ko = r['Sample_description'].startswith('KO'); z = zt_of(r['ch:zt time']); arm = 'cardiomyocyteKO' if ko else 'WT'
        an = re.search(r'\[(\d+)\]', r['Sample_title']).group(1)
        rows.append(rec(g, an, 'heart (whole)', z, str(r['ch:zt time']), arm, 'cardiomyocyte-specific Bmal1 KO (CBK)' if ko else 'WT', 'no' if ko else 'yes', 'all', 'ad libitum', light='LD (assumed)', sex='male'))
    notes = ['Whole hearts every 3 h (ZT0,3,...,21; 8 hours), n=4 per genotype and hour by sample titles ("[n]" = animal number). Illumina MouseRef-8 v2 (GPL6885); symbols from GPL6885 annot.',
             'Series values are linear, background-subtracted bead intensities with negative values (quantiles in bundle.json): stored as given, kind=tpm (linear), take care with logs. Cardiomyocyte KO only; the other heart cells keep the clock. Whole-heart signal mixes both. Feeding not stated (assumed ad libitum).']
    finish(n, 'GSE43073', 'IMPACT OF CARDIOMYOCYTE-SPECIFIC BMAL1 DELETION ON MYOCARDIAL GENE EXPRESSION, METABOLISM, AND CONTRACTILE FUNCTION', 'Young lab, Bray/Durgan 2008-2014 (accession title only; DOI not read)', 'tpm', 'heart', X, pd.DataFrame(rows), 'WT', notes,
           [raw(n, 'GSE43073_series_matrix.txt.gz'), raw(n, 'GPL6885.annot.gz')], [geo('GSE43073'), 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6885/annot/GPL6885.annot.gz'], 'Illumina MouseRef-8 v2 (GPL6885)')

# ------------------------------------------------------------------ Paschos 2012 adipocyte Bmal1 KO, liver read-out
def GSE115264_liver():
    n = 'GSE115264_liver'; f = raw(n, 'GSE115264_FINAL_master_list_of_genes_counts_MIN.sense.8_paschos_rnaseq1.highExp.txt.gz')
    d = pd.read_csv(f, sep='\t', index_col=0, low_memory=False)
    sym = d['geneSymbol'].astype(str); X = d[[c for c in d.columns if c.startswith('Sample_')]].astype(float); X.index = sym.values; X = X.T
    m, _ = read_series(raw(n, 'GSE115264_series_matrix.txt.gz')); ti = dict(zip(m['Sample_title'], m.index)); rows = []
    for s in X.index:
        r = m.loc[ti[s]]; ko = 'knockout' in r['ch:genotype']; arm = 'adipocyteKO' if ko else 'WT'
        rows.append(rec(ti[s], f'{arm}_{r["ch:replicate"]}', 'liver', zt_of(r['ch:sample collection time']), str(r['ch:sample collection time']), arm, 'adipocyte-specific Bmal1 KO (aP2-Cre)' if ko else 'WT',
                        'yes', 'all but adipocytes' if ko else 'all', 'ad libitum', light='LD? (see notes)', sex='male', age='4-6 months'))
    X.index = [r['sample'] for r in rows]; X = tidy(X, 'counts')
    notes = ['The liver of mice whose ADIPOCYTE clock is removed (liver clock intact); controls WT. 4 mice per genotype per hour (replicate 1-4, design text); times 0,4,8,12,16,20.',
             'The same 48 libraries (GP ids) are in GSE95357, whose design text says mice were in constant darkness and fasted 24 h before collection (so zt would be CT), and whose sample records say female, 38-105 weeks; GSE115264 says male, 4-6 months, LD not stated. These conflict; the bundle uses GSE115264 records and light is unresolved. Not verified that the two count tables are identical.',
             'Counts: gene-level tables (highExp subset, 22354 rows) with very large values (up to 1e6 per gene), presumably summed sense reads; geneSymbol column used.']
    finish(n, 'GSE115264', 'WT and aP2-Cre Adipocyte Bmal1 KO 24hr Time Course, Liver Tissue RNA-seq', 'Paschos 2012 Nat Med line (accession title only; GSE95357 duplicate library ids)', 'counts', 'liver', X, pd.DataFrame(rows), 'WT', notes,
           [f, raw(n, 'GSE115264_series_matrix.txt.gz')], [geo('GSE115264')], 'Illumina HiSeq 2000 (GPL13112)')

# ------------------------------------------------------------------ Cardiomyocyte clock mutant (CCM), atria / ventricle
def GSE10045(tag, tissue_name):
    n = f'GSE10045_{tag}'; m, t = read_series(raw(n, 'GSE10045_series_matrix.txt.gz'))
    ann = pd.read_csv(raw(n, 'GPL6333.annot.gz'), sep='\t', comment='!', usecols=['ID', 'Gene symbol'], dtype=str, skiprows=26).dropna(subset=['Gene symbol'])
    sm = dict(zip(ann['ID'], ann['Gene symbol'])); m = m[m['Sample_source_name_ch1'] == tissue_name]
    t = t[m.index]; keep = [i for i in t.index if i in sm]; print('probe coverage', len(keep), '/', len(t))
    t = t.loc[keep]; t.index = [sm[i] for i in keep]; X = tidy(t.T, 'tpm'); rows = []
    for g in X.index:
        r = m.loc[g]; ko = r['ch:char'] == 'Transgenic'; z = zt_of(r['ch:char#2']); arm = 'cardiomyocyteMutant' if ko else 'WT'
        rows.append(rec(g, re.search(r'Animal (\d+)', r['Sample_title']).group(1), tissue_name.lower(), z, r['ch:char#2'], arm, 'cardiomyocyte-specific dominant-negative Clock (CCM) transgenic' if ko else 'WT', 'no' if ko else 'yes', 'all', 'ad libitum', light='LD (assumed)', sex='male'))
    notes = ['Atrial and ventricular tissue from wild-type and CCM transgenic mice (clock disrupted in cardiomyocytes only) every 3 h (ZT0..21, 8 hours), n=4 per hour per genotype by the design text; the series mixes atria and ventricles, split here into two bundles; "animal" = animal number in the title (a few hours have 3-5 samples: see table).',
             'Illumina bead array (GPL6333); symbols from GPL6333 annot; linear bead signal after background subtraction with negative values (quantiles in bundle.json), stored as given: kind=tpm (linear), not log. Feeding and light regimen not read in the record (ad libitum / LD assumed).',
             'The transgene is a dominant-negative Clock allele: the endogenous gene is still transcribed, so reads of Clock stay present.']
    finish(n, 'GSE10045', 'Disruption of the Circadian Clock within the Cardiomyocyte', 'Bray 2008 Am J Physiol (accession title only; DOI not read)', 'tpm', tissue_name.lower(), X, pd.DataFrame(rows), 'WT', notes,
           [raw(n, 'GSE10045_series_matrix.txt.gz'), raw(n, 'GPL6333.annot.gz')], [geo('GSE10045'), 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6333/annot/GPL6333.annot.gz'], 'Illumina MouseWG-6 v1 (GPL6333)')
def GSE10045_atria(): GSE10045('atria', 'Atria')
def GSE10045_ventricle(): GSE10045('ventricle', 'Ventricles')

# ------------------------------------------------------------------ Paschos 2012 inguinal adipose, adipocyte Bmal1 KO (arrays)
def GSE35026_inguinalWAT():
    sys.path.insert(0, '/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A592_mouse_disease/scripts')
    import build_metabolic as bm
    n = 'GSE35026_inguinalWAT'; m, t = read_series(raw(n, 'GSE35026_series_matrix.txt.gz'))
    X = bm.array_expr('GSE35026', 'GPL6246', t); X = tidy(X, 'log2'); rows = []
    for g in X.index:
        r = m.loc[g]; ko = 'KO' in r['Sample_description']; arm = 'adipocyteKO' if ko else 'Control'
        rows.append(rec(g, f'{arm}_{re.search(r"rep(\d)", r["Sample_title"]).group(1)}', 'inguinal adipose tissue', float(re.search(r'CT(\d+)', r['Sample_description']).group(1)), re.search(r'(CT\d+)', r['Sample_description']).group(1), arm,
                        'aP2-Cre Bmal1 fl/fl (adipocyte KO)' if ko else 'Bmal1 fl/fl control', 'no' if ko else 'yes', 'all but adipocytes' if ko else 'all', 'ad libitum', light='DD', sex=''))
    notes = ['Constant darkness (circadian time CT0, 6, 12, 18; 4 hours, 3 animals per genotype and hour), from the design text. aP2-Cre also deletes in some non-adipocyte cells; Bmal1 exon status not checked.',
             'Affymetrix Mouse Gene 1.0 ST (GPL6246): probe-to-symbol by the A592 helper (first gene assignment); series values already log2 (RMA, per the helper).', 'Sex and feeding not read.']
    finish(n, 'GSE35026', 'Expression data in inguinal adipose tissue at different circadian times', 'Paschos 2012 Nat Med (title/accession; DOI not read)', 'log2', 'inguinal adipose tissue', X, pd.DataFrame(rows), 'Control', notes,
           [raw(n, 'GSE35026_series_matrix.txt.gz')], [geo('GSE35026')], 'Affymetrix GPL6246')

# ------------------------------------------------------------------ helpers for the second round
def gsm_by_group(cols_keys, gsm_keys):
    """cols_keys: {column: group}; gsm_keys: {gsm: group}; GSM assigned within a group by sorted order (animals of one arm x hour are exchangeable)."""
    out = {}; grp_c = {}; grp_g = {}
    for c, k in cols_keys.items(): grp_c.setdefault(k, []).append(c)
    for g, k in gsm_keys.items(): grp_g.setdefault(k, []).append(g)
    for k, cs in grp_c.items():
        gs = sorted(grp_g[k]); assert len(gs) == len(cs), (k, len(gs), len(cs))
        for c, g in zip(sorted(cs), gs): out[c] = g
    return out

# ------------------------------------------------------------------ Mortimer 2024 (epidermis; clock restored in epidermis, brain, both)
def mortimer(acc, suffix, lightword, light):
    n = f'{acc}_epidermis' + ('_dd' if light == 'DD' else '')
    m, _ = read_series(raw(n, f'{acc}_series_matrix.txt.gz'))
    spec = {'WT': ('WT', 'WT', 'yes', 'all'), 'EpiRE': ('EpiRE', None, 'yes', 'none'), 'BrainRE': ('BrainRE', None, 'no', 'brain (Syt10-Cre, SCN-restricted)'), 'RERE': ('BrainEpiRE', None, 'yes', 'brain and epidermis only')}
    tt = {}
    for g, t in zip(m.index, m['Sample_title']):
        mm = re.match(r'(\w+?)_(ZT|CT)(\d+)_(\d)', t); a, _, z, r = mm.groups(); tt[(a, int(z), int(r))] = g
    frames = []; rows = []; fl = []
    for key, (arm, geno0, ch, ce) in spec.items():
        f = raw(n, f'{acc}_JTK_{key}.RNAseq_{suffix}.txt.gz'); fl.append(f)
        d = pd.read_csv(f, sep='\t', index_col=1); d = d[[c for c in d.columns if re.match(r'\d[A-Z][ZC]\d', c)]]
        tl = {'BrainRE': 'BRE'}.get(key, key); zs = sorted({k[1] for k in tt if k[0] == tl}); X = d.T
        gi = m[m['Sample_description'].str.contains(f'JTK_{key}')].iloc[0]; geno = gi['ch:genotype'] + ' (' + gi['ch:clock reconsitution status'] + ')'
        gsm = {}
        for c in X.index:
            p, r = int(c[0]) - 1, int(c[-1]); gsm[c] = tt[(tl, zs[p], r)]; sx = m.loc[gsm[c], 'ch:gender']
            rows.append(rec(gsm[c], f'{arm}_{r}', 'skin epidermis', zs[p], ('ZT' if light == 'LD' else 'CT') + str(zs[p]), arm, geno, ch, ce, 'ad libitum', light=light, sex=sx.lower(), age=''))
        X.index = [gsm[c] for c in X.index]; frames.append(tidy(X, 'log2'))
    X = pd.concat(frames, axis=0, join='inner')
    notes = ['Per-sample values are the inputs of the authors\' JTK_CYCLE tables (supplementary JTK_*.RNAseq_*.txt.gz, columns 1WZ1..6WZ4 = hour index x replicate), log-scale (values ~3-8), normalisation not stated: kind=log2. These tables list the genes retained by the authors\' filter, not all genes.',
             'Hour from the GSM titles (ZT/CT), replicates 1-4 per hour; epidermis from K14-Cre (epidermis) and Syt10-Cre (SCN-restricted; the Syt10-Cre brain pattern is not verified here) reconstitution of Bmal1 stopFL. No clockless KO arm in this series; WT is Arntl wt with the same Cre alleles. clock_elsewhere for BrainRE says brain (Cre pattern per record).',
             'Light regime: ' + ('12:12 LD' if light == 'LD' else 'one week of constant darkness before collection; times are circadian times (CT)') + '. Feeding not read (ad libitum assumed). Sex per sample record (LD: male, DD: female in the sampled records).']
    finish(n, acc, 'Characterisation of the epidermal ' + ('diurnal' if light == 'LD' else 'circadian') + ' transcriptome of mice with tissue-specific circadian clock activity [' + light + ']', 'Mortimer 2024 (title/accession; DOI not read)', 'log2', 'skin epidermis', X, pd.DataFrame(rows), 'WT', notes,
           fl + [raw(n, f'{acc}_series_matrix.txt.gz')], [geo(acc)] + [ftp(acc, os.path.basename(f)) for f in fl], 'Illumina NextSeq (GPL24247)')
def GSE190032_epidermis(): mortimer('GSE190032', 'LD', 'LD', 'LD')
def GSE190034_epidermis_dd(): mortimer('GSE190034', 'DD', 'DD', 'DD')

# ------------------------------------------------------------------ Welz 2019 (epidermis; clock restored in epidermis only)
def welz(acc, light):
    import tarfile
    n = f'{acc}_epidermis' + ('_dd' if light == 'DD' else ''); tf = raw(n, f'{acc}_RAW.tar'); m, _ = read_series(raw(n, f'{acc}_series_matrix.txt.gz'))
    cols = {}
    with tarfile.open(tf) as t:
        for mem in t.getmembers():
            g = mem.name.split('_')[0]; d = pd.read_csv(io.BytesIO(gzip.decompress(t.extractfile(mem).read())), sep='\t', header=None, index_col=0); cols[g] = d.iloc[:, 0]
    X = pd.DataFrame(cols).T; rows = []
    spec = {'WT': ('WT', 'K14-Cre (WT)', 'yes', 'all'), 'KO': ('KO', 'Bmal1-stopFL (KO)', 'no', 'none'), 'RE': ('EpiRE', 'Bmal1-stopFL / K14-Cre (epidermis reconstituted)', 'yes', 'none')}
    for g in X.index:
        r = m.loc[g]; a = (re.match(r'^\d(WT|KO|RE)\d:', r['Sample_title']) or re.match(r'^DD (WT|KO|RE) ', r['Sample_title'])).group(1); tp, rep = re.search(r'timepoint(\d) rep(\d)', r['Sample_title']).groups(); arm, geno, ch, ce = spec[a]
        z = 4 * (int(tp) - 1)
        rows.append(rec(g, f'{arm}_{rep}', 'interfollicular epidermis', z, f'timepoint{tp}', arm, geno, ch, ce, 'ad libitum', light=light, sex='female', age='8 weeks'))
    X = by_ensembl(X); X = tidy(X, 'counts')
    notes = ['HTSeq counts per Ensembl gene, summed to NCBI symbols via Ensembl cross-references. Four females per genotype at each of six time points (design text).',
             'The record gives timepoint 1-6 only, not the ZT/CT: zt here = 4 x (timepoint - 1) ASSUMING equal 4 h spacing from the first sampling time; the offset of the first time point to lights-on is NOT stated (a constant offset), so zt is a relative hour.',
             'Light: ' + ('12:12 LD' if light == 'LD' else '6-7 days of constant darkness before collection (circadian time, same index assumption)') + '. K14-Cre restores Bmal1 in interfollicular epidermis; the WT arm is K14-Cre with Bmal1 wild-type.']
    finish(n, acc, 'Light can synchronise peripheral clocks autonomously from each other' + (' [darkness experiment (DD)]' if light == 'DD' else ''), 'Welz 2019 Cell (title/accession; DOI not read)', 'counts', 'interfollicular epidermis', X, pd.DataFrame(rows), 'WT', notes,
           [tf, raw(n, f'{acc}_series_matrix.txt.gz')], [geo(acc), ftp(acc, f'{acc}_RAW.tar')], 'Illumina HiSeq 2000 (GPL13112)')
def GSE115104_epidermis(): welz('GSE115104', 'LD')
def GSE114943_epidermis_dd(): welz('GSE114943', 'DD')

# ------------------------------------------------------------------ Kumar 2024 (tibialis anterior; Bmal1 restored in muscle / brain / both)
def GSE195724_tibialis():
    n = 'GSE195724_tibialis'; f = raw(n, 'GSE195724_RNAseq_gene_expression_log2FPKM.txt.gz')
    X = pd.read_csv(f, sep='\t', index_col=0).T
    m, _ = read_series(raw(n, 'GSE195724_series_matrix.txt.gz')); ti = dict(zip(m['Sample_title'], m.index))
    spec = {'WT': ('WT', 'WT', 'yes', 'all'), 'Old': ('WT', 'WT (old)', 'yes', 'all'), 'KO': ('KO', 'Bmal1 stopFL/stopFL, Cre-negative (whole-body KO)', 'no', 'none'),
            'Mu-RE': ('MuscleRE', 'Bmal1 stopFL, Hsa-Cre (muscle reconstituted)', 'yes', 'none'), 'Br-RE': ('BrainRE', 'Bmal1 stopFL, Syt10-Cre (SCN reconstituted)', 'no', 'brain (Syt10-Cre, SCN-restricted)'),
            'RE-RE': ('BrainMuscleRE', 'Bmal1 stopFL, Syt10-Cre and Hsa-Cre (brain + muscle reconstituted)', 'yes', 'brain only')}
    feeds = {'ALF': 'ad libitum', 'TRF': 'time-restricted (window not read)'}; rows = []
    for s in X.index:
        mm = re.match(r'(WT|Old|KO|Mu-RE|Br-RE|RE-RE)_(\d+)w_(ALF|TRF)_(\d+)\.ZT(\d+)$', s); g, age, fd, an, z = mm.groups(); arm0, geno, ch, ce = spec[g]
        arm = f'{arm0}_{age}w_{fd}'; r = m.loc[ti[s]]
        rows.append(rec(ti[s], f'{an}', 'tibialis anterior muscle', int(z), f'ZT{z}', arm, geno, ch, ce, feeds[fd], sex=str(r['ch:Sex']), age=r['ch:age'], diet='chow'))
    X.index = [r['sample'] for r in rows]; X = by_ensembl(X); X = tidy(X, 'log2')
    notes = ['Arms = genotype x age x feeding (ALF ad libitum, TRF time-restricted; "Old" = wild-type 85-116 weeks). Animals per hour: 4 (2 males + 2 females per design text; sex given per sample in the sex column). Eight of 360 samples excluded by the authors (352 here).',
             'Values: log2 FPKM supplied by the authors (offset not stated, minimum ~0?), by Ensembl id, mapped to symbols via NCBI gene_info; 14413 genes only (filtered). Light-dark 12:12 assumed. SCN-restriction of Syt10-Cre not verified. Animal ids in the column names are not unique per hour across arms.']
    finish(n, 'GSE195724', 'Brain-muscle tissue communication prevents muscle aging by maintaining daily physiology', 'Kumar 2024 Science (title/accession match; DOI not read)', 'log2', 'tibialis anterior muscle', X, pd.DataFrame(rows), 'WT_10w_ALF', notes,
           [f, raw(n, 'GSE195724_series_matrix.txt.gz')], [geo('GSE195724'), ftp('GSE195724', 'GSE195724_RNAseq_gene_expression_log2FPKM.txt.gz')], 'Illumina (GPL24247)')

# ------------------------------------------------------------------ liver of SCN-restored Bmal1 mice (central clock)
def GSE196430_liver():
    n = 'GSE196430_liver'; f = raw(n, 'GSE196430_genes_fpkm.txt.gz'); X = pd.read_csv(f, sep='\t', index_col=0).T
    m, _ = read_series(raw(n, 'GSE196430_series_matrix.txt.gz'))
    gk = {}
    for g, t in zip(m.index, m['Sample_title']):
        a, z = re.match(r'(WT|KO|RE) (\d+)-', t).groups(); gk[g] = (a, int(z))
    ck = {}
    for c in X.index:
        a, z, r = re.match(r'(WT|KO|RE)_ZT(\d+)_(\d)', c).groups(); ck[c] = (a, int(z))
    gm = gsm_by_group(ck, gk)
    spec = {'WT': ('WT', 'WT', 'yes', 'all'), 'KO': ('KO', 'Bmal1 stopFL/stopFL (KO)', 'no', 'none'), 'RE': ('SCNRE', 'Bmal1 stopFL, Syt10-Cre (SCN reconstituted)', 'no', 'brain (Syt10-Cre, SCN-restricted)')}
    rows = []
    for c in X.index:
        a, z = ck[c]; arm, geno, ch, ce = spec[a]; rows.append(rec(gm[c], f'{arm}_{c[-1]}', 'liver', z, f'ZT{z}', arm, geno, ch, ce, 'ad libitum', light='LD (assumed)'))
    X.index = [gm[c] for c in X.index]; X = tidy(X, 'tpm')
    notes = ['Liver of mice with Bmal1 restored in the SCN (Syt10-Cre) only; the liver itself has no clock. Three animals per arm and hour (file replicate 0-2 vs title 1-3: GSM assigned within a group by sorted order). Hours ZT0..20 every 4 h.',
             'FPKM (tracking_id); kind=tpm. Light and feeding are not stated in the brief records (LD / ad libitum assumed). Syt10-Cre restriction to SCN as stated by the authors, not verified here.']
    finish(n, 'GSE196430', 'The central clock suffices to drive the majority of circulatory metabolic rhythms', 'accession title only (paper not identified)', 'tpm', 'liver', X, pd.DataFrame(rows), 'WT', notes,
           [f, raw(n, 'GSE196430_series_matrix.txt.gz')], [geo('GSE196430'), ftp('GSE196430', 'GSE196430_genes_fpkm.txt.gz')], 'Illumina (GPL24247)')

# ------------------------------------------------------------------ liver of muscle-specific Bmal1 KO mice
def GSE171432_liver():
    n = 'GSE171432_liver'; f = raw(n, 'GSE171432_genes_fpkm_table.tsv.gz'); X = pd.read_csv(f, sep='\t', index_col=0).T
    m, _ = read_series(raw(n, 'GSE171432_series_matrix.txt.gz'))
    gk = {}
    for g, t, ge in zip(m.index, m['Sample_title'], m['ch:genotype']):
        a, z, r = re.match(r'(WT|KO)_ZT(\d+)_(\d)', t).groups(); gk[g] = (a, int(z))
    ck = {}
    for c in X.index:
        a, z, r = re.match(r'(WT|KO)_ZT(\d+)_(\d)', c).groups(); ck[c] = (a, int(z))
    gm = gsm_by_group(ck, gk); rows = []
    for c in X.index:
        a, z = ck[c]; ko = a == 'KO'
        rows.append(rec(gm[c], f'{"muscleKO" if ko else "WT"}_{c[-1]}', 'liver', z, f'ZT{z}', 'muscleKO' if ko else 'WT', 'muscle-specific Bmal1 KO (mKO)' if ko else 'WT', 'yes', 'all but muscle' if ko else 'all', 'ad libitum', light='LD (assumed)'))
    X.index = [gm[c] for c in X.index]; X = tidy(X, 'tpm')
    notes = ['Liver of WT and muscle-specific Bmal1 KO mice (Dyar 2014 model; the muscle samples are GSE43071), n=3 per hour, ad libitum normal chow (design text), ZT0,4,...,20. Light regime not stated explicitly (LD assumed). FPKM; kind=tpm. GSM assigned within group by sorted order.']
    finish(n, 'GSE171432', 'Liver Circadian RNA-Seq from WT and Bmal1 muscle-specific KO (mKO) mice', 'Dyar/Greco line (accession title only; paper not identified)', 'tpm', 'liver', X, pd.DataFrame(rows), 'WT', notes,
           [f, raw(n, 'GSE171432_series_matrix.txt.gz')], [geo('GSE171432'), ftp('GSE171432', 'GSE171432_genes_fpkm_table.tsv.gz')], 'Illumina (GPL24247)')

if __name__ == '__main__':
    for a in sys.argv[1:]: globals()[a]()
