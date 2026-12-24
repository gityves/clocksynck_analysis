"""Build blind mouse time-series bundles (metabolic / diet / ageing half). Reads downloads with python -I.
Usage: python -I build_metabolic.py [ACC ...]   (no arg: all)
No rhythm statistic is computed; only parsing, symbol mapping and sanity checks."""
import sys, os, json, gzip, hashlib, datetime, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from gsm import read_series

SRC = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/mouse_disease'
OUT = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/outputs_bundles_mouse'
CLOCK = ['ARNTL','CLOCK','NPAS2','PER1','PER2','PER3','CRY1','CRY2','NR1D1','NR1D2','DBP','TEF','CIART','BHLHE41']
META_COLS = ['sample','animal','tissue','zt','time_raw','light','arm','age','diet','feeding','genotype','sex','replicate','batch']

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()

def collapse(df, kind):
    """df: samples x probes with columns already mapped to symbols (dupes allowed)."""
    df = df.loc[:, [c for c in df.columns if isinstance(c, str) and c and c.upper() != 'NAN']]
    df.columns = ['CIART' if c.upper() == 'GM129' and 'CIART' not in [x.upper() for x in df.columns] else c.upper() for c in df.columns]  # Ciart was Gm129 in old annotations
    if not df.columns.is_unique:
        if kind == 'log2':
            mu = df.mean(axis=0)
            order = np.argsort(-mu.values, kind='stable')
            seen = set(); sel = []
            for i in order:
                c = df.columns[i]
                if c not in seen: seen.add(c); sel.append(i)
            df = df.iloc[:, sorted(sel)]
        else:
            df = df.T.groupby(level=0).sum().T
    return df

def finish(name, acc, title, paper, kind, tissue, expr, meta, control, disease, rescue, notes, files, urls):
    meta = meta.copy()
    for c in META_COLS:
        if c not in meta.columns: meta[c] = ''
    meta = meta[META_COLS]
    assert list(meta['sample']) == list(expr.index), 'sample order mismatch'
    assert expr.index.is_unique and expr.columns.is_unique
    out = f'{OUT}/{name}'; os.makedirs(out, exist_ok=True)
    expr = expr.astype('float32'); expr.index = expr.index.astype(str)
    expr.to_parquet(f'{out}/expr.parquet'); meta.to_csv(f'{out}/meta.csv', index=False)
    miss = [g for g in CLOCK if g not in expr.columns]
    q = np.nanquantile(expr.values[:, ::max(1, expr.shape[1] // 3000)], [0, .01, .25, .5, .75, .99, 1])
    tab = pd.crosstab(meta['arm'], meta['zt'].astype(float))
    arms = {a: {'n_samples': int((meta.arm == a).sum()), 'n_clock_times': int(meta.loc[meta.arm == a, 'zt'].astype(float).nunique())} for a in meta.arm.unique()}
    b = dict(name=name, acc=acc, title=title, paper=paper, kind=kind, tissue=tissue, n_samples=len(meta), n_genes=expr.shape[1],
             arms=arms, control_arm=control, disease_arms=disease, rescue_arms=rescue, clock_genes_missing=miss, value_quantiles_0_1_25_50_75_99_100=[float(x) for x in q], notes=notes)
    json.dump(b, open(f'{out}/bundle.json', 'w'), indent=1)
    with open(f'{out}/PROVENANCE.md', 'w') as f:
        f.write(f'# {name} ({acc})\nDownloaded {datetime.date.today()}; untrusted data, parsed only.\n\n')
        for u in urls: f.write(f'- URL: {u}\n')
        f.write('\n| file | size bytes | sha256 |\n|---|---|---|\n')
        for p in files: f.write(f'| {os.path.basename(p)} | {os.path.getsize(p)} | {sha(p)} |\n')
    print(f'=== {name}: {expr.shape}  missing clock genes: {miss}\nquantiles {np.round(q, 3)}\n{tab.to_string()}\n')

def platform(gpl):
    p = f'{SRC}/platforms/{gpl}.txt'; rows = []; on = False
    with open(p, errors='replace') as f:
        for l in f:
            if l.startswith('!platform_table_begin'): on = True; hdr = next(f).rstrip('\n').split('\t'); continue
            if l.startswith('!platform_table_end'): break
            if on: rows.append(l.rstrip('\n').split('\t'))
    return pd.DataFrame(rows, columns=hdr[:len(rows[0])] if rows else hdr).set_index('ID')

def symmap(gpl):
    d = platform(gpl)
    if gpl == 'GPL6246':
        def f(s):
            for e in str(s).split(' /// '):
                p = e.split(' // ')
                if len(p) > 1 and p[1] not in ('---', ''): return p[1]
            return None
        return d['gene_assignment'].map(f)
    if gpl == 'GPL18802': return d['GeneSymbol']
    if gpl == 'GPL11180': return d['Gene Symbol'].map(lambda s: str(s).split(' /// ')[0].strip() or None)
    if gpl == 'GPL21163':
        d = d[d['CONTROL_TYPE'].astype(str).str.upper() == 'FALSE']; return d['GENE_SYMBOL'].replace('', None)

def array_expr(acc, gpl, tab, log_if_linear=True):
    sm = symmap(gpl); tab = tab.copy(); tab.index = tab.index.astype(str); sm.index = sm.index.astype(str)
    t = tab.loc[tab.index.intersection(sm.index)]
    t = t.assign(_s=sm.reindex(t.index).values).dropna(subset=['_s'])
    sym = t.pop('_s').astype(str)
    X = t.T.copy(); X.columns = sym.values
    return X

def zt_num(s): return float(re.search(r'(\d+(?:\.\d+)?)', str(s)).group(1))

def gse(acc): return f'{SRC}/{acc}/{acc}_series_matrix.txt.gz'
def geo(acc): return f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}'
def ftp(acc, f, sub='suppl'): return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{sub}/{f}'

def maybe_log(X, notes):
    mx = np.nanmax(X.values)
    if mx > 100 or np.nanmin(X.values) >= 0 and np.nanquantile(X.values, .5) > 50:
        notes.append(f'Series values were on a linear scale (max {mx:.0f}); log2(x) applied by us (nonpositive values floored at the smallest positive value).')
        v = X.values.astype(float); pos = v[v > 0].min(); X = np.log2(np.maximum(X, pos))
    return X

# ---------------------------------------------------------------- builders
def b_GSE190939():
    acc = 'GSE190939'; f = f'{SRC}/{acc}/{acc}_RawCounts_matrix.xlsx'
    xl = pd.ExcelFile(f); frames = []; rows = []
    for sh in xl.sheet_names:
        d = xl.parse(sh, header=4, index_col=0)
        d = d.loc[d.index.notna()]; d.index = [str(i).split('_', 1)[1] if '_' in str(i) else str(i) for i in d.index]
        d = d.T; d.index = ['Liv_' + sh.rsplit('_', 1)[1] + '_' + str(i) for i in d.index]; frames.append(d)
    X = pd.concat(frames, axis=0)
    m, _ = read_series(gse(acc))
    title = dict(zip(m['Sample_title'], m.index))
    assert set(X.index) == set(title), (len(set(X.index) ^ set(title)))
    rec = []
    for s in X.index:
        mm = re.match(r'Liv_(\d+)mo_(.+)_(\d+)([AB])$', s); age, feed, hr, rep = mm.groups()
        hr = int(hr); g = title[s]
        rec.append(dict(sample=g, tissue='liver', zt=hr % 24, time_raw=f'{hr:02d}h', light='LD', arm=f'{feed}_{age}mo', age=f'{age} months', diet='chow-equivalent purified pellets',
                        feeding=feed, genotype='WT', sex='male', replicate=rep, batch=f'day{hr // 24 + 1}'))
    meta = pd.DataFrame(rec); X.index = [title[s] for s in X.index]
    X = collapse(X, 'counts')
    ok = meta['sample'].tolist(); X = X.loc[ok]
    arms = sorted(meta.arm.unique())
    notes = ['Time labels 00..44 (every 4 h over 2 days) read from sample titles; zt = hour mod 24 ASSUMING hour 0 = lights on (ZT0), not verified on the page. Batch column = first or second day.',
             'Replicates A/B are two biological replicates (pooling not stated). Counts from the supplementary xlsx (one sheet per arm), sheets concatenated; symbols from the "ENSMUSG..._Symbol" row ids, summed when duplicated.',
             'Arms = feeding schedule x age: AL, CR-night-2h, CR-night-12h, CR-day-2h, CR-day-12h, CR-spread (all CR = 70% of ad lib). Rescue arms listed are the night-fed CR groups at 19 months (paper reports they ameliorate ageing changes); day-fed CR and spread are modifiers, not rescue.']
    finish('GSE190939_liver', acc, 'Circadian alignment of early onset caloric restriction promotes longevity in male C57BL/6J mice', 'Acosta-Rodriguez 2022 Science, doi:10.1126/science.abk0297 (PMID 35511946)', 'counts', 'liver', X, meta,
           'AL_6mo', ['AL_19mo'], ['CR-night-2h_19mo', 'CR-night-12h_19mo'], notes + ['Other arms present: CR-* at 6 months and CR-day-*/CR-spread at 19 months.'],
           [f, f'{SRC}/{acc}/{acc}_RPKM_matrix.xlsx', gse(acc)], [ftp(acc, 'GSE190939_RawCounts_matrix.xlsx'), ftp(acc, 'GSE190939_RPKM_matrix.xlsx'), ftp(acc, 'GSE190939_series_matrix.txt.gz', 'matrix')])

def b_GSE217853():
    acc = 'GSE217853'; fs = [f'{SRC}/{acc}/{acc}_Ctrl-fpkm.txt.gz', f'{SRC}/{acc}/{acc}_DM-fpkm.txt.gz']
    m, _ = read_series(gse(acc)); parts = []
    for f in fs:
        d = pd.read_csv(f, sep='\t', index_col=0); parts.append(d.T)
    X = pd.concat(parts)
    rec = []; keep = []
    for g, r in m.iterrows():
        grp = r['ch:group']; z = zt_num(r['ch:zeitgeber time_(zt)']); rep = re.search(r'rep(\d+)', r['Sample_title']).group(1)
        key = ('Ctrl' if grp == 'Control' else 'DM') + f'_ZT{int(z)}_{rep}'
        assert key in X.index, key
        keep.append(key)
        rec.append(dict(sample=g, tissue='kidney cortex', zt=z, time_raw=r['ch:zeitgeber time_(zt)'], light='LD', arm='control' if grp == 'Control' else 'db/db', genotype=r['ch:strain'], sex='male', replicate=rep))
    X = X.loc[keep]; X.index = m.index; meta = pd.DataFrame(rec)
    X = collapse(X, 'fpkm')
    finish('GSE217853_kidney', acc, 'Circadian reprogramming of lipid metabolism in early diabetic nephropathy', 'GEO series GSE217853 (first author and DOI not read)', 'fpkm', 'kidney (renal cortex)', X, meta, 'control', ['db/db'], [],
           ['db/db (C57BLKS/J) vs m/m control, 6 ZT x 3 replicates; light regimen assumed LD12:12 (ZT given). Pooling of mice not stated. FPKM as deposited (gene symbols as row ids).'],
           fs + [gse(acc)], [ftp(acc, os.path.basename(f)) for f in fs])

def b_GSE233440():
    acc = 'GSE233440'; f = f'{SRC}/{acc}/{acc}_Merged_raw_counts.txt.gz'
    d = pd.read_csv(f, sep='\t', index_col=0).T
    m, _ = read_series(gse(acc)); rec = []; keep = []
    for g, r in m.iterrows():
        col = r['Sample_title'].split('_', 1)[1]; assert col in d.index, col
        keep.append(col); akita = 'Akita' in r['ch:genotype']
        assert col[0] == ('D' if akita else 'C'), (col, r['ch:genotype'])
        assert zt_num(r['ch:time']) == int(re.match(r'[CD](\d+)-', col).group(1))
        rec.append(dict(sample=g, tissue='retina', zt=zt_num(r['ch:time']), time_raw=r['ch:time'], light='LD', arm='Akita' if akita else 'control', genotype=r['ch:genotype'], replicate=col.split('-')[1]))
    X = d.loc[keep]; X.index = m.index; X = collapse(X, 'counts')
    finish('GSE233440_retina', acc, 'Mapping the daily rhythmic transcriptome in the diabetic retina', 'GEO series GSE233440 (first author and DOI not read)', 'counts', 'retina', X, pd.DataFrame(rec), 'control', ['Akita'], [],
           ['Ins2Akita (type 1 diabetes model) vs C57BL/6; 6 ZT, ~5 samples per time (sample index after the dash is a mouse number, not a pool statement). Sex and age not on the series records. Raw counts merged file; sample matched by title suffix and checked against the genotype and time fields.'],
           [f, gse(acc)], [ftp(acc, os.path.basename(f))])

def arr_bundle(acc, gpl, name, tissue, rowfun, control, disease, rescue, notes, title, paper, tissue_filter=None):
    m, tab = read_series(gse(acc)); X = array_expr(acc, gpl, tab); notes = list(notes)
    rec = [rowfun(g, r) for g, r in m.iterrows()]
    meta = pd.DataFrame(rec)
    if tissue_filter is not None:
        sel = meta['tissue'] == tissue_filter; meta = meta[sel].reset_index(drop=True)
        X = X.loc[meta['sample']]
    X = X.loc[meta['sample']]
    X = maybe_log(X, notes)
    X = collapse(X, 'log2')
    notes.append(f'Probes mapped to symbols with the platform table {gpl}; multiple probes per symbol: highest mean kept.')
    finish(name, acc, title, paper, 'log2', tissue, X, meta, control, disease, rescue, notes,
           [gse(acc), f'{SRC}/platforms/{gpl}.txt'], [ftp(acc, f'{acc}_series_matrix.txt.gz', 'matrix'), f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=full'])

def b_GSE52333():
    arr = lambda g, r: dict(sample=g, tissue='liver', zt=zt_num(r['ch:harvest timepoint']), time_raw=r['ch:harvest timepoint'], light='LD', arm='HFD' if 'high' in r['ch:diet'] else 'chow', age=r['ch:age (at sacrifice)'], diet=r['ch:diet'], genotype='WT', sex='', replicate=re.search(r'#(\d)', r['Sample_description']).group(1))
    arr_bundle('GSE52333', 'GPL6246', 'GSE52333_liver', 'liver', arr, 'chow', ['HFD'], [], ['Mice 16 weeks old at sacrifice, HFD duration and light regimen not read from the record; 3 arrays per time and diet (pooling not stated). Sex not on record (male in the paper, unverified). Affymetrix MoGene 1.0 ST, PLIER.'], 'High-fat diet reprograms the hepatic circadian transcriptome', 'Eckel-Mahan 2013 Cell (accession matches; DOI not read)')

def b_GSE249343():
    def f(g, r):
        gen = 'KO' if 'KO' in r['ch:genotype'] else 'WT'
        return dict(sample=g, tissue='liver', zt=zt_num(r['ch:time']), time_raw=r['ch:time'], light='LD', arm=f'{gen}_{r["ch:diet"]}', diet=r['ch:diet'], genotype=r['ch:genotype'], batch=r['ch:washbatch'], replicate=re.search(r'Rep(\d)', r['Sample_title']).group(1))
    arr_bundle('GSE249343', 'GPL21163', 'GSE249343_liver', 'liver', f, 'WT_LFD', ['WT_HFD'], [], ['Hepatocyte-specific p110alpha KO (KO) vs WT under low-fat (LFD) or high-fat (HFD) diet; KO_LFD and KO_HFD are genotype modifiers, not rescues. Agilent array, log2 as deposited. Sex, age, HFD duration not read.'],
               'Effect of high fat diet on circadian liver gene expression in wild-type mice and in mice lacking p110alpha in hepatocytes', 'GEO series GSE249343 (first author and DOI not read)')

def b_GSE75523():
    def f(g, r):
        wk = r['ch:age (weeks)']; return dict(sample=g, tissue='hindlimb muscle', zt=zt_num(r['ch:zt']), time_raw=r['ch:zt'], light='LD', arm='young' if wk == '8' else 'old', age=f'{wk} weeks', genotype='WT', replicate=r['ch:repeat'], sex='')
    arr_bundle('GSE75523', 'GPL18802', 'GSE75523_muscle', 'skeletal muscle (hindlimb)', f, 'young', ['old'], [], ['Ageing contrast (8 vs 80 weeks), 8 ZT x 2 repeats per age. Brainarray custom CDF RMA values as deposited (log2). Sex not on record.'], 'Circadian mRNA expression in skeletal muscle of young and aged mice', 'GEO series GSE75523 (first author and DOI not read)')

def b_GSE93903():
    def f(g, r):
        s = r['Sample_source_name_ch1']; _, arm, z, rep = s.split('_')
        return dict(sample=g, tissue='liver', zt=zt_num(r['ch:zt']), time_raw='ZT' + r['ch:zt'], light='LD', arm=arm, age=r['ch:age'], diet=r['ch:diet'], sex=r['ch:gender'].lower(), genotype='WT', replicate=rep)
    arr_bundle('GSE93903', 'GPL11180', 'GSE93903_liver', 'liver', f, 'YND', ['OND'], ['OCR'], ['Arms: YND young normal diet, OND old normal diet, YCR young calorie restricted, OCR old calorie restricted; rescue = OCR (ageing + CR). Both sexes mixed within arms, sex column filled (check balance before use). Ages vary by sample (weeks in age column). RMA log2 as deposited.'],
               'Impact of aging/caloric restriction on circadian gene expression (liver)', 'Sato 2017 Cell Metab (accession matches title; DOI not read)')

def b_GSE87425():
    for tis, nm in [('LIVER', 'liver'), ('INTESTINE (IEC)', 'intestinal epithelium')]:
        def f(g, r, tis=tis):
            t = r['ch:tissue']; return dict(sample=g, tissue='liver' if t == 'LIVER' else 'intestinal epithelium', zt=zt_num(r['ch:zt']), time_raw='ZT' + r['ch:zt'], light='LD', arm='KD' if 'Keto' in r['ch:diet'] else 'chow', diet=r['ch:diet'], genotype='WT', sex='', replicate=re.search(r'\b(C+K?\d+)\b', r['Sample_title']).group(1) if re.search(r'\b(C+K?\d+)\b', r['Sample_title']) else '')
        arr_bundle('GSE87425', 'GPL6246', f'GSE87425_{"liver" if tis == "LIVER" else "intestine"}', nm, f, 'chow', ['KD'], [], ['Ketogenic diet (KD) vs normal chow, 6 ZT, 3 per time and diet. Replicate column = animal code from title (not verified to be shared between organs). Affymetrix MoGene 1.0 ST; sex, age, diet duration not read.'],
                   'Distinct signature in liver and gut clock revealed by a ketogenic diet', 'GEO series GSE87425 (Tognini 2017 PNAS per memory, unverified)', tissue_filter='liver' if tis == 'LIVER' else 'intestinal epithelium')


def read_gsm_brief(path):
    """Parse a GEO 'targ=gsm&form=text&view=brief' dump into a DataFrame (one row per sample)."""
    rows = []; cur = None
    for l in open(path, errors='replace'):
        l = l.rstrip('\n')
        if l.startswith('^SAMPLE'): cur = {'gsm': l.split('=')[1].strip()}; rows.append(cur)
        elif cur is not None and l.startswith('!Sample_') and ' = ' in l:
            k, v = l[1:].split(' = ', 1)
            if k == 'Sample_characteristics_ch1' and ': ' in v: k, v = 'ch:' + v.split(': ', 1)[0], v.split(': ', 1)[1]
            if k in cur: k += '#2'
            cur[k] = v
    return pd.DataFrame(rows).set_index('gsm')

def b_GSE102072():
    acc = 'GSE102072'; f = f'{SRC}/{acc}/GSE102072_FPKM_GRCm38_symbol.csv.gz'; fb = f'{SRC}/{acc}/gsm_brief.txt'
    d = pd.read_csv(f, index_col=0).T; m = read_gsm_brief(fb)
    gmap = {'WT': 'WT', 'Bmal1-liverKO': 'Bmal1', 'Cry1Cry2 double KO': 'CDKO', 'Rev-erb[alpha]/[beta]-liverdoubleKO': 'RevErb'}
    gname = {'WT': 'WT', 'Bmal1': 'Bmal1_LKO', 'CDKO': 'Cry1Cry2_DKO', 'RevErb': 'RevErb_LDKO'}
    rec = []; keep = []
    for g, r in m.iterrows():
        gk = gmap[r['ch:genotype']]; fg = r['ch:feeding group']; zt = int(zt_num(r['ch:time'])); rep = re.search(r'rep\s?(\d)', r['Sample_title']).group(1)
        col = f'{gk}_{fg}_ZT{zt:02d}_{rep}'; assert col in d.index, col; assert ('TRF' in r['Sample_title']) == (fg == 'FT')
        keep.append(col)
        rec.append(dict(sample=g, tissue='liver', zt=zt % 24, time_raw=r['ch:time'], light='LD', arm=f'{gname[gk]}_{"TRF" if fg == "FT" else "AL"}', age=r['ch:age'], diet='HFD (12 weeks)', feeding='time-restricted' if fg == 'FT' else 'ad libitum', genotype=r['ch:genotype'], replicate=rep))
    assert len(set(keep)) == len(keep) == d.shape[0], (len(keep), d.shape)
    X = d.loc[keep]; X.index = m.index; X = collapse(X, 'fpkm')
    finish('GSE102072_liver', acc, 'Hepatic transcriptome by NGS of WT and clock mutant mice fed a HFD ad libitum or time-restricted feeding', 'Chaix 2019 Cell Metab (PMID 30174302; DOI not read)', 'fpkm', 'liver', X, pd.DataFrame(rec),
           'WT_AL', ['WT_AL'], ['WT_TRF'],
           ['ALL arms are on high-fat diet for 12 weeks (24 weeks old); there is NO chow / healthy arm. WT_AL = HFD ad libitum (obese reference), WT_TRF = HFD time-restricted feeding (the intervention that prevents obesity in WT = rescue). Clock mutants (liver Bmal1 KO, liver Rev-erb alpha/beta double KO, whole-body Cry1/Cry2 DKO) with AL or TRF are modifier arms; the paper reports TRF prevents obesity in these mutants too.',
            'Hour from GEO sample records (title and characteristics "time: ZTn"); ZT24 stored as zt 0 (time_raw keeps ZT24). WT: 6 times x 2 reps (WT_TRF is missing ZT12 rep 1); Bmal1 LKO 6 times x 1; Cry1Cry2 DKO and Rev-erb LDKO 8 times (3-h spacing) x 1. Sex not on record. TRF window not read from the series page. Series matrix is not served by GEO FTP for this series; samples/metadata taken from the GEO text dump gsm_brief.txt, FPKM from the supplementary csv.'],
           [f, fb, f'{SRC}/{acc}/family_brief.txt'], [ftp(acc, 'GSE102072_FPKM_GRCm38_symbol.csv.gz'), 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102072&targ=gsm&form=text&view=brief'])

def b_GSE252364():
    acc = 'GSE252364'; m, _ = read_series(gse(acc)); rows = {}
    for g, r in m.iterrows():
        mm = re.match(r'(liver|suprachiasmatic nucleus|SCN)?.*?,\s*(control|MCD),\s*(\d+),\s*replicate\s*(\d)', r['Sample_title'])
        assert mm, r['Sample_title']
        rows[(r['ch:tissue'], 'CTL' if r['ch:treatment'] == 'control' else 'MCD', int(r['ch:circadian time']), int(mm.group(4)))] = (g, r)
    for tis, fn, nm in [('liver', 'liver', 'GSE252364_liver'), ('suprachiasmatic nucleus', 'SCN', 'GSE252364_scn')]:
        f = f'{SRC}/{acc}/GSE252364_{fn}_gene_counts.csv.gz'
        raw = pd.read_csv(f, index_col=0, header=None, skiprows=1)
        hdr = pd.read_csv(f, nrows=0).columns[1:]
        raw.columns = list(hdr); raw.index = [str(i).split('|')[-1] for i in raw.index]
        pos = {}; cols = []; rec = []
        for i, c in enumerate(hdr):
            ct, trt, _ = c.split(); ct = int(ct[2:]); k = (ct, trt); pos[k] = pos.get(k, 0) + 1
            g, r = rows[(tis, trt, ct, pos[k])]
            sex_col = 'F' if c.split()[2].startswith('F') else 'M'
            assert r['ch:Sex'] == {'M': 'male', 'F': 'female'}[sex_col], (c, r['ch:Sex'])
            rec.append(dict(sample=g, tissue=tis, zt=ct % 24, time_raw=f'CT{ct}', light='DD', arm='control' if trt == 'CTL' else 'MCD', diet='control' if trt == 'CTL' else 'methionine/choline-deficient (11 days)', genotype='C57BL/6', sex=r['ch:Sex'], replicate=str(pos[k])))
        X = raw.T; X.index = [r['sample'] for r in rec]; X = collapse(X, 'counts')
        finish(nm, acc, 'Effect of methionine/choline deficient diet on liver and SCN circadian transcriptome', 'GEO series GSE252364 (first author and DOI not read)', 'counts', tis, X, pd.DataFrame(rec), 'control', ['MCD'], [],
               ['MCD (NASH model) vs control diet for 11 days, ad libitum fed, 6 CT x 3 replicates (2 male, 1 female). Hour given as circadian time (CT) on the records; "zt" column = CT (same numeric hour, light assumed DD, origin not verified). Pairing of the count columns to GEO samples by (tissue, arm, CT, replicate index 1-3 = order within group); the count file labels duplicated for CT8 control (M1 twice), read by position and checked against sex (M,M,F). Liver and SCN of the same mouse (animal ids not given). Gene counts file as deposited (ENSEMBL|symbol ids), duplicates summed.'],
               [f, gse(acc)], [ftp(acc, f'GSE252364_{fn}_gene_counts.csv.gz')])

def b_GSE217492():
    acc = 'GSE217492'; f = f'{SRC}/{acc}/GSE217492_raw_counts_data_with_names.xlsx'
    d = pd.read_excel(f); d.columns = [str(c).strip() for c in d.columns]
    m, _ = read_series(gse(acc)); d = d.drop(columns=['gene_id']).set_index('gene_name').T
    rec = []; keep = []
    for g, r in m.iterrows():
        t = r['Sample_title'].strip(); assert t in d.index, t
        mm = re.match(r'(chow|cdHFD)_(male|female)_ZT(\d+)_(?:r)?ep_(\d)', t); diet, sex, zt, rep = mm.groups()
        keep.append(t); rec.append(dict(sample=g, tissue='liver', zt=int(zt), time_raw=f'ZT{zt}', light='LD', arm=diet, diet='chow' if diet == 'chow' else 'choline-free methionine-low HFD (2 weeks)', genotype='WT', sex=sex, replicate=rep))
    X = d.loc[keep]; X.index = m.index; X = collapse(X, 'counts')
    finish('GSE217492_liver', acc, 'Non-alcoholic steatohepatitis disrupts diurnal liver transcriptome rhythms in mice', 'GEO series GSE217492 (first author and DOI not read)', 'counts', 'liver', X, pd.DataFrame(rec), 'chow', ['cdHFD'], [],
           ['Choline-free, methionine-low HFD (cdHFD, NASH model) vs chow, 2 weeks; 4 times (ZT2, 8, 14, 20; 6-h spacing) x 4 replicates (2 male + 2 female per time, sexes pooled in the arm, sex column kept). One title in the cdHFD ZT14 group reads "male rep 3" (expected female rep 3): sex taken from the title as deposited, possible label typo. Two titles contain typos ("ZT14_ep_1") that were handled. Light regimen assumed LD; counts as deposited in xlsx (named genes, duplicates summed). Only 4 clock times per arm.'],
           [f, gse(acc)], [ftp(acc, os.path.basename(f))])

def b_GSE84580():
    for tis, nm, src in [('skeletal muscle stem cells', 'GSE84580_muscle_stem', 'muscle stem cells'), ('epidermal stem cells', 'GSE84580_epidermal_stem', 'epidermal stem cells')]:
        def f(g, r, tis=tis):
            t = r['Sample_title']; mm = re.match(r'(?:satellite cells|epidermal stem cells)\s+(.*?)\s+T(\d+),\s*(?:biological )?replicate\s*(\d+)', t); assert mm, t
            lab, zt, rep = mm.groups(); arm = lab.replace(' animal', '').replace('calorie restriction diet', 'CR').replace('control diet', 'ND').replace('high fat diet', 'HFD').replace(' ', '_')
            age = 'aged' if 'aged' in lab else 'young' if 'young' in lab else 'adult' if 'adult' in lab else ''
            return dict(sample=g, tissue=tis if r['Sample_source_name_ch1'] == src else 'x', zt=int(zt), time_raw=f'T{zt}', light='', arm=arm, age=age, diet=arm.split('_')[-1] if arm.split('_')[-1] in ('CR', 'ND', 'HFD') else '', genotype='WT' if tis.startswith('skel') else 'Per1-Venus BAC transgenic', replicate=rep)
        arr_bundle('GSE84580', 'GPL11180', nm, tis, f, '', [], [], ['Series is the superseries of GSE84521 (epidermal stem cells) and GSE84522 (satellite cells). Arms are the literal title text with "animal" dropped, diet abbreviated: ND normal diet, CR calorie restriction, HFD high fat diet; age words (young / adult / aged) only when in the title. Two labelings of normal diet exist in the titles (e.g. "ND_control" vs "adult_ND") and the title alone does not say which control belongs to HFD vs ageing/CR comparison; they are kept as separate arms (Solanas 2017: HFD vs ND at 15 weeks; adult vs aged and aged+CR). T0..T20 read as hours from the title (Zeitgeber assumed, not verified); light regimen and age in weeks not parsed (GEO characteristic fields are shifted between samples). Sex not parsed. Probe-to-gene via GPL11180; RMA log2 as deposited. Control/disease/rescue arms left to the user.'],
                   'Adult stem cells undergo circadian reprogramming during ageing (' + tis + ')', 'Solanas 2017 Cell (accession matches title; DOI not read)', tissue_filter=tis)

ALL = dict(GSE84580=b_GSE84580, GSE252364=b_GSE252364, GSE217492=b_GSE217492, GSE102072=b_GSE102072, GSE190939=b_GSE190939, GSE217853=b_GSE217853, GSE233440=b_GSE233440, GSE52333=b_GSE52333, GSE249343=b_GSE249343, GSE75523=b_GSE75523, GSE93903=b_GSE93903, GSE87425=b_GSE87425)
if __name__ == '__main__':
    for a in (sys.argv[1:] or ALL): ALL[a]()
