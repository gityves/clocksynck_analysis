"""Build blind human timed-disease bundles from GEO downloads (parse only, no rhythm computation).
Run: python -I build_human_timed.py   (paths are constants below)"""
import gzip, csv, json, re, sys, hashlib, datetime, os
import numpy as np, pandas as pd

D = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/human_timed_disease'
ADI = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/adipose_timed/GSE104674'
OUT = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/outputs_bundles_timed'
GENEPOS = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference/gene_positions_gencode46.tsv'
CLOCK = {'ARNTL': ['ARNTL', 'BMAL1'], 'CLOCK': ['CLOCK'], 'NPAS2': ['NPAS2'], 'PER1': ['PER1'], 'PER2': ['PER2'],
         'PER3': ['PER3'], 'CRY1': ['CRY1'], 'CRY2': ['CRY2'], 'NR1D1': ['NR1D1'], 'NR1D2': ['NR1D2'], 'DBP': ['DBP'],
         'TEF': ['TEF'], 'CIART': ['CIART', 'CHRONO', 'C1ORF51'], 'BHLHE41': ['BHLHE41', 'DEC2']}
META_COLS = ['sample', 'person', 'tissue', 'hour', 'time_raw', 'arm', 'condition', 'treatment', 'age', 'sex', 'replicate', 'batch']


def parse_matrix(f):
    rows = []
    for l in gzip.open(f, 'rt'):
        if l.startswith('!Sample_'):
            rows.append(next(csv.reader([l], delimiter='\t')))
    ns = len(rows[0]) - 1
    recs = [dict() for _ in range(ns)]
    for r in rows:
        k = r[0][8:]
        for i in range(ns):
            v = r[i + 1] if i + 1 < len(r) else ''
            if k == 'characteristics_ch1' and ': ' in v:
                a, b = v.split(': ', 1)
                recs[i][a.strip()] = b
            else:
                recs[i].setdefault(k, v)
    return recs


def ens2sym():
    m = pd.read_csv(GENEPOS, sep='\t', header=None, usecols=[0, 1])
    m[0] = m[0].str.replace(r'\..*', '', regex=True)
    return dict(zip(m[0], m[1].str.upper()))


def collapse(df, how='sum'):
    """df: genes x samples numeric, index = upper-case symbols (duplicates allowed)."""
    df = df[df.index.notna() & (df.index != '')]
    if how == 'sum':
        return df.groupby(level=0).sum()
    mu = df.mean(axis=1)
    keep = mu.groupby(level=0).idxmax()  # positional trick below
    df = df.assign(_mu=mu.values)
    df = df.sort_values('_mu', ascending=False)
    df = df[~df.index.duplicated(keep='first')].drop(columns='_mu')
    return df


def finish(name, expr_gs, meta, info):
    """expr_gs: genes x samples; meta indexed by sample."""
    meta = meta.copy()
    meta.index = meta.index.astype(str)
    expr_gs.columns = expr_gs.columns.astype(str)
    assert expr_gs.columns.is_unique, 'dup samples'
    assert expr_gs.index.is_unique
    assert set(expr_gs.columns) == set(meta.index), (set(expr_gs.columns) ^ set(meta.index))
    meta = meta.loc[expr_gs.columns]
    meta = meta.reset_index().rename(columns={'index': 'sample'}) if 'sample' not in meta.columns else meta.reset_index(drop=True)
    for c in META_COLS:
        if c not in meta.columns:
            meta[c] = ''
    meta = meta[META_COLS]
    X = expr_gs.T.astype('float64')
    X.index = X.index.astype(str)
    o = f'{OUT}/{name}'
    os.makedirs(o, exist_ok=True)
    X.to_parquet(f'{o}/expr.parquet')
    meta.to_csv(f'{o}/meta.csv', index=False)
    q = np.quantile(X.values[np.isfinite(X.values)], [0, .25, .5, .75, .99, 1])
    present, missing = {}, []
    for g, al in CLOCK.items():
        hit = [a for a in al if a in X.columns]
        (present.__setitem__(g, hit[0]) if hit else missing.append(g))
    tab = pd.crosstab(meta['arm'], meta['hour'])
    print(f'=== {name}: samples {X.shape[0]} genes {X.shape[1]}; quantiles(0,25,50,75,99,100)={np.round(q,3).tolist()}')
    print('clock genes missing:', missing)
    print(tab.to_string())
    arms = {}
    for a, g in meta.groupby('arm'):
        arms[a] = {'n_samples': int(len(g)), 'n_persons': int(g['person'].nunique()),
                   'clock_times': sorted({float(h) for h in g['hour']}), 'n_clock_times': int(g['hour'].nunique())}
    b = {'name': name, 'quantiles_0_25_50_75_99_100': [float(x) for x in q], 'arms': arms,
         'clock_genes_missing': missing, 'clock_genes_alias_used': {k: v for k, v in present.items() if k != v},
         'n_samples': int(X.shape[0]), 'n_genes': int(X.shape[1])}
    b.update(info)
    json.dump(b, open(f'{o}/bundle.json', 'w'), indent=1)
    prov = [f'# {name} ({info["acc"]})', '', f'Built {datetime.date.today()} by build_human_timed.py (parse only).', '']
    for fpath, url in info['files']:
        h = hashlib.sha256(open(fpath, 'rb').read()).hexdigest()
        prov.append(f'- {url}\n  - local: {fpath}\n  - sha256 {h}, {os.path.getsize(fpath)} bytes')
    open(f'{o}/PROVENANCE.md', 'w').write('\n'.join(prov) + '\n')


def readtab(f, **kw):
    return pd.read_csv(f, sep=kw.pop('sep', '\t'), **kw)


def ftp(acc, kind, fn):
    return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{kind}/{fn}'


# ---------------------------------------------------------------- 1. HCV chimeric mice (human genes)
def hcv():
    acc = 'GSE200811'
    mf = f'{D}/{acc}/{acc}_series_matrix.txt.gz'
    cf = f'{D}/{acc}/{acc}_gene_counts_matrix.tsv.gz'
    recs = parse_matrix(mf)
    df = readtab(cf, index_col=0)
    byid = {c.split('_')[0]: c for c in df.columns}
    rows = []
    for r in recs:
        sid = r['title']
        col = byid[sid]
        zt = r['zeitgeber time']
        raw = col.split('_')[1]  # CTR / HCV in the column name: must agree with GEO treatment
        trt = r['treatment']
        assert (raw == 'HCV') == (trt == 'HCV-infected'), (col, trt)
        assert col.endswith('_' + zt.replace('ZT', 'ZT')), (col, zt)
        arm = 'HCV' if trt == 'HCV-infected' else 'uninfected'
        rows.append(dict(sample=col, person=sid, tissue='liver (human hepatocytes in uPA/SCID chimeric mouse)',
                         hour=float(zt[2:]), time_raw=zt, arm=arm, condition=trt, treatment=trt, replicate='',
                         batch=r['geo_accession']))
    meta = pd.DataFrame(rows).set_index('sample')
    df = df[meta.index]
    df.index = df.index.str.upper()
    print('human table rows', df.shape, 'any lowercase-mouse-looking? n symbols', df.index.nunique())
    df = collapse(df)
    finish('hcv_chimeric_liver_gse200811', df, meta, dict(
        acc='GSE200812 (superseries; RNA-seq II = GSE200811)', title='The human liver circadian transcriptome and its carcinogenic perturbation by hepatitis C virus infection (RNA-Seq II)',
        paper='Mukherji (et al.) 2022 (first author not verified on page); atlas of the human liver diurnal transcriptome and its perturbation by HCV; DOI not seen',
        kind='counts', tissue='liver, human hepatocytes in humanised uPA/SCID mouse', hour_kind='ZT',
        control_arm='uninfected', disease_arms=['HCV'], rescue_arms=[],
        notes='GSE200811 count table is human-only (GENCODE v35, 59,654 rows; reads aligned to a combined human+mouse genome, only human genes deposited, no mouse prefix). 36 samples, 6 ZT x 3 mice per arm, one sample per mouse (person = sample id = mouse). Hour = ZT from GEO characteristics (checked against column names). ZT0 = lights on in the mouse facility (not verified). Human-only data of the mouse-human chimeras: mouse stromal contamination not removed. GSE200809 (6 patient biopsies HCV vs DAA-cured, untimed) and GSE200810 (H3K27ac ChIP-seq) not built. Symbols as deposited, upper-cased, duplicates summed.',
        files=[(mf, ftp(acc, 'matrix', f'{acc}_series_matrix.txt.gz')), (cf, ftp(acc, 'suppl', f'{acc}_gene_counts_matrix.tsv.gz'))]))


# ---------------------------------------------------------------- 2. adipose T2D
def adipose():
    acc = 'GSE104674'
    mf = f'{ADI}/{acc}_series_matrix.txt.gz'
    cf = f'{ADI}/{acc}_rawCounts.txt.gz'
    recs = parse_matrix(mf)
    df = readtab(cf, index_col=0)
    df.index = [i.split(':')[0].upper() for i in df.index]
    df = collapse(df)
    rows = []
    for r in recs:
        col = r['description']
        tp = r['timepoint']  # D2_ZT_15:30
        m = re.match(r'D(\d)_ZT_(\d+):(\d+)', tp)
        h = int(m.group(2)) + int(m.group(3)) / 60.0
        sub = col.startswith('Rhythm') and r['subject id #']
        arm = 'T2D' if r['subject status'] == 'Type 2 diabetes' else 'lean healthy'
        rows.append(dict(sample=col, person=f"P{r['subject id #']}", tissue='subcutaneous adipose', hour=round(h, 3), time_raw=tp,
                         arm=arm, condition=r['subject status'], treatment='', age=r['age'], sex='male', replicate='',
                         batch=f"BMI {r['bmi (kg/m2)']}; HbA1c {r['hba1c (mmol/mol)']}; GEO {r['geo_accession']}"))
    meta = pd.DataFrame(rows).set_index('sample')
    df = df[meta.index]
    finish('adipose_t2d_gse104674', df, meta, dict(
        acc=acc, title='Subcutaneous adipose tissue rhythms in lean healthy men and men with type 2 diabetes', paper='Stenvers 2019 Diabetologia 62:704',
        kind='counts', tissue='subcutaneous adipose (peri-umbilical biopsy)', hour_kind='ZT', control_arm='lean healthy', disease_arms=['T2D'], rescue_arms=[],
        notes='ZT = hours after wake-up (ZT0), not clock time; clock time of waking not in GEO. Hour = ZT within day modulo 24: D2 ZT15:30 = 15.5, D3 ZT0:15 = 0.25, D3 ZT5:45 = 5.75, D3 ZT11:15 = 11.25 (the D3 ZT0:15 sample is 24.25 h after the D2 start; label kept in time_raw). 3 identical meals per day at ZT0:30, 6:00, 11:30. Lifescope colorspace counts (SOLiD), symbol from RefSeq-annotated row names, duplicates summed. Lean vs obese T2D: BMI differs (obesity is confounded with T2D); age 40-71. person ids from GEO subject id.',
        files=[(mf, ftp(acc, 'matrix', f'{acc}_series_matrix.txt.gz')), (cf, ftp(acc, 'suppl', f'{acc}_rawCounts.txt.gz'))]))


# ---------------------------------------------------------------- 3 and 5a. myotubes (counts in Ensembl)
def myotube(acc, name, title, paper, notes, ctl, disease, rescue):
    mf = f'{D}/{acc}/{acc}_series_matrix.txt.gz'
    cf = f'{D}/{acc}/{acc}_counts.tsv.gz'
    recs = parse_matrix(mf)
    df = readtab(cf, index_col=0)
    e = ens2sym()
    mapped = pd.Series([e.get(i.split('.')[0]) for i in df.index], index=df.index)
    nun = int(mapped.isna().sum())
    df = df[mapped.notna()]
    df.index = mapped[mapped.notna()].values
    df = collapse(df)
    rows = []
    for r in recs:
        col = r['title'].replace(' ', '_')
        assert col in df.columns, col
        hr = r['time']
        rows.append(dict(sample=col, person=r['individual'], tissue='primary myotubes (vastus lateralis)', hour=float(hr.rstrip('h')),
                         time_raw=hr, arm=r['group'], condition=r['disease'], treatment=r['treatment'], sex='male' if acc == 'GSE205677' else '',
                         batch=r['geo_accession']))
    meta = pd.DataFrame(rows).set_index('sample')
    df = df[meta.index]
    finish(name, df, meta, dict(acc=acc, title=title, paper=paper, kind='counts', tissue='primary human myotubes (vastus lateralis)',
                                hour_kind='after synchronisation', control_arm=ctl, disease_arms=disease, rescue_arms=rescue,
                                notes=notes + f' Ensembl ids mapped to HGNC symbols with GENCODE v46 (version stripped); {nun} ids without symbol dropped; duplicates summed. Counts file as deposited (not batch-corrected; the logCPM_batchCorrected file was not used). Hour = hours after serum shock (2 h), label e.g. 12h in time_raw.',
                                files=[(mf, ftp(acc, 'matrix', f'{acc}_series_matrix.txt.gz')), (cf, ftp(acc, 'suppl', f'{acc}_counts.tsv.gz'))]))


# ---------------------------------------------------------------- 4. MYC-ER cell lines
def tpm_series(acc, fn, subset=None, firstcol_blank=False):
    f = f'{D}/{acc}/{fn}'
    df = readtab(f, index_col=0 if firstcol_blank else None)
    df = df.drop(columns=[c for c in df.columns if c in ('', 'Unnamed: 0')], errors='ignore')
    sym = df['SYMBOL'].str.upper()
    df = df.drop(columns=['GENEID', 'SYMBOL'])
    df.index = sym.values
    return df, f


def myc():
    # ---- GSE221103 (SHEP + SKNAS rep1) and GSE237608 (SKNAS rep2)
    A, fA = tpm_series('GSE221103', 'GSE221103_Shep_Sknas_N-MYC-ER_RNA-Seq_TPM_Circadian.txt.gz')
    recsA = parse_matrix(f'{D}/GSE221103/GSE221103_series_matrix.txt.gz')
    B, fB = tpm_series('GSE237608', 'GSE237608_SKNAS_Replicate2_Timecourse_TPM.txt.gz', firstcol_blank=True)
    recsB = parse_matrix(f'{D}/GSE237608/GSE237608_series_matrix.txt.gz')
    print('cols A', A.shape, 'B', B.shape)
    def rows_from(recs, df, tag, accn):
        out = []
        for r in recs:
            t = r['title']
            m = re.search(r'(MYC-O(?:N|FF)).*?CT(\d+)', t)
            state, ct = m.group(1), int(m.group(2))
            rep = re.search(r'Replicate (\d)', t)
            line = 'SHEP' if t.lower().startswith('shep') else ('SKNAS' if t.lower().startswith('sknas') else 'U2OS')
            desc = r['description']
            out.append((line, state, ct, rep.group(1) if rep else '1', desc, r['geo_accession'], t))
        return out
    out = {}
    # SHEP
    for line, recs, df, accn, tagfn in [('SHEP', recsA, A, 'GSE221103', None)]:
        pass
    def build(line, items, mats):
        cols, rows = [], []
        for (ln, state, ct, rep, desc, gsm, t, df, accn) in items:
            if ln != line: continue
            cname = desc if desc in df.columns else None
            if cname is None:
                raise KeyError((desc, accn))
            sid = f'{line}_Rep{rep}_{state}_{ct}'
            cols.append((sid, df[cname]))
            rows.append(dict(sample=sid, person=f'{line}_Rep{rep}', tissue={'SHEP': 'neuroblastoma cell line SHEP N-MYC-ER', 'SKNAS': 'neuroblastoma cell line SKNAS N-MYC-ER', 'U2OS': 'osteosarcoma cell line U2OS MYC-ER'}[line],
                             hour=float(ct), time_raw=f'CT{ct}', arm=state, condition='MYC-ER cells', treatment='4OHT (MYC-ON)' if state == 'MYC-ON' else 'ethanol vehicle (MYC-OFF)',
                             replicate=rep, batch=f'{accn}; {gsm}'))
        X = pd.concat([c for _, c in cols], axis=1)
        X.columns = [s for s, _ in cols]
        return collapse(X), pd.DataFrame(rows).set_index('sample')
    itemsA = [x + (A, 'GSE221103') for x in rows_from(recsA, A, 'A', 'GSE221103')]
    itemsB = []
    for r in recsB:
        t = r['title']; m = re.search(r'(MYC-O(?:N|FF)) CT(\d+)', t)
        itemsB.append(('SKNAS', m.group(1), int(m.group(2)), '2', r['description'] + '_R2', r['geo_accession'], t, B, 'GSE237608'))
    note_common = ('TPM as deposited (Novogene / bcl2fastq pipelines; GSE237608 by GRC with FASTP, normalisation may differ between replicates: batch column). Ethanol (MYC-OFF) vs 4OHT (MYC-ON), both with dexamethasone synchronisation; '
                   'hour = CT number as labelled by the authors (hours after dexamethasone synchronisation, first sample CT24); duplicate symbols summed. Replicate = biological replicate (separate time course); person = line_replicate.')
    X, M = build('SHEP', itemsA, None)
    finish('shep_nmyc_gse221103', X, M, dict(acc='GSE221103', title='SHEP N-MYC-ER circadian time course, MYC off/on', paper='first author not verified on page (Altman lab, 2022-2023)', kind='tpm', tissue='SHEP neuroblastoma cells',
          hour_kind='after synchronisation', control_arm='MYC-OFF', disease_arms=['MYC-ON'], rescue_arms=[], notes=note_common + ' Two replicates, CT24-76 every 4 h (14 times).',
          files=[(fA, ftp('GSE221103', 'suppl', os.path.basename(fA))), (f'{D}/GSE221103/GSE221103_series_matrix.txt.gz', ftp('GSE221103', 'matrix', 'GSE221103_series_matrix.txt.gz'))]))
    X, M = build('SKNAS', itemsA + itemsB, None)
    finish('sknas_nmyc_gse221103_gse237608', X, M, dict(acc='GSE221103 (replicate 1) + GSE237608 (replicate 2)', title='SKNAS N-MYC-ER circadian time course, MYC off/on', paper='first author not verified', kind='tpm', tissue='SKNAS neuroblastoma cells',
          hour_kind='after synchronisation', control_arm='MYC-OFF', disease_arms=['MYC-ON'], rescue_arms=[], notes=note_common + ' Replicate 1 from GSE221103 and replicate 2 from GSE237608 (different TPM pipeline, see batch).',
          files=[(fA, ftp('GSE221103', 'suppl', os.path.basename(fA))), (fB, ftp('GSE237608', 'suppl', os.path.basename(fB))),
                 (f'{D}/GSE221103/GSE221103_series_matrix.txt.gz', ftp('GSE221103', 'matrix', 'GSE221103_series_matrix.txt.gz')), (f'{D}/GSE237608/GSE237608_series_matrix.txt.gz', ftp('GSE237608', 'matrix', 'GSE237608_series_matrix.txt.gz'))]))
    # U2OS
    U, fU = tpm_series('GSE221173', 'GSE221173_MYC-ER_RNA-Seq_TPM_Circadian_U2OS.txt.gz')
    recsU = parse_matrix(f'{D}/GSE221173/GSE221173_series_matrix.txt.gz')
    itemsU = []
    for r in recsU:
        t = r['title']; m = re.search(r'Replicate (\d) (MYC-O(?:N|FF)) CT(\d+)', t)
        assert r['time'] == 'CT' + m.group(3)
        itemsU.append(('U2OS', m.group(2), int(m.group(3)), m.group(1), r['description'], r['geo_accession'], t, U, 'GSE221173'))
    X, M = build('U2OS', itemsU, None)
    finish('u2os_myc_gse221173', X, M, dict(acc='GSE221173', title='U2OS MYC-ER circadian time course, MYC off/on', paper='first author not verified', kind='tpm', tissue='U2OS osteosarcoma cells',
          hour_kind='after synchronisation', control_arm='MYC-OFF', disease_arms=['MYC-ON'], rescue_arms=[], notes=note_common + ' Replicate 1 every 4 h (CT24-72, 13 times); replicate 2 every 2 h (CT24-72, 25 times).',
          files=[(fU, ftp('GSE221173', 'suppl', os.path.basename(fU))), (f'{D}/GSE221173/GSE221173_series_matrix.txt.gz', ftp('GSE221173', 'matrix', 'GSE221173_series_matrix.txt.gz'))]))


# ---------------------------------------------------------------- 5b. skin exposed vs protected
def skin():
    acc = 'GSE326530'
    mf = f'{D}/{acc}/{acc}_series_matrix.txt.gz'
    recs = parse_matrix(mf)
    e = ens2sym()
    cols, files = [], []
    for t in ['T00', 'T06', 'T12', 'T18']:
        f = f'{D}/{acc}/{acc}_raw_counts_{t}.csv.gz'
        files.append((f, ftp(acc, 'suppl', os.path.basename(f))))
        d = pd.read_csv(f, index_col=0)
        d.columns = [f'{c}|{t}' for c in d.columns]
        cols.append(d)
    df = pd.concat(cols, axis=1)
    assert df.index.is_unique
    sym = pd.Series([e.get(i.split('.')[0]) for i in df.index], index=df.index)
    nun = int(sym.isna().sum())
    df = df[sym.notna()]; df.index = sym[sym.notna()].values
    df = collapse(df)
    rows = []
    for r in recs:
        lib = r['description'].split(': ')[1]
        m = re.match(r'Volunteer (\d+), photo(protected|exposed) skin, .*\(T(\d+)\)', r['title'])
        v, site, T = m.group(1), m.group(2), m.group(3)
        col = f'{lib}|T{T}'
        assert col in df.columns, col
        rows.append(dict(sample=f'V{v}_{site}_T{T}', _col=col, person=f'V{v}', tissue=f'skin, photo{site}', hour=float(T), time_raw=f'T{T}',
                         arm=f'photo{site}', condition='chronic sun exposure' if site == 'exposed' else 'photoprotected', treatment='', batch=f'{r["geo_accession"]}; library {lib}'))
    meta = pd.DataFrame(rows)
    df = df[meta['_col']]
    df.columns = meta['sample']
    meta = meta.drop(columns='_col').set_index('sample')
    finish('skin_photoexposed_gse326530', df, meta, dict(acc=acc, title='Daily rhythms in photoprotected (upper buttock) and chronically photoexposed (dorsal forearm) human skin', paper='first author not verified; Meng lab', kind='counts', tissue='skin (3 mm full thickness biopsies)',
          hour_kind='clock', control_arm='photoprotected', disease_arms=['photoexposed'], rescue_arms=[],
          notes=f'20 volunteers, 4 clock times (noon T12, 6pm T18, midnight T00, 6am T06) x 2 sites. Hour = clock time from GEO titles (midnight = 0). Library letter in count files mapped to sample via GEO description, time of each library checked against the per-time count file. Ensembl ids mapped with GENCODE v46; {nun} ids without symbol dropped; duplicates summed. Age/sex not on GEO record. Whether different times are different biopsies of same person at different sites: yes per GEO titles; biopsy at each time (4 biopsies/site).',
          files=files + [(mf, ftp(acc, 'matrix', f'{acc}_series_matrix.txt.gz'))]))


# ---------------------------------------------------------------- 6. nurses PBMC shift work (Illumina HT-12 array)
def nurses():
    acc = 'GSE122541'
    mf = f'{D}/{acc}/{acc}_series_matrix.txt.gz'
    pf = f'{D}/{acc}/GPL10558/GPL10558.annot.gz'
    recs = parse_matrix(mf)
    lines = [l for l in gzip.open(mf, 'rt') if not l.startswith('!') and l.strip()]
    X = pd.read_csv(__import__('io').StringIO(''.join(lines)), sep='\t', index_col=0)
    alines = [l for l in gzip.open(pf, 'rt') if l[0] not in '^!#']
    ann = pd.read_csv(__import__('io').StringIO(''.join(alines)), sep='\t', low_memory=False, usecols=['ID', 'Gene symbol'], dtype=str)
    ann = ann[ann['ID'].astype(str).str.startswith('ILMN')].set_index('ID')['Gene symbol'].dropna()
    ann = ann.str.split('///').str[0].str.upper()
    X = X.loc[X.index.intersection(ann.index)]
    X.index = ann.loc[X.index].values
    lin_q = np.quantile(X.values, [0.01, 0.5, 0.99])
    X = np.log2(X.clip(lower=1))
    X = collapse(X, how='maxmean')
    rows = []
    for r in recs:
        m = re.match(r'(Day|Night)-Shift, (ID\d+), (\d+)(AM|PM)', r['title'])
        raw = r['title'].split(', ')[-1]
        t = int(r['time of sample'])
        rows.append(dict(sample=r['geo_accession'], person=m.group(2), tissue='PBMC', hour=float(t % 24), time_raw=f"{raw} (time of sample {t})",
                         arm=r['work shift'], condition='fasted' if r.get('group') == 'Fasted' else '', treatment='', sex='female', batch=''))
    meta = pd.DataFrame(rows).set_index('sample')
    X = X[meta.index]
    print('linear intensity 1/50/99 quantiles before log2', lin_q)
    finish('nurses_shiftwork_gse122541', X, meta, dict(acc=acc, title='Shift work disrupts circadian regulation of the transcriptome in hospital nurses', paper='Resuehr 2019 (first author from memory, not verified on page); Gamble lab', kind='log2', tissue='PBMC',
          hour_kind='clock', control_arm='Day-Shift', disease_arms=['Night-Shift'], rescue_arms=[],
          notes=f'Illumina HT-12 v4 (GenomeStudio-normalised, linear intensities, log2(x clipped at 1) applied here; linear 1/50/99 quantiles {lin_q.round(0).tolist()}). Probes to symbols with GPL10558.annot (first symbol of multi-symbol probes; probe with highest mean kept per symbol). Women only; each nurse sampled every 3 h over ~24 h (times 9..30 h; hour = time mod 24 as clock time, 27 = 3am, 30 = 6am, label kept in time_raw), Day-Shift and Night-Shift are different nurses (between-person); 6 samples labelled Fasted. Some nurse-times missing. Person-level n and shift schedule not otherwise checked.',
          files=[(mf, ftp(acc, 'matrix', f'{acc}_series_matrix.txt.gz')), (pf, 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz')]))


if __name__ == '__main__':
    which = sys.argv[1:] or ['hcv', 'adipose', 'm182117', 'm205677', 'myc', 'skin', 'nurses']
    if 'hcv' in which: hcv()
    if 'adipose' in which: adipose()
    if 'm182117' in which:
        myotube('GSE182117', 'myotube_t2d_gse182117', 'Disrupted circadian oscillations in type 2 diabetes are linked to altered rhythmic mitochondrial metabolism in skeletal muscle [RNA-seq]',
                'Perrin/Gabriel et al. 2022? first author not verified; Integrative Physiology (Zierath lab)',
                'Primary myotubes from vastus lateralis of NGT and T2D donors (arms = group), synchronised by serum shock, CTL (low glucose) vs HGI (high glucose + insulin) treatment; 12-54 h every 6 h, some donor-times missing. Time course design: each donor sampled in CTL and HGI.', 'NGT_CTL', ['T2D_CTL'], ['NGT_HGI', 'T2D_HGI'])
    if 'm205677' in which:
        myotube('GSE205677', 'myotube_palmitate_gse205677', 'Palmitate vs control time course in human primary myotubes (NGT donors) [RNA-seq]', 'Zierath lab 2022; first author not verified',
                'Only normal-glucose-tolerance donors (7 men). CTL = BSA carrier vs PAL = 0.4 mM palmitate, serum shock synchronisation.', 'NGT_CTL', ['NGT_PAL'], [])
    if 'myc' in which: myc()
    if 'skin' in which: skin()
    if 'nurses' in which: nurses()
