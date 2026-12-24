"""Blind human timed bundles: primary cells after synchronisation and living tissue with known hour (parse only).
Run: python -I build.py [name ...]   Helpers imported from A592 build_human_timed (not modified)."""
import sys, re, os, json
sys.path.insert(0, '/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A592_mouse_disease/scripts')
import numpy as np, pandas as pd
import build_human_timed as H

R = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian'
C = f'{R}/human_timed_cells'
GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series'


def url(acc, kind, fn):
    return f'{GEO}/{acc[:-3]}nnn/{acc}/{kind}/{fn}'


def mf(acc, d=None):
    return f'{d or C + "/" + acc}/{acc}_series_matrix.txt.gz'


def mat_table(f):
    """Expression table inside a GEO series matrix -> DataFrame probes x GSM."""
    import gzip
    skip = 0
    for i, l in enumerate(gzip.open(f, 'rt')):
        if l.startswith('!series_matrix_table_begin'):
            skip = i + 1
            break
    df = pd.read_csv(f, sep='\t', skiprows=skip, comment=None, index_col=0, quotechar='"', compression='gzip', skipfooter=1, engine='python')
    df.index = df.index.astype(str)
    return df


def probes2genes(df, gpl):
    skip = next(i for i, l in enumerate(open(gpl, errors='replace')) if l.startswith('ID\t'))
    t = pd.read_csv(gpl, sep='\t', skiprows=skip, dtype=str, quoting=3, low_memory=False, on_bad_lines='skip')
    t = t[t['ID'].notna() & ~t['ID'].str.startswith(('^', '!'))]
    if 'CONTROL_TYPE' in t:
        t = t[t['CONTROL_TYPE'].fillna('FE').isin(['FE', 'FALSE', 'false'])]
    sym = t.set_index('ID')['GENE_SYMBOL'].str.upper().str.strip()
    sym = sym[sym.notna() & (sym != '')]
    sym = sym[~sym.str.contains(r'[ ;/,]', regex=True)]
    d = df[df.index.isin(sym.index)].copy()
    d.index = sym.loc[d.index].values
    d = d.assign(_mu=d.mean(axis=1)).sort_values('_mu', ascending=False)
    return d[~d.index.duplicated(keep='first')].drop(columns='_mu'), int(len(df) - df.index.isin(sym.index).sum())


def ens_collapse(df):
    e = H.ens2sym()
    sym = pd.Series([e.get(str(i).split('.')[0]) for i in df.index], index=df.index)
    nun = int(sym.isna().sum())
    df = df[sym.notna()].copy()
    df.index = sym[sym.notna()].values
    return H.collapse(df), nun


def sym_collapse(df, how='sum'):
    df = df.copy()
    df.index = df.index.astype(str).str.upper()
    return H.collapse(df, how)


def info(acc, title, kind, tissue, hour_kind, setting, arms, notes, files, **kw):
    d = dict(acc=acc, title=title, kind=kind, tissue=tissue, hour_kind=hour_kind, setting=setting, arms_design=arms, notes=notes, files=files)
    d.update(kw)
    return d


# ---------------------------------------------------------------- culture
def myotube_gse109825():
    acc = 'GSE109825'
    recs = H.parse_matrix(mf(acc))
    f = f'{C}/{acc}/GSE109825_invitro_rpkm_matrix_formated.txt.gz'
    df = pd.read_csv(f, sep='\t', index_col=False)
    df = df.drop(columns=['#Ensembl_id', 'coordinates']).set_index('gene_name')
    df = sym_collapse(df, 'max')
    rows = []
    for r in recs:
        col = r['description'].split('Sample name: ')[1].strip()
        assert col in df.columns, col
        m = re.match(r'donor (\d+) (siControl|siClock) time point (\d+)', r['title'])
        h = float(re.match(r'(\d+) h', r['time']).group(1))
        assert float(m.group(3)) == h
        rows.append(dict(sample=col, person=f'donor{m.group(1)}', tissue='primary human skeletal myotubes', hour=h, time_raw=r['time'],
                         arm=m.group(2), condition='', treatment=m.group(2), batch=r['geo_accession']))
    meta = pd.DataFrame(rows).set_index('sample')
    H.finish('myotube_sync_gse109825', df[meta.index], meta, info(acc, 'Human primary myotubes after forskolin synchronisation, siControl vs siCLOCK', 'fpkm',
        'primary human skeletal myotubes', 'after synchronisation', 'culture', ['siControl', 'siClock'],
        'Myotubes from donors (gluteus maximus biopsies, no T2D, no shift work), differentiated 7-10 d in DMEM + 2% FBS; transfected 24 h before with 20 nM siCLOCK or non-targeting siControl; synchronised with 10 uM forskolin 60 min, medium changed, collected every 2 h for 48 h, two donors. Hour = hours after synchronisation from GEO sample record. Values: RPKM (GENCODE-based) as deposited, gene_name symbols upper-cased, duplicate symbols reduced to the highest-mean row. Not log-transformed. The siControl arm is the untreated reference.',
        [(f, url(acc, 'suppl', os.path.basename(f))), (mf(acc), url(acc, 'matrix', f'{acc}_series_matrix.txt.gz'))], hour_kind_detail='hours after forskolin synchronisation'))


def fibro_gse263713():
    acc = 'GSE263713'
    recs = H.parse_matrix(mf(acc))
    f = f'{C}/{acc}/GSE263713_raw_counts.tsv.gz'
    df = pd.read_csv(f, sep='\t', index_col=0).drop(columns=['Chr', 'Start', 'End', 'Strand', 'Length'])
    df = sym_collapse(df, 'sum')
    rows = []
    for r in recs:
        col = r['description'].strip()
        assert col in df.columns, col
        ind = re.search(r'Individual (\d+)', r['title']).group(1)
        h = float(re.match(r'Time\s*(\d+)', r['time']).group(1))
        rows.append(dict(sample=col, person=f'ind{ind}', tissue='skin fibroblasts', hour=h, time_raw=r['time'], arm=r['treatment'],
                         condition='', treatment=r['treatment'], batch=r['geo_accession']))
    meta = pd.DataFrame(rows).set_index('sample')
    H.finish('fibroblast_dex_gse263713', df[meta.index], meta, info(acc, 'Human skin fibroblasts after dexamethasone synchronisation, QuantSeq 3-prime', 'counts',
        'human skin fibroblast lines', 'after synchronisation', 'culture', ['Dexamethasone'],
        'Fibroblast lines (individuals) grown to confluence in DMEM + 10% FBS, 5 d after plating treated with 100 nM dexamethasone 30 min, washed, collection medium DMEM + 5% FBS; collection from 12 h after dex every 4 h to 48 h, plus a 0, 4, 8 h set (Time N). Lexogen QuantSeq 3-prime counts (3-prime end only; not full-length). Hour = Time N from GEO record. Counts as deposited, symbols from gene id, duplicates summed.',
        [(f, url(acc, 'suppl', os.path.basename(f))), (mf(acc), url(acc, 'matrix', f'{acc}_series_matrix.txt.gz'))]))


def phh(acc, fn, name, which):
    recs = H.parse_matrix(mf(acc))
    f = f'{C}/{acc}/{fn}'
    df = pd.read_csv(f, sep='\t', index_col=0)
    nraw = df.shape[0]
    df, nun = ens_collapse(df)
    cols = list(df.columns)
    assert len(cols) == len(recs)
    rows = []
    for c, r in zip(cols, recs):
        h = float(re.search(r'(\d+)\s*h', r['time']).group(1))
        if which == 'wt':
            assert float(c.split('.')[0]) == h and re.search(r'at (\d+)hr', r['title']).group(1) == str(int(h)), (c, r['title'])
            arm, trt, rep = 'WT synchronised', '', re.search(r'rep(\d)', r['title']).group(1)
        else:
            assert f'{int(h)}h' in c and f'{int(h)}h' in r['title'], (c, r['title'])
            arm = 'BMAL1 siRNA' if 'BMAL' in r['title'] else 'NT control siRNA'
            trt = r['treatment']
            rep = re.search(r'rep (\d)', r['title']).group(1)
        rows.append(dict(sample=r['geo_accession'], _c=c, person='UBV', tissue='primary human hepatocytes (co-culture with mouse J2-3T3)', hour=h, time_raw=r['time'],
                         arm=arm, condition='', treatment=trt, replicate=rep, batch=f'{c}'))
    meta = pd.DataFrame(rows)
    X = df[meta['_c']]
    X.columns = meta['sample']
    meta = meta.drop(columns='_c').set_index('sample')
    H.finish(name, X, meta, info(acc, 'Primary human hepatocytes in micropatterned co-culture with J2-3T3 fibroblasts after synchronisation', 'counts',
        'primary human hepatocytes (single donor UBV, BioIVT) micropatterned co-culture with mouse J2-3T3 fibroblasts', 'after synchronisation', 'culture',
        ['WT synchronised'] if which == 'wt' else ['BMAL1 siRNA', 'NT control siRNA'],
        'ONE donor only (UBV), replicates are wells. Hepatocytes seeded on collagen micropatterns with J2-3T3 mouse fibroblasts; synchronised by switching to CO2-independent medium with 10% FBS, 1% ITS+, 7 ng/ml glucagon (no HEPES); sampled every 3 h from 24 h to 72 h (WT set) or every 6 h 36-54 h (siRNA set; 4 times, <24 h). Reads mapped to human GRCh37 (GENCODE v19) only so mouse fibroblast reads are not counted as mouse genes, but hepatocyte/fibroblast mix is not resolved. Counts (intCt) as deposited; Ensembl ids mapped to HGNC with GENCODE v46, ids without symbol dropped (' + str(nun) + '), duplicates summed. Sample-to-column match by file order, checked against hour (and arm for siRNA set) in the titles; the siRNA file column named 4.NTb.54h_47b appears twice in arm labels (47b and 48b) and the GEO title was used for arm.' + (' Extra data columns: none.' if which == 'wt' else ''),
        [(f, url(acc, 'suppl', fn)), (mf(acc), url(acc, 'matrix', f'{acc}_series_matrix.txt.gz'))]))


# ---------------------------------------------------------------- living
def muscle_gse108539():
    acc = 'GSE108539'
    d = f'{R}/muscle_timed/GSE108539'
    f = f'{d}/GSE108539_norm_reads_count.txt.gz'
    x = pd.read_csv(f, sep='\t', index_col=0)
    x = x.loc[:, [c.startswith('Exon') for c in x.columns]]
    recs = H.parse_matrix(mf(acc, d))
    byname = {}
    for r in recs:
        byname[r['title']] = r
    x, nun = ens_collapse(x)
    rows = []
    for c in x.columns:
        m = re.match(r'Exon_(\d+)_S(\d+)_(\d+)\.(\d+)$', c)
        subj, s, hh = m.group(1), int(m.group(2)), int(m.group(3))
        t = f'{subj}_S{s}_{hh:02d}:00'
        r = byname[t]
        assert r['time'] == f'{hh:02d}:00' or r['time'] == f'{hh}:00', (c, r['time'])
        rows.append(dict(sample=c, person=f'P{subj}', s=s, hh=hh, tissue='skeletal muscle (vastus lateralis)', time_raw=r['time'], arm='hourly-feeding routine', batch=r['geo_accession']))
    meta = pd.DataFrame(rows)
    meta = meta.sort_values(['person', 's'])
    hr = []
    for p, g in meta.groupby('person', sort=False):
        prev, off = None, 0
        for h in g['hh']:
            if prev is not None and h < prev:
                off += 24
            prev = h
            hr.append(h + off)
    meta['hour'] = hr
    meta = meta.drop(columns=['s', 'hh']).set_index('sample')
    H.finish('muscle_gse108539', x[meta.index], meta, info(acc, 'Human vastus lateralis biopsies every 4 h under controlled routine (Perrin 2018)', 'log2',
        'skeletal muscle (vastus lateralis)', 'clock', 'living', ['hourly-feeding routine'],
        'Healthy volunteers, constant lab routine with hourly mixed meal replacement while awake (lights on 07:00-22:00), no natural light; biopsies 12:00,16:00,20:00,00:00,04:00,08:00. Exon (mRNA) columns only; log2 edgeR RPKM as deposited (processed matrix filtered to 16,093 genes; BMAL1 is present under that alias). Hour = clock time of the sample record (GEO titles checked against column names), unwrapped across midnight in sample order within person (12 -> 12, 00:00 -> 24, 04:00 -> 28, 08:00 -> 32). One person has 3 samples.',
        [(f, url(acc, 'suppl', os.path.basename(f))), (mf(acc, d), url(acc, 'matrix', f'{acc}_series_matrix.txt.gz'))]))


def skin_gse205155(layer):
    acc = 'GSE205155'
    d = f'{R}/skin_paired/GSE205155'
    recs = H.parse_matrix(mf(acc, d))
    df = mat_table(mf(acc, d))
    nraw = len(df)
    gpl = f'{d}/GPL14550_table.txt'
    sel = [r for r in recs if r['title'].startswith(layer + '_')]
    df = df[[r['geo_accession'] for r in sel]]
    g, ndrop = probes2genes(df, gpl)
    rows = []
    for r in sel:
        m = re.match(rf'{layer}_(\d+)h_subject(\d+)', r['title'])
        rows.append(dict(sample=r['geo_accession'], person=f'P{m.group(2)}', tissue=f'skin {layer} (upper back)', hour=float(m.group(1)), time_raw=r['time of collection'],
                         arm=layer, condition='', age=r.get('age', ''), sex=r.get('Sex', ''), batch=r['title']))
    meta = pd.DataFrame(rows).set_index('sample')
    H.finish(f'skin_{layer}_gse205155', g[meta.index], meta, info(acc, f'Human {layer} biopsies every 4 h, 11 young adults (del Olmo 2022)', 'log2',
        f'skin {layer}', 'clock', 'living', [layer],
        f'Agilent 4x44K one-colour microarray (GPL14550), NOT RNA-seq: normexp, limma quantile normalisation, log2, expressed probes only, probes of a gene averaged by the submitter (series matrix, {nraw} rows); here mapped to symbols with the GPL table (GENE_SYMBOL; {ndrop} probe ids without symbol dropped; duplicate symbols reduced to the highest-mean probe). 3 mm upper-back biopsies at 08:00 ... 08:00 next day; layers separated by heat. Hour = number in sample title (8..32), the last point (32 h) is the 08:00 of day 2 and its GEO field time of collection says 8:00h. Natural sleep schedules (not a constant routine).',
        [(mf(acc, d), url(acc, 'matrix', f'{acc}_series_matrix.txt.gz')), (gpl, 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL14550&targ=self&form=text&view=data')]))


def adipose_gse87761():
    acc = 'GSE87761'
    recs = H.parse_matrix(mf(acc))
    df = mat_table(mf(acc))
    gpl = f'{C}/{acc}/GPL15331_table.txt'
    g, ndrop = probes2genes(df, gpl)
    rows, last = [], {}
    for r in recs:
        subj = r['subject']
        hh, mm = r['time sample taken'].split(':')
        h = int(hh) + int(mm) / 60
        if subj in last and h < last[subj][0]:
            last[subj] = (h, last[subj][1] + 24)
        else:
            last[subj] = (h, last[subj][1] if subj in last else 0)
        rows.append(dict(sample=r['geo_accession'], person=subj, tissue='subcutaneous adipose', hour=round(h + last[subj][1], 3), time_raw=f"{r['time sample taken']} | circadian phase {r['circadian phase']}",
                         arm='constant routine', age=r['age'], sex=r['gender'].lower(), replicate=re.search(r'TP(\d)', r['title']).group(1), batch=r['title']))
    meta = pd.DataFrame(rows).set_index('sample')
    H.finish('adipose_sc_gse87761', g[meta.index], meta, info(acc, 'Human subcutaneous adipose biopsies 6-hourly in constant routine (Christou 2019)', 'log2',
        'subcutaneous abdominal adipose', 'clock', 'living', ['constant routine'],
        f'Agilent microarray (GPL15331), log2 quantile-normalised by the submitter (series matrix); probes -> symbols with the GPL table ({ndrop} probes without symbol dropped; duplicates: highest-mean probe). 5 biopsies at 6 h intervals per participant under constant routine after strict sleep/meal schedule; Fab2b TP5 and Fab9b TP5 missing. Hour = clock time of the biopsy from the record ("time sample taken"), unwrapped across midnight in TP order per person (TP1 on day 0), so hours run roughly 12-44; the record also holds a circadian phase in hours relative to the individual melatonin phase (kept in time_raw), not used as hour. Start clock time differs by person.',
        [(mf(acc), url(acc, 'matrix', f'{acc}_series_matrix.txt.gz')), (gpl, 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL15331&targ=self&form=text&view=data')]))


JOBS = {'myotube': myotube_gse109825, 'fibro': fibro_gse263713,
        'phh1': lambda: phh('GSE218242', 'GSE218242_190712Bha_set1_intCt.txt.gz', 'hepatocyte_sync_gse218242', 'wt'),
        'phh3': lambda: phh('GSE218243', 'GSE218243_210308Bha_set3_intCt.txt.gz', 'hepatocyte_bmal_kd_gse218243', 'kd'),
        'muscle': muscle_gse108539, 'dermis': lambda: skin_gse205155('dermis'), 'epidermis': lambda: skin_gse205155('epidermis'),
        'adipose': adipose_gse87761}
if __name__ == '__main__':
    for k in (sys.argv[1:] or JOBS):
        JOBS[k]()
