"""A602: blind bundles of mice and rats with disturbed days (known hours). One function per series; key = argument.
Usage: python -I build.py KEY [KEY ...]   (keys: see SERIES). Parsing and presence checks only, no rhythm statistic.
Downloads live in <bundle>/raw/ (fetched beforehand with A592 fetch_other.py or curl)."""
import sys, os, re, json, gzip, hashlib, datetime, collections
sys.path.insert(0, '/home/maxine/Documents/paychere/scCircadianOverview/paper/exploratory/A592_mouse_disease/scripts')
import numpy as np, pandas as pd
from gsm import read_series

OUT = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/outputs_bundles_mouse'
UCSC = '/tmp/claude-1000/s/890696859060/scratchpad/ucsc'
CLOCK = ['ARNTL', 'CLOCK', 'NPAS2', 'PER1', 'PER2', 'PER3', 'CRY1', 'CRY2', 'NR1D1', 'NR1D2', 'DBP', 'TEF', 'CIART', 'BHLHE41']
ALIAS = {'BMAL1': 'ARNTL', 'GM129': 'CIART', 'CHRONO': 'CIART', 'BHLHB3': 'BHLHE41', 'DEC2': 'BHLHE41'}
META_COLS = ['sample', 'animal', 'tissue', 'zt', 'time_raw', 'light', 'arm', 'age', 'diet', 'feeding', 'genotype', 'sex', 'replicate', 'batch']


def raw(name): return f'{OUT}/{name}/raw'


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def collapse_cols(X, kind):
    """X samples x features, columns = symbols (dupes allowed). log2/tpm arrays: highest-mean feature; counts: sum."""
    X = X.copy(); X.columns = [ALIAS.get(str(c).upper(), str(c).upper()) for c in X.columns]
    X = X.loc[:, [c for c in X.columns if c not in ('', 'NAN', 'NONE', '-', '---')]]
    if X.columns.is_unique: return X
    if kind == 'counts': return X.T.groupby(level=0).sum().T
    mu = X.mean(axis=0).values; o = np.argsort(-mu, kind='stable'); seen = set(); keep = []
    for i in o:
        if X.columns[i] not in seen: seen.add(X.columns[i]); keep.append(i)
    return X.iloc[:, sorted(keep)]


def finish(name, acc, title, paper, kind, tissue, X, meta, control, notes, files, urls, extra=None):
    meta = meta.copy()
    for c in META_COLS:
        if c not in meta.columns: meta[c] = ''
    meta = meta[META_COLS].reset_index(drop=True)
    X = X.loc[meta['sample']]
    assert X.index.is_unique and X.columns.is_unique and len(X) == len(meta)
    out = f'{OUT}/{name}'; os.makedirs(out, exist_ok=True)
    X.astype('float32').to_parquet(f'{out}/expr.parquet'); meta.to_csv(f'{out}/meta.csv', index=False)
    miss = [g for g in CLOCK if g not in X.columns]
    assert len(CLOCK) - len(miss) >= 11, f'{name}: clock genes missing {miss}'
    v = X.values[:, ::max(1, X.shape[1] // 4000)]
    q = [float(x) for x in np.nanquantile(v, [0, .01, .25, .5, .75, .99, 1])]
    arms = {}
    for a, g in meta.groupby('arm', sort=False):
        arms[a] = {'n_samples': int(len(g)), 'n_hours': int(g.zt.nunique()), 'hours': sorted(map(float, g.zt.unique())),
                   'n_animals': int(g.animal.replace('', np.nan).nunique()) if (g.animal != '').any() else None}
    b = dict(name=name, acc=acc, title=title, paper=paper, kind=kind, tissue=tissue, n_samples=len(meta), n_genes=X.shape[1],
             arms=arms, control_arm=control, clock_genes_missing=miss, value_quantiles_0_1_25_50_75_99_100=q, notes=notes)
    if extra: b.update(extra)
    json.dump(b, open(f'{out}/bundle.json', 'w'), indent=1)
    with open(f'{out}/PROVENANCE.md', 'w') as f:
        f.write(f'# {name} ({acc})\nDownloaded {datetime.date.today()}; untrusted data, parsed only (python -I).\n\n')
        for u in urls: f.write(f'- URL: {u}\n')
        f.write('\n| file | size bytes | sha256 |\n|---|---|---|\n')
        for p in files: f.write(f'| {os.path.basename(p)} | {os.path.getsize(p)} | {sha(p)} |\n')
    print(f'=== {name}: {X.shape} kind={kind} missing clock genes {miss}\nquantiles {np.round(q, 2)}')
    print(pd.crosstab(meta.arm, meta.zt.astype(float)).to_string(), '\n')


def ftp(acc, f, sub='suppl'): return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{sub}/{f}'


def rawfiles(name):
    return [f'{raw(name)}/{f}' for f in sorted(os.listdir(raw(name))) if f != 'PROVENANCE.md']


# ------------------------------------------------------------------ 1 GSE167443
def s1():
    acc, name = 'GSE167443', 'c602_GSE167443_liver'
    f = f'{raw(name)}/GSE167443_FINAL_master_list_of_exon_counts_MAX.sense.PORT_result_Sean_data_Nov2019.txt.gz'
    d = pd.read_csv(f, sep='\t', index_col=0)
    sym = d.iloc[:, -1].astype(str); d = d.iloc[:, :-3] if d.columns[-3] == d.columns[-3] else d
    cols = [c for c in d.columns if re.fullmatch(r'(Female|Male)(Control|Misaligned)\d\dhr_\d', c)]
    assert len(cols) == 72, len(cols)
    d = d[cols]; d.index = sym.values
    X = d.T
    m, _ = read_series(f'{raw(name)}/GSE167443_series_matrix.txt.gz')
    tt = m['Sample_title'].str.extract(r'(Female|Male) (control|misaligned) at (\d\d):00, replicate (\d)')
    key = (tt[0] + tt[1].str.capitalize() + tt[2] + 'hr_' + tt[3]).values
    g = dict(zip(key, m.index)); assert set(g) == set(cols)
    rows = []
    for c in cols:
        mm = re.fullmatch(r'(Female|Male)(Control|Misaligned)(\d\d)hr_(\d)', c)
        sx, tr, hr, rp = mm.groups()
        rows.append(dict(sample=g[c], tissue='liver', zt=float(hr), time_raw=f'{hr}:00', light='LD', arm=f'{tr.lower()}_{sx[0].lower()}',
                         age='8-16 weeks', diet='high-fat (42% kcal) from week 1 of paradigm', feeding='ad libitum', genotype='WT',
                         sex=sx.lower(), replicate=rp, batch=''))
    meta = pd.DataFrame(rows); X.index = [g[c] for c in cols]
    X = collapse_cols(X, 'counts')
    notes = ['Misaligned = 8-hour phase advance of the light cycle every week for 15 weeks (record: Mrcela et al., series summary); control = fixed 12:12 LD. Both on high-fat diet (42% kcal fat, Envigo TD.88137) from week 1, ad libitum; C57BL/6, 8-16 weeks old at start.',
             'Hour = time in the sample title (00:00 ... 20:00, 6 per group, 3 replicates = 3 mice per hour). The record does NOT say whether this is ZT of the current light cycle or clock time, nor how many days after the last shift the misaligned mice were killed: zt here is the title hour, assumed ZT of the light cycle in force when killed (not verified). Animal ids not given.',
             'Counts: PORT-normalised exon counts (MAX, sense; file GSE167443_FINAL_master_list_of_exon_counts_MAX.sense), summed per gene symbol (last column of the table, Ensembl v93, GRCm38); non-integer values are possible after PORT normalisation. Female and male are separate arms.']
    finish(name, acc, 'Sex-specific effects of circadian misalignment on liver (mouse shiftwork model)', 'Mrcela et al., series GSE167443 (author line from GEO contact; paper not read)', 'counts', 'liver', X, meta,
           'control_m', notes, rawfiles(name), [ftp(acc, os.path.basename(f)), ftp(acc, 'GSE167443_series_matrix.txt.gz', 'matrix')],
           dict(control_arms=['control_f', 'control_m']))


# ------------------------------------------------------------------ 2 GSE65346
def probe_symbols():
    """NimbleGen GPL10192 (mm9) probe -> symbol: UCSC kgXref/refGene accession map, then mm9 coordinate overlap with refGene genes."""
    gp = open(f'{raw("c602_GSE65346_liver")}/GPL10192.txt', errors='replace').read().split('!platform_table_begin\n')[1].split('\n')
    hdr = gp[0].split('\t'); rows = [l.split('\t') for l in gp[1:] if l and not l.startswith('!')]
    P = pd.DataFrame(rows, columns=hdr).set_index('ID'); P['acc'] = P.GB_ACC.str.split('.').str[0]
    kg = pd.read_csv(f'{UCSC}/kgXref.txt.gz', sep='\t', header=None, dtype=str)
    rg = pd.read_csv(f'{UCSC}/refGene.txt.gz', sep='\t', header=None, dtype=str)
    amap = dict(zip(rg[1].str.split('.').str[0], rg[12]))
    amap.update({a: s for a, s in zip(kg[1].str.split('.').str[0], kg[4]) if a not in amap})
    sym = P.acc.map(amap)
    # coordinate fallback
    rg['s'] = rg[4].astype(int); rg['e'] = rg[5].astype(int)
    G = rg.groupby([2, 12]).agg(s=('s', 'min'), e=('e', 'max')).reset_index()
    byc = {c: g for c, g in G.groupby(2)}
    todo = P.index[sym.isna().values]
    for pid in todo:
        r = P.loc[pid]; g = byc.get(r.CHROMOSOME)
        if g is None: continue
        s, e = int(r.START), int(r.STOP)
        ov = (np.minimum(g.e.values, e) - np.maximum(g.s.values, s)).clip(0)
        frac = ov / max(e - s, 1)
        j = frac.argmax()
        if frac[j] >= 0.5: sym[pid] = g[12].values[j]
    return sym


def s2():
    acc, name = 'GSE65346', 'c602_GSE65346_liver'
    m, t = read_series(f'{raw(name)}/GSE65346_series_matrix.txt.gz')
    sym = probe_symbols(); sym.index = sym.index.astype(str)
    t = t.copy(); t.index = t.index.astype(str); t = t.loc[t.index.intersection(sym.index)]
    t = t.assign(_s=sym.reindex(t.index).values).dropna(subset=['_s']); s = t.pop('_s')
    X = t.T; X.columns = s.values
    X = collapse_cols(X, 'log2')
    rot = m['ch:light rotation'].map({'none (Control)': 'ctrl', 'Counterclockwise shifts': 'ccw', 'Clockwise shifts': 'cw'})
    grp = m['ch:group'].map({'no shift': 'noshift', 'one shift': 'one_shift', 'two shifts': 'two_shifts', 'five days recovery': 'recovery5', 'fourteen days recovery': 'recovery14'})
    arm = np.where(rot == 'ctrl', 'control', rot + '_' + grp)
    hr = m['ch:zeitgeber time'].str.replace('h', '').astype(float)
    meta = pd.DataFrame(dict(sample=m.index, animal=m['ch:mouse id'].values, tissue='liver', zt=hr.values, time_raw=m['ch:zeitgeber time'].values, light='LD', arm=arm,
                             age='8-12 weeks at start', diet='chow', feeding='ad libitum', genotype='WT FVB', sex='female', replicate='', batch=''))
    notes = ['Female FVB mice, 12:12 LD for ~3 weeks, ZT0 = lights on (record). Baseline (arm control = no shift): 24 mice killed around the clock, 4 per hour, before any shift. Others: animals underwent six shifts of 8 h in a clockwise (CW) or counterclockwise (CCW) rotating light schedule, one 8-h phase delay (CW) or advance (CCW, as stated in the record: "phase delay or phase advance of eight hours every five days, respectively") every five days.',
             'Groups killed after one shift, six shifts (title says "two shifts" for the second group: the record says "six shifts"; label two_shifts kept as in the title, discrepancy unresolved), five days of recovery and fourteen days of recovery, 5 mice per hour per group in the treatment protocol but 2 arrays per hour per group deposited (extraction protocol: n=2 per time point for CCW and CW groups).',
             'The zeitgeber-time label of the shifted groups (0h...20h) is read from the record; the record does not say whether it is the hour of the NEW light cycle (after the last shift) or of the original one, nor the exact moment of killing after the last shift (days since last shift for the recovery groups: 5 and 14 as labelled; for one shift / two shifts not stated). zt column = the title hour, assumed to be the hour of the light cycle in force at killing (not verified; paper van Dycke et al. 2015 not read).',
             'NimbleGen 12x135k two-colour arrays (GPL10192, mm9), values as deposited: natural-log ratios of sample (Cy3) to common reference (Cy5), quantile-normalised, probe spots averaged (kind log2 as the closest category; the scale is ln not log2). 44170 probes; probe ids are GenBank/RefSeq accessions; mapped to symbols with UCSC mm9 kgXref and refGene accessions, then, for unmapped probes, by >=50% overlap of the probe transcript coordinates with a refGene gene; highest-mean probe kept per symbol.']
    finish(name, acc, 'Chronic jet lag (rotating light schedules, CW and CCW) in mouse liver', 'van Dycke et al. 2015 (paper not read; named in the task)', 'log2', 'liver', X, meta, 'control', notes,
           rawfiles(name), [ftp(acc, 'GSE65346_series_matrix.txt.gz', 'matrix'), 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10192&targ=self&form=text&view=full',
                            'https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/ (kgXref, refGene)'], dict(ln_scale=True))


GENE_INFO = '/mnt/max8tb/data/CoPhaser_data/cancer_circadian/mouse_gene_map/Mus_musculus.gene_info.gz'


def ens2sym():
    t = pd.read_csv(GENE_INFO, sep='\t', usecols=[2, 5], dtype=str)
    out = {}
    for sy, x in zip(t.iloc[:, 0], t.iloc[:, 1]):
        m = re.search(r'Ensembl:(ENSMUSG\d+)', str(x))
        if m: out[m.group(1)] = sy
    return out


def mat_symbols(d, kind):
    """d: genes x samples indexed by Ensembl id or symbol -> samples x symbols."""
    idx = pd.Series(d.index.astype(str))
    if idx.str.startswith('ENSMUSG').mean() > .5:
        e = ens2sym(); idx = idx.str.split('.').str[0].map(e)
    d = d.copy(); d.index = idx.values
    d = d[d.index.notna()]
    return collapse_cols(d.T, kind)


# ------------------------------------------------------------------ 3 GSE124870
def s3():
    acc, name = 'GSE124870', 'c602_GSE124870_heart'
    m, _ = read_series(f'{raw(name)}/GSE124870_series_matrix.txt.gz')
    d = pd.read_csv(f'{raw(name)}/GSE124870_Supplemental_filtered_fpkm.txt.gz', sep='\t', index_col=0)
    assert set(d.columns) == set(m['Sample_title']) and m['Sample_title'].is_unique, 'file columns != GSM titles'
    d = d[list(m['Sample_title'])]; d.columns = m.index
    X = collapse_cols(d.T, 'tpm')
    arm = m['Sample_title'].str.extract(r'^(C|WRF|W)\d+_ZT\d\d$')[0].map({'C': 'control', 'W': 'shift_foodany', 'WRF': 'shift_foodnight'})
    th = m['Sample_title'].str.extract(r'_ZT(\d\d)$')[0].astype(float)
    ch = m['ch:time'].str.extract(r'ZT(\d\d)')[0].astype(float)
    conflict = th != ch
    meta = pd.DataFrame(dict(sample=m.index, animal=m['Sample_title'].str.extract(r'^([A-Z]+\d+)_')[0].values, tissue='heart', zt=th.values,
                             time_raw=m['Sample_title'].str.extract(r'_(ZT\d\d)$')[0].values, light='LD', arm=arm.values, age='7-8 weeks at start, 5 weeks of protocol',
                             diet='chow', feeding=arm.map({'control': 'ad libitum', 'shift_foodany': 'ad libitum', 'shift_foodnight': 'ad libitum only at night while not working'}).values,
                             genotype='WT Wistar', sex='male', replicate='', batch=np.where(conflict, 'GEO_char_ZT' + ch.fillna(-1).astype(int).astype(str).str.zfill(2), '')))
    vals = X.values
    notes = ['Male Wistar rats, 7-8 weeks, housed individually in 12L:12D (lights on 7:00 to 19:00), five weeks of shift work: forced activity for eight hours during the rest phase (day), Monday to Friday (record: series summary); control = no shift. Shift-work groups: food ad libitum, or food only at night while not working (WRF). Killing hours ZT01...ZT21 (6 hours, 3 animals each).',
             f'Hour read from the sample title (and the file column names). For {int(conflict.sum())} WRF samples the GEO characteristic "time" differs by 4 h from the title hour (e.g. WRF62_ZT05 has characteristic ZT01); title and supplementary-file column names agree with each other, so zt = title hour, GEO characteristic kept in batch column. Doubt: the 4 h offset could mean either label is wrong for those animals.',
             'The record does not give the day of the week or number of days since the last shift session at killing. The light condition at killing is the 12:12 LD cycle (ZT given). Animal ids = sample-name numbers (one animal per sample).',
             'Values: Cufflinks FPKM (linear, median %.1f, max %.0f), table filtered to genes with log2(fpkm+1) > 1 in >=18 of 54 samples (10257 genes). Rat symbols upper-cased (mapping to mouse/human by upper case only). Genome rn6.' % (np.median(vals), vals.max())]
    finish(name, acc, 'Molecular characterization of the effects of shift work and food consumption on cardiovascular disease in the rat', 'PMID 35236346 (GEO series pubmed id; paper not read)', 'tpm', 'heart', X, meta, 'control', notes,
           rawfiles(name), [ftp(acc, 'GSE124870_Supplemental_filtered_fpkm.txt.gz'), ftp(acc, 'GSE124870_series_matrix.txt.gz', 'matrix')], dict(species='rat'))


# ------------------------------------------------------------------ 4 GSE165198
def s4():
    acc, name = 'GSE165198', 'c602_GSE165198_pancreas'
    m, _ = read_series(f'{raw(name)}/GSE165198_series_matrix.txt.gz')
    d = pd.read_excel(f'{raw(name)}/GSE165198_ZT_expression.xlsx', index_col=0)
    tt = m['Sample_title'].str.extract(r'ZT(\d+)-(\d)')
    cols = {f'ZT{int(a):02d}.{b}': g for a, b, g in zip(tt[0], tt[1], m.index)}
    assert set(cols) == set(d.columns)
    d = d[list(cols)]; d.columns = [cols[c] for c in d.columns]
    X = mat_symbols(d, 'counts').loc[m.index]
    cond = m['ch:condition'].map({'Normal Circadian': 'normal', 'Circadian Disrupted': 'phaseshift'})
    sex = m['ch:Sex'].str.lower()
    raw_t = m['ch:zt'].astype(float)
    meta = pd.DataFrame(dict(sample=m.index, animal='', tissue='pancreas', zt=(raw_t % 24).values, time_raw=raw_t.astype(int).astype(str).values, light='unstated',
                             arm=(cond + '_' + sex.str[0]).values, age='4-6 weeks at start', diet='', feeding='', genotype='WT C57BL/6J', sex=sex.values,
                             replicate=tt[1].values, batch=np.where(raw_t >= 24, 'cycle2', 'cycle1')))
    notes = ['Chronic phase shift: light-dark cycle advanced by 8 h every 2-3 days for 4 weeks (record); 12 h before the first killing the shifted mice were "normalized under normal circadian conditions". Mice killed every 4 h for 48 h starting at ZT0 (12 time points, ZT0..ZT44; time_raw = ZT label 0-44, zt = time_raw mod 24; two cycles).',
             'The record does NOT say whether lights were on (LD) during the 48 h of killing or whether mice were in constant darkness; light column = "unstated". Hours since the last shift at killing: not stated beyond the 12 h normalisation before ZT0, so the shifted animals were killed from 12 h to 60 h after returning to the normal cycle (inferred, not stated).',
             'Each sample is a POOL of 3 mice (description "Pooled 3 biologic replicates"): per hour 4 samples = male disrupted, female disrupted, male normal, female normal (read from GEO characteristics condition and Sex of each GSM; the .1-.4 suffix is mapped to GSMs through the sample titles ZTn-k). The supplementary file is one sheet named mousePancreas_Normal but holds all 48 columns (assignment of conditions relies on the GEO characteristics, not on the sheet name: doubt).',
             'Counts: gene-level read counts (xlsx), Ensembl gene ids mapped to symbols with NCBI Mus_musculus gene_info Ensembl cross references (unmapped ids dropped, duplicate symbols summed).']
    finish(name, acc, 'RNA-sequencing of chronic phase shift protocol on murine pancreas', 'PMID 34056925 and 37262074 (GEO pubmed ids; papers not read)', 'counts', 'pancreas', X, meta, 'normal_m', notes,
           rawfiles(name), [ftp(acc, 'GSE165198_ZT_expression.xlsx'), ftp(acc, 'GSE165198_series_matrix.txt.gz', 'matrix')], dict(control_arms=['normal_m', 'normal_f']))


# ------------------------------------------------------------------ 5 GSE355191
def s5():
    acc, name = 'GSE355191', 'c602_GSE355191_liver'
    m, _ = read_series(f'{raw(name)}/GSE355191_series_matrix.txt.gz')
    m = m[m['ch:zeitgeber time'] != '-']
    assert (m['ch:time after_partial_hepatectomy'] == '-').all()
    d = pd.read_excel(f'{raw(name)}/GSE355191_expression_count.xlsx', index_col=0)
    sym = d.pop('gene_name').astype(str)
    gcol = {'NC': 'nc', '6': '+6', '12': '+12'}
    cols = [f"{z} {gcol[g]}_{r[3:]}" for z, g, r in zip(m['ch:zeitgeber time'], m['ch:group'], m['ch:biological replicate'])]
    assert all(c in d.columns for c in cols), [c for c in cols if c not in d.columns]
    D = d[cols]; D.columns = m.index; D.index = sym.values
    X = collapse_cols(D.T, 'counts')
    zt = m['ch:zeitgeber time'].str[2:].astype(float)
    meta = pd.DataFrame(dict(sample=m.index, animal='', tissue='liver', zt=zt.values, time_raw=m['ch:zeitgeber time'].values, light='LD',
                             arm=m['ch:group'].map({'NC': 'control', '6': 'advance6', '12': 'advance12'}).values, age='', diet='', feeding='', genotype='WT', sex='',
                             replicate=m['ch:biological replicate'].str[3:].values, batch=''))
    notes = ['Groups NC (normal control), 6 and 12: "6 h and 12 h light/dark phase-advance paradigms" to induce circadian misalignment (record). Duration of the paradigm, the number of days since the last shift at killing, light/feeding schedule during the killing day, and the sex, age and strain of the mice are NOT in the record. zt = ZT label of the sample (ZT0...ZT20, 3 replicates, group 6 at ZT20 has 4); not stated whether ZT refers to the original or the shifted light cycle.',
             '82 samples deposited; the 27 samples taken 12 h, 1 day and 3 days after partial hepatectomy were left out (55 kept). Animals: one liver per sample, ids not given.',
             'Counts: GSE355191_expression_count.xlsx (sheet expression_all), column labels mapped to GSMs through sample titles (group, ZT, replicate); gene_name column used as symbol; duplicates summed. Whether values are raw integer counts: see quantiles.']
    finish(name, acc, 'Circadian misalignment (6 h and 12 h light phase advance) and liver regeneration after partial hepatectomy', 'GEO series GSE355191 (no paper read)', 'counts', 'liver', X, meta, 'control', notes,
           rawfiles(name), [ftp(acc, 'GSE355191_expression_count.xlsx'), ftp(acc, 'GSE355191_series_matrix.txt.gz', 'matrix')],
           dict(excluded='27 post-partial-hepatectomy samples'))


# ------------------------------------------------------------------ 6 GSE182931
def s6():
    acc, name = 'GSE182931', 'c602_GSE182931_islets'
    m, _ = read_series(f'{raw(name)}/GSE182931-GPL21103_series_matrix.txt.gz')
    d = pd.read_excel(f'{raw(name)}/GSE182931_RNAseq_CountMatrix_CON_CD_CDtRF.xlsx', index_col=0)
    tt = m['Sample_title'].str.extract(r'^(CON|CD|CD-tRF) CT(\d+)-(\d) \(RNA-seq\)$')
    assert tt.notna().all().all()
    cols = [f'{a} CT{b}-{c}' for a, b, c in zip(tt[0], tt[1], tt[2])]
    assert set(cols) == set(d.columns)
    D = d[cols]; D.columns = m.index
    X = collapse_cols(D.T, 'counts')
    armn = tt[0].map({'CON': 'control', 'CD': 'constant_light', 'CD-tRF': 'constant_light_trf'})
    light = tt[0].map({'CON': 'unstated', 'CD': 'LL', 'CD-tRF': 'LL'})
    meta = pd.DataFrame(dict(sample=m.index, animal='', tissue='pancreatic islets', zt=tt[1].astype(float).values, time_raw=('CT' + tt[1]).values, light=light.values, arm=armn.values,
                             age='', diet='', feeding=tt[0].map({'CON': 'unstated', 'CD': 'unstated (ad libitum assumed)', 'CD-tRF': '8 h time-restricted feeding'}).values, genotype='WT',
                             sex='', replicate=tt[2].values, batch=''))
    notes = ['Arms (GEO treatment): Control (CON); 8 weeks of constant light (CD = circadian disruption); 8 weeks of constant light + 8 h time-restricted feeding (CD-tRF). Islets collected at circadian time CT0...CT20 every 4 h, 2 samples per hour per arm (animal ids and whether each sample is a pool: not stated).',
             'zt = CT label (circadian time); for CD arms the mice were in constant light (LL) and CT is the time since the subjective start of the (former) day. For the control arm the record does not say whether mice were in LD or constant darkness at killing (light = unstated). Clock time of the 8 h feeding window, strain, sex and age: not in the GEO record (paper not read).',
             'Counts: GSE182931_RNAseq_CountMatrix_CON_CD_CDtRF.xlsx (featureCounts gene-level, mm10; the series text says TMM-CPM were computed in edgeR, but the deposited matrix holds integer-looking counts: see quantiles); gene symbols are the row ids. INS-1 832/13 cell samples (Dbp siRNA, GPL22396, 6 samples, rat) left out.']
    finish(name, acc, 'Circadian disruption (constant light) and time-restricted feeding in mouse pancreatic islets', 'GEO series GSE182931 (paper not read)', 'counts', 'pancreatic islets', X, meta, 'control', notes,
           rawfiles(name), [ftp(acc, 'GSE182931_RNAseq_CountMatrix_CON_CD_CDtRF.xlsx'), ftp(acc, 'GSE182931-GPL21103_series_matrix.txt.gz', 'matrix')], dict(excluded='INS-1 832/13 siRNA samples'))


# ------------------------------------------------------------------ 7 GSE75475
def agilent_symbols(path):
    t = open(path, errors='replace').read().split('!platform_table_begin\n')[1].split('\n!platform_table_end')[0]
    import io
    P = pd.read_csv(io.StringIO(t), sep='\t', dtype=str, usecols=['ID', 'CONTROL_TYPE', 'GENE_SYMBOL'], index_col=0)
    P = P[(P.CONTROL_TYPE.fillna('FALSE').str.upper() == 'FALSE')]
    return P.GENE_SYMBOL


def s7():
    """REJECTED: the deposited series matrix keeps 16795 of the probes (filtered); NPAS2, PER3, CRY1, BHLHE41 absent, so < 11 clock genes and finish() asserts. Kept for the record."""
    acc, name = 'GSE75475', 'c602_GSE75475_liver'
    m, t = read_series(f'{raw(name)}/GSE75475_series_matrix.txt.gz')
    sym = agilent_symbols(f'{raw(name)}/GPL13912.txt'); sym.index = sym.index.astype(str)
    t = t.copy(); t.index = t.index.astype(str); t = t.loc[t.index.intersection(sym.index)]
    t = t.assign(_s=sym.reindex(t.index).values).dropna(subset=['_s']); s = t.pop('_s')
    X = t.T; X.columns = s.values
    X = collapse_cols(X, 'log2')
    tt = m['Sample_title'].str.extract(r'Liver_(NS|CJ) Wt ZT(\d+) (\d+)wk_mouse(\d)')
    assert tt.notna().all().all()
    arm = tt[0].map({'NS': 'control', 'CJ': 'jetlag'}) + '_' + tt[2] + 'wk'
    meta = pd.DataFrame(dict(sample=m.index, animal='', tissue='liver', zt=tt[1].astype(float).values, time_raw='ZT' + tt[1], light='LD', arm=arm.values, age=(tt[2] + ' weeks').values,
                             diet='', feeding='', genotype='WT C57BL/6', sex='male', replicate=tt[3].values, batch=''))
    notes = ['Male C57BL/6 wild-type, single-housed; control (NS) = steady 12L:12D; chronic jet lag (CJ) from 4 weeks of age by transfer between two rooms whose light onset differs by 8 h (Room 1 light 6:00-18:00, Room 2 light 22:00-10:00), i.e. an 8-h shift; the record does not give the frequency of the transfers, the room at killing, or the days since the last shift. Livers collected at 12 and 30 weeks at ZT2, 10, 18 (ZT: lights on = ZT0, of the room/cycle at killing not stated for CJ mice: doubt).',
             'Per hour and arm: 2 mice at ZT2, 3 at ZT10 and ZT18 (animal ids = mouse number within group, not unique across groups). Arms mix nothing: age (12 or 30 weeks) x group.',
             'Agilent SurePrint G3 8x60K (GPL13912), one-colour; values as deposited (limma-normalised, log2, "batch effect removal" per the series text; 16795 probes in the series matrix); probes -> GENE_SYMBOL of GPL13912 platform table (control probes removed), highest-mean probe kept per symbol.']
    finish(name, acc, 'Chronic jet lag induces spontaneous hepatocellular carcinoma in wild-type mice (liver arrays at 12 and 30 weeks)', 'GEO series GSE75475 (Kettner et al. 2016 Cancer Cell is the paper for chronic jet lag HCC; accession not matched to the text here)', 'log2', 'liver', X, meta, 'control_12wk', notes,
           rawfiles(name), [ftp(acc, 'GSE75475_series_matrix.txt.gz', 'matrix'), 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13912&targ=self&form=text&view=full'], dict(control_arms=['control_12wk', 'control_30wk']))


# ------------------------------------------------------------------ 9 GSE280123
def colon_arm(raw_dir, fname, m, title_key, arm, extra):
    d = pd.read_csv(f'{raw_dir}/GSE280123_{fname}.tsv.gz', sep='\t', index_col=0)
    sub = m[m['Sample_title'].str.startswith(title_key)]
    tt = sub['Sample_title'].str.extract(r'ZT\s*(\d+) rep(\d)')
    cols = [f'ZT_{a}_REP_{b}' for a, b in zip(tt[0], tt[1])]
    assert len(sub) == 18 and set(cols) == set(d.columns), (fname, len(sub))
    D = d[cols]; D.columns = sub.index
    meta = pd.DataFrame(dict(sample=sub.index, animal='', tissue='colon', zt=tt[0].astype(float).values, time_raw=('ZT' + tt[0]).values, light='LD', arm=arm, replicate=tt[1].values, **extra))
    return D, meta


def s9():
    acc = 'GSE280123'; rb = raw('c602_GSE280123_colon_bmal1ko')
    m, _ = read_series(f'{rb}/GSE280123_series_matrix.txt.gz')
    ad = 'ad libitum normal chow'
    # bundle a
    parts = [colon_arm(rb, 'WT', m, 'wild type', 'control_wt', dict(genotype='wild type (control of the gut-specific Bmal1 KO; Cre-negative or other control not stated)', feeding=ad, diet='normal chow', age='8-12 weeks', sex='')),
             colon_arm(rb, 'Bmal_KO', m, 'Bmal1 knock out', 'gut_bmal1_ko', dict(genotype='gut-specific Bmal1 knock-out', feeding=ad, diet='normal chow', age='8-12 weeks', sex=''))]
    D = pd.concat([p[0] for p in parts], axis=1); meta = pd.concat([p[1] for p in parts])
    X = collapse_cols(D.T, 'tpm')
    notes = ['Gut-specific Bmal1 knock-out and its control ("wild type" series in GEO), 8-12 weeks old, ad libitum normal chow, 12L:12D, colon harvested every 4 h at ZT0-ZT20, n=3 per hour per group (record). Sex, the exact control genotype, light schedule details and animal ids are not in the record. The MR knock-out series of the same accession is not part of this bundle.',
             'The GEO "wild type" series (a different cohort from the 8-week-old male C57BL/6 mice of bundle b) is taken as the control of the KO by position in the record (both ad libitum chow); not verified in the paper (not read). This bundle is a genotype (clock-gene) contrast, not a disturbed-day contrast; kept per the brief.',
             'Values: Cufflinks FPKM from the per-arm supplementary tsv (mm10, TopHat/Cufflinks), gene_id = symbol; mapping of columns ZT_k_REP_r to GSMs through titles (one GSM title has a typo "wild typeZT8", handled).']
    finish('c602_GSE280123_colon_bmal1ko', acc, 'Circadian transcriptome of the colon: gut Bmal1 knock-out, MR knock-out and time-restricted salt diets', 'GEO series GSE280123 (paper not read)', 'tpm', 'colon', X, meta, 'control_wt', notes,
           rawfiles('c602_GSE280123_colon_bmal1ko')[:0] + [f'{rb}/GSE280123_{f}.tsv.gz' for f in ('WT', 'Bmal_KO')] + [f'{rb}/GSE280123_series_matrix.txt.gz'],
           [ftp(acc, f'GSE280123_{f}.tsv.gz') for f in ('WT', 'Bmal_KO')] + [ftp(acc, 'GSE280123_series_matrix.txt.gz', 'matrix')])
    # bundle b
    nb = 'c602_GSE280123_colon_salt'; rb2 = raw(nb); os.makedirs(rb2, exist_ok=True)
    import shutil
    names = ['low_salt_day_fed', 'low_salt_night_fed', 'high_salt_day_fed', 'high_salt_night_fed']
    for f in names: shutil.copy(f'{rb}/GSE280123_{f}.tsv.gz', rb2)
    shutil.copy(f'{rb}/GSE280123_series_matrix.txt.gz', rb2)
    parts = [colon_arm(rb2, f, m, f.replace('_', ' ').replace(' fed', ' fed'), f.replace('_fed', ''),
                       dict(genotype='wild type C57BL/6', feeding=f.replace('_', ' ').replace('salt', 'salt diet') + ' (time-restricted)', diet=f.split('_')[0] + ' salt', age='8 weeks at start', sex='male')) for f in names]
    D = pd.concat([p[0] for p in parts], axis=1); meta = pd.concat([p[1] for p in parts])
    X = collapse_cols(D.T, 'tpm')
    notes = ['Wild-type 8-week-old male C57BL/6 mice on time-restricted feeding (TRF) of a low- or high-salt diet, fed during the day or during the night (arms low_salt_day, low_salt_night, high_salt_day, high_salt_night), 12L:12D (record); colon harvested every 4 h ZT0-ZT20, n=3 per hour per arm. Duration of TRF before harvest, the clock hours of the feeding windows and the number of days since a change are not in the record (paper not read).',
             'No ad libitum wild-type arm belongs to this cohort; control_arm = low_salt_night (night feeding on low salt is the nearest to the normal schedule: assumption, not stated in the record). Day-fed arms are the disturbed-day arms (feeding in the rest phase).',
             'Values: Cufflinks FPKM (mm10), gene_id = symbol; per-arm supplementary tsv mapped to GSMs by title.']
    finish(nb, acc, 'Circadian transcriptome of the colon: time-restricted low- and high-salt feeding (wild type)', 'GEO series GSE280123 (paper not read)', 'tpm', 'colon', X, meta, 'low_salt_night', notes,
           [f'{rb2}/GSE280123_{f}.tsv.gz' for f in names] + [f'{rb2}/GSE280123_series_matrix.txt.gz'], [ftp(acc, f'GSE280123_{f}.tsv.gz') for f in names] + [ftp(acc, 'GSE280123_series_matrix.txt.gz', 'matrix')])


# ------------------------------------------------------------------ 10 GSE308276
def s10():
    acc, name = 'GSE308276', 'c602_GSE308276_gastroc'
    m, _ = read_series(f'{raw(name)}/GSE308276_series_matrix.txt.gz')
    d = pd.read_excel(f'{raw(name)}/GSE308276_FPKM_mus_from_WT_and_Bmal1LKO_6tp.xlsx', index_col=0)
    tt = m['Sample_title'].str.extract(r'^(WT|Bmal1hep-/-) ZT(\d+) biological replicate (\d)$'); assert tt.notna().all().all()
    cols = {}
    for c in d.columns:
        mm = re.fullmatch(r'B\d+: (WT|KO)_ZT(\d+)_REP(\d)', c); cols[(('WT' if mm[1] == 'WT' else 'Bmal1hep-/-'), mm[2], mm[3])] = c
    sel = [cols[(a, b, c)] for a, b, c in zip(tt[0], tt[1], tt[2])]
    # cross-check library names B1..B36 against the GEO description
    lib = m['Sample_description'].str.replace('Library name: ', '', regex=False).values
    assert [c.split(':')[0] for c in sel] == list(lib), 'library names differ'
    D = d[sel]; D.columns = m.index
    X = collapse_cols(D.T, 'tpm')
    meta = pd.DataFrame(dict(sample=m.index, animal='', tissue='gastrocnemius', zt=tt[1].astype(float).values, time_raw=('ZT' + tt[1]).values, light='LD',
                             arm=tt[0].map({'WT': 'control_wt', 'Bmal1hep-/-': 'liver_bmal1_ko'}).values, age='', diet='', feeding='', genotype=tt[0].map({'WT': 'wild type', 'Bmal1hep-/-': 'hepatocyte-specific Bmal1 KO'}).values,
                             sex='', replicate=tt[2].values, batch=''))
    notes = ['Gastrocnemius of wild-type and hepatocyte-specific Bmal1 knock-out (Bmal1 hep-/-) mice harvested at six diurnal time points ZT0...ZT20, 3 biological replicates per hour and genotype (record). Light/feeding schedule, age, sex: not in the record (paper not read). Genotype (clock-gene) contrast, not a shifted-day contrast.',
             'Values: FPKM supplementary xlsx (STAR to mm10 per the record, assembly GRCm39 in the same record: inconsistent), GeneSym = symbol; library names B1-B36 cross-checked with the GEO description field.']
    finish(name, acc, 'Liver clock controls skeletal muscle transcript rhythms (gastrocnemius of WT and Bmal1 hep-/- mice)', 'GEO series GSE308276 (paper not read)', 'tpm', 'gastrocnemius', X, meta, 'control_wt', notes,
           rawfiles(name), [ftp(acc, 'GSE308276_FPKM_mus_from_WT_and_Bmal1LKO_6tp.xlsx'), ftp(acc, 'GSE308276_series_matrix.txt.gz', 'matrix')])


# ------------------------------------------------------------------ 11 GSE212079
def ens2sym_human():
    t = pd.read_csv('/mnt/max8tb/data/CoPhaser_data/cancer_circadian/reference/Homo_sapiens.gene_info.gz', sep='\t', usecols=[2, 5], dtype=str)
    out = {}
    for sy, x in zip(t.iloc[:, 0], t.iloc[:, 1]):
        mm = re.search(r'Ensembl:(ENSG\d+)', str(x))
        if mm: out[mm.group(1)] = sy
    return out


def s11():
    acc = 'GSE212079'; rb = raw('c602_GSE212079_muscle')
    m, _ = read_series(f'{rb}/GSE212079_series_matrix.txt.gz')
    m = m.assign(tissue=m['ch:tissue'], tt=m['Sample_title'])
    # column key per GSM
    def key(r):
        t = r.tt
        mm = re.fullmatch(r'(HU|MU)_liver_[Zz][Tt](\d+)_(\d)_S\d+', t)
        if mm: return ('liver', f'{mm[1]}_ZT{int(mm[2]):02d}_{mm[3]}', mm[1])
        mm = re.fullmatch(r'(HU|MU)_ZT(\d+)_(\d)_MUSCLE', t)
        if mm: return ('muscle', t, mm[1])
        return (None, None, None)
    k = m.apply(key, axis=1, result_type='expand'); k.columns = ['org', 'col', 'grp']
    chk = m['ch:treatment'].map({'liver humanized': 'HU', 'control liver muranized': 'MU'})
    ok = k.grp.notna() & (k.grp == chk)
    assert (k.grp[k.org.notna()] == chk[k.org.notna()]).all(), 'title prefix and treatment characteristic disagree'
    for org, fn, bname in [('liver', 'GSE212079_Liver_raw_count.tsv.gz', None), ('muscle', 'GSE212079_Muscle_SCN_ARC_raw_count.tsv.gz', None)]:
        pass
    def meta_for(sub, tissue):
        tm = sub.tt.str.extract(r'[Zz][Tt](\d+)')[0].astype(float)
        a = sub.grp.map({'HU': 'humanized_liver', 'MU': 'murinized_control'})
        return pd.DataFrame(dict(sample=sub.index, animal='', tissue=tissue, zt=tm.values, time_raw=('ZT' + tm.astype(int).astype(str)).values, light='LD', arm=a.values,
                                 age='10 weeks at start', diet='Pico Lab High Energy 5LJ5, assumed ad libitum', feeding='not stated', genotype='FRGN (Fah-/-, Rag2-/-, Il2rg-/-, NOD) chimera', sex='male',
                                 replicate=sub.tt.str.extract(r'_(\d)(?:_S\d+|_MUSCLE)$')[0].values, batch=''))
    base = ['FRGN mice (Fah-/-, Rag2-/-, Il2rg-/-, NOD) at 10 weeks, males, liver repopulated with human (HU, >70% human albumin criterion) or murine (MU) hepatocytes; sampled every 4 h (ZT2, 6, 10, 14, 18, 22; 2-3 animals per hour). Not in the record: light schedule other than the ZT label, feeding schedule at sampling (the paper reports day-feeding experiments, not read), days since NTBC cycling. zt = ZT label.',
            'Arm humanized_liver = Hu-FRGN; murinized_control = Mu-FRGN (the "control liver muranized" of the record). The contrast is the species of the liver (chimerism), not a shifted day; kept per the brief. Raw unique-read counts for mouse and human genes mapped to a chimeric genome.']
    # liver
    L = k[(k.org == 'liver')]
    d = pd.read_csv(f'{rb}/GSE212079_Liver_raw_count.tsv.gz', sep='\t', index_col=0)
    assert set(L.col) == set(d.columns), (set(L.col) ^ set(d.columns))
    Dl = d[L.col.tolist()]; Dl.columns = L.index
    mo = Dl[Dl.index.str.startswith('ENSMUSG')]; hu = Dl[Dl.index.str.startswith('ENSG')]
    e = ens2sym(); mo = mo.copy(); mo.index = mo.index.map(e); mo = mo[mo.index.notna()]
    h = ens2sym_human(); hu = hu.copy(); hu.index = hu.index.map(h); hu = hu[hu.index.notna()]
    sub = m.loc[L.index].assign(grp=L.grp)
    ml = meta_for(sub, 'liver')
    ml['sex'] = 'male'
    nm = 'c602_GSE212079_liver_mouse'; os.makedirs(raw(nm), exist_ok=True)
    import shutil
    for f in ('GSE212079_Liver_raw_count.tsv.gz', 'GSE212079_series_matrix.txt.gz'): shutil.copy(f'{rb}/{f}', raw(nm))
    finish(nm, acc, 'Humanised-liver chimeric mice: mouse genes in liver', 'GEO series GSE212079 (paper not read)', 'counts', 'liver (mouse genes)', collapse_cols(mo.T, 'counts'), ml, 'murinized_control',
           base + ['Mouse genes (ENSMUSG ids -> symbols with NCBI gene_info Ensembl xrefs; duplicates summed) of the liver of both chimeras (mostly non-hepatocyte mouse cells in HU mice).'],
           [f'{raw(nm)}/GSE212079_Liver_raw_count.tsv.gz', f'{raw(nm)}/GSE212079_series_matrix.txt.gz'], [ftp(acc, 'GSE212079_Liver_raw_count.tsv.gz'), ftp(acc, 'GSE212079_series_matrix.txt.gz', 'matrix')])
    # human genes only in HU samples
    hs = L.index[L.grp == 'HU']
    nh = 'c602_GSE212079_liver_human'; os.makedirs(raw(nh), exist_ok=True)
    for f in ('GSE212079_Liver_raw_count.tsv.gz', 'GSE212079_series_matrix.txt.gz'): shutil.copy(f'{rb}/{f}', raw(nh))
    mh = meta_for(m.loc[hs].assign(grp='HU'), 'liver'); mh['sex'] = 'male'
    finish(nh, acc, 'Humanised-liver chimeric mice: human genes in liver', 'GEO series GSE212079 (paper not read)', 'counts', 'liver (human hepatocyte genes)', collapse_cols(hu.loc[:, hs].T, 'counts'), mh, 'humanized_liver',
           base + ['Human genes (ENSG ids -> symbols with NCBI Homo_sapiens gene_info Ensembl xrefs; duplicates summed) of the HU (humanised) livers only; MU livers carry no human reads and are left out, so there is a single arm. Human symbols upper case.'],
           [f'{raw(nh)}/GSE212079_Liver_raw_count.tsv.gz', f'{raw(nh)}/GSE212079_series_matrix.txt.gz'], [ftp(acc, 'GSE212079_Liver_raw_count.tsv.gz'), ftp(acc, 'GSE212079_series_matrix.txt.gz', 'matrix')])
    # muscle
    M = k[(k.org == 'muscle')]
    d = pd.read_csv(f'{rb}/GSE212079_Muscle_SCN_ARC_raw_count.tsv.gz', sep='\t', index_col=0)
    assert set(M.col) <= set(d.columns), (set(M.col) - set(d.columns))
    Dm = d[M.col.tolist()]; Dm.columns = M.index
    sub = m.loc[M.index].assign(grp=M.grp)
    nmu = 'c602_GSE212079_muscle'
    finish(nmu, acc, 'Humanised-liver chimeric mice: skeletal muscle', 'GEO series GSE212079 (paper not read)', 'counts', 'skeletal muscle', mat_symbols(Dm, 'counts'), meta_for(sub, 'skeletal muscle'), 'murinized_control',
           base + ['Muscle samples (title suffix _MUSCLE) of the combined Muscle/SCN/ARC count file; mouse genes (ENSMUSG). SCN and ARC samples of the accession are not bundled (not in the brief).'],
           [f'{rb}/GSE212079_Muscle_SCN_ARC_raw_count.tsv.gz', f'{rb}/GSE212079_series_matrix.txt.gz'], [ftp(acc, 'GSE212079_Muscle_SCN_ARC_raw_count.tsv.gz'), ftp(acc, 'GSE212079_series_matrix.txt.gz', 'matrix')])


SERIES = {k[1:]: v for k, v in dict(globals()).items() if re.fullmatch(r's\d+', k)}

if __name__ == '__main__':
    for k in sys.argv[1:]:
        print('#### series', k); SERIES[k]()
