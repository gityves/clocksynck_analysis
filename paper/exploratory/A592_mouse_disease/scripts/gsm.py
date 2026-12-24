"""Helpers: parse a GEO series_matrix (metadata + optional table) from a local file."""
import gzip, io, csv, collections
import pandas as pd

def read_series(path):
    meta = collections.OrderedDict(); rows=[]; table=None; inT=False
    with gzip.open(path,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                inT=True; table=[]; continue
            if line.startswith('!series_matrix_table_end'): inT=False; continue
            if inT: table.append(line); continue
            if line.startswith('!Sample_'):
                p=next(csv.reader([line.rstrip('\n')],delimiter='\t',quotechar='"'))
                k=p[0][1:]; v=p[1:]
                if k=='Sample_characteristics_ch1':
                    key=v[0].split(':')[0].strip() if v and ':' in v[0] else 'char'
                    k='ch:'+key; v=[x.split(':',1)[1].strip() if ':' in x else x for x in v]
                base=k; i=2
                while k in meta: k=f'{base}#{i}'; i+=1
                meta[k]=v
    m=pd.DataFrame(meta)
    m.index=m['Sample_geo_accession']
    tab=None
    if table:
        tab=pd.read_csv(io.StringIO(''.join(table)),sep='\t',index_col=0)
    return m,tab
