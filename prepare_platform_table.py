import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# From the GEO annotation file of a platform (GPLxxx.annot.gz, downloaded as it is: see reproduce/data.tsv, group geo) makes the two-column
# table probe -> gene symbol read by the survival programs (dati/geo/gpl/GPLxxx.tsv). Probes with more than one gene or with no gene
# get an empty symbol. usage: python prepare_platform_table.py [GPL570] [output file]
import sys, io, gzip, numpy as np, pandas as pd
gpl = sys.argv[1] if len(sys.argv) > 1 else 'GPL570'
P = DATI + 'geo/gpl/'; out = sys.argv[2] if len(sys.argv) > 2 else P + gpl + '.tsv'
txt = gzip.open(P + gpl + '.annot.gz', 'rb').read().decode('utf-8', 'replace')
a = txt.find('!platform_table_begin'); b = txt.find('!platform_table_end')
tab = pd.read_csv(io.StringIO(txt[txt.index('\n', a) + 1:b]), sep='\t', dtype=str, keep_default_na=False, on_bad_lines='skip')
cols = {c.lower(): c for c in tab.columns}; col = cols['gene symbol']
v = tab[col].astype(str).str.strip()
v = np.where(v.str.contains(r'///|,|;| ', regex=True) | (v == '---'), '', v)
pd.DataFrame({'id': tab[tab.columns[0]].values, 'sym': v}).to_csv(out, sep='\t', index=False)
print(gpl, 'probes', len(tab), '| with one gene symbol', int((v != '').sum()), '->', out)
