import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Sums the counts per patient (GSE318841). Rule in the work log.
import sys, glob, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''
_t = D + 'stjude/GSE318841_RAW.tar'
if not glob.glob(D + 'stjude/GSM*.genes.counts.gz') and _os.path.isfile(_t):      # the sample files are inside the GEO archive: extracted here, next to it
    import tarfile
    with tarfile.open(_t) as _a:
        for _m in _a.getmembers():
            if _m.isfile() and _os.path.basename(_m.name) == _m.name: _a.extract(_m, D + 'stjude/', filter='data')
m = pd.read_csv(D + 'pdx_models.tsv', sep='\t')
pref = {'EWS': 'SJEWS', 'RMS': 'SJRHB', 'OST': 'SJOS', 'NBL': 'SJNBL', 'WT': 'SJWLM', 'RBL': 'SJRB'}
print(m.groupby('cell type').paz.apply(lambda s: sorted(set(s.str.extract(r'^(SJ[A-Z]+)')[0]))).to_string())
C = {}; sym = None
for _, r in m.iterrows():
    f = glob.glob(D + 'stjude/' + r.file)
    if not f: print('manca', r.file); continue
    t = pd.read_csv(f[0], sep='\t')
    if sym is None: sym = t.set_index('geneID').geneSymbol
    C[r.gsm] = t.set_index('geneID')['count']
C = pd.DataFrame(C).fillna(0)
m = m[m.gsm.isin(C.columns)]
for tis in ['Tumor', 'Cells']:
    s = m[m.tissue == tis]
    P = pd.DataFrame({f'{p}|{ct}': C[g.gsm].sum(1) for (p, ct), g in s.groupby(['paz', 'cell type'])}).round().astype(int)
    P.insert(0, 'symbol', sym.reindex(P.index)); P.to_csv(D + f'stjude/paz_{tis}.tsv', sep='\t')
    print(tis, P.shape, pd.Series([c.split('|')[1] for c in P.columns[1:]]).value_counts().to_dict())
