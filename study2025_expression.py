import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test NL (rule in the work log, 29/11/2026): expression from the authors' counts (GSE293629, STAR ReadsPerGene) -> study2025/expression.log, study2025/expression.csv
import sys, gzip, glob, re, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 220)
H = pd.read_csv(DATI + 'geo/hgnc.tsv', sep='\t', usecols=['symbol', 'ensembl_gene_id'], dtype=str).dropna()
E2S = dict(zip(H.ensembl_gene_id, H.symbol))
C = pd.read_csv(RADICE + 'study2025/runs.tsv', sep='\t')
_d = DATI + 'geo/gse293629/'; _t = _d + 'GSE293629_RAW.tar'
if not glob.glob(_d + 'GSM*ReadsPerGene.out.tab.gz') and _os.path.isfile(_t):      # the 24 sample files are inside the GEO archive: extracted here, next to it
    import tarfile
    with tarfile.open(_t) as _a:
        for _m in _a.getmembers():
            if _m.isfile() and _os.path.basename(_m.name) == _m.name: _a.extract(_m, _d, filter='data')
cnt = {}; info = []
for f in sorted(glob.glob(DATI + 'geo/gse293629/GSM*ReadsPerGene.out.tab.gz')):
    gsm = _os.path.basename(f).split('_')[0]
    x = pd.read_csv(f, sep='\t', header=None, names=['id', 'u', 's1', 's2'])
    g = x[~x.id.str.startswith('N_')]; tot = g[['u', 's1', 's2']].sum()
    col = 's2' if tot.s2 >= tot.s1 else 's1'
    if max(tot.s1, tot.s2) < 0.7 * tot.u: col = 'u'
    info.append((gsm, col, int(tot[col])))
    cnt[gsm] = pd.Series(g[col].values, index=g.id.str.split('.').str[0].values)
M = pd.DataFrame(cnt); M['sym'] = M.index.map(E2S); M = M.dropna(subset=['sym']).groupby('sym').sum()
print('colonna di filamento usata:', sorted({c for _, c, _ in info}), '| conteggi sui geni per campione (milioni):', [round(t / 1e6, 1) for _, _, t in info])
C['linea'] = C.sample_title.str.extract(r'^(CHLA-10|RD-ES|SK-N-MC|MHH|TC-71)')[0]
C['lato'] = np.where(C.sample_title.str.contains('KD|siEF1'), 'spento', 'acceso')
# for DESeq2 (recent_studies_deseq2.R): counts per gene and groups
M.astype(int).to_csv(RADICE + 'study2025/counts.tsv.gz', sep='\t'); C[['sample_alias', 'linea', 'lato']].to_csv(RADICE + 'study2025/samples.tsv', sep='\t', index=False)
DIV = ['MKI67', 'CCNB1', 'PLK1', 'CDC20', 'AURKA']
righe = []
for lin, g in C.groupby('linea', sort=False):
    a = g[g.lato == 'spento'].sample_alias.tolist(); b = g[g.lato == 'acceso'].sample_alias.tolist()
    sa, sb = M[a].sum(axis=1), M[b].sum(axis=1); ca, cb = sa / sa.sum() * 1e6, sb / sb.sum() * 1e6
    d = lambda s: float(np.log2((ca.get(s, 0) + 1) / (cb.get(s, 0) + 1)))
    righe.append(dict(linea=lin, n=f'{len(a)} contro {len(b)}', NR0B1=d('NR0B1'), NKX2_2=d('NKX2-2'), FLI1=d('FLI1'), MBNL1=d('MBNL1'), MBNL2=d('MBNL2'), MBNL3=d('MBNL3'),
                      divisione=float(np.mean([d(s) for s in DIV])), MBNL1_cpm=float(cb.get('MBNL1', 0)), MBNL2_cpm=float(cb.get('MBNL2', 0))))
R = pd.DataFrame(righe); R.round(4).to_csv(RADICE + 'study2025/expression.csv', index=False); print(R.round(2).to_string(index=False))
