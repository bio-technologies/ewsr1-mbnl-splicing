import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test NL2 (rule in the work log, 29/11/2026): expression from the authors' counts (GSE263504, featureCounts) -> study2024/expression.log, study2024/expression.csv,
# study2024/counts.tsv.gz and study2024/samples.tsv (for DESeq2: Rscript recent_studies_deseq2.R nl2)
import sys, re, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 220)
H = pd.read_csv(DATI + 'geo/hgnc.tsv', sep='\t', usecols=['symbol', 'ensembl_gene_id'], dtype=str).dropna(); E2S = dict(zip(H.ensembl_gene_id, H.symbol))
X = pd.read_csv(DATI + 'geo/gse263504/GSE263504_raw_counts_ef1.txt.gz', sep='\t', comment='#')
col = [c for c in X.columns if c.endswith('Aligned.sortedByCoord.out.bam')]
M = X[col].copy(); M.columns = [c.replace('Aligned.sortedByCoord.out.bam', '') for c in col]; M['sym'] = X.Geneid.str.split('.').str[0].map(E2S); M = M.dropna(subset=['sym']).groupby('sym').sum()
C = pd.DataFrame({'sample_alias': M.columns}); C['linea'] = C.sample_alias.str.extract(r'^(EW8|TC71)')[0]; C['lato'] = np.where(C.sample_alias.str.contains('siEF'), 'spento', 'acceso')
print('campioni:', C.groupby(['linea', 'lato']).sample_alias.apply(list).to_dict()); print('conteggi sui geni per campione (milioni):', [round(t / 1e6, 1) for t in M.sum()])
M.astype(int).to_csv(RADICE + 'study2024/counts.tsv.gz', sep='\t'); C.to_csv(RADICE + 'study2024/samples.tsv', sep='\t', index=False)
DIV = ['MKI67', 'CCNB1', 'PLK1', 'CDC20', 'AURKA']; righe = []
for lin, g in C.groupby('linea', sort=False):
    a = g[g.lato == 'spento'].sample_alias.tolist(); b = g[g.lato == 'acceso'].sample_alias.tolist()
    sa, sb = M[a].sum(axis=1), M[b].sum(axis=1); ca, cb = sa / sa.sum() * 1e6, sb / sb.sum() * 1e6
    d = lambda s: float(np.log2((ca.get(s, 0) + 1) / (cb.get(s, 0) + 1)))
    righe.append(dict(linea=lin, n=f'{len(a)} contro {len(b)}', NR0B1=d('NR0B1'), NKX2_2=d('NKX2-2'), FLI1=d('FLI1'), MBNL1=d('MBNL1'), MBNL2=d('MBNL2'), MBNL3=d('MBNL3'),
                      divisione=float(np.mean([d(s) for s in DIV])), MBNL1_cpm=float(cb.get('MBNL1', 0)), MBNL2_cpm=float(cb.get('MBNL2', 0))))
R = pd.DataFrame(righe); R.round(4).to_csv(RADICE + 'study2024/expression.csv', index=False); print(R.round(2).to_string(index=False))
