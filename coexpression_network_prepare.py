import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test CI (rule in the work log, 29/11/2026): matrix for corto on Ewing cells in culture with the fusion untouched
# (same selection as test AR2 in archs4_ewing_lines.py). log2(CPM+1) centered within the study; genes with median CPM >= 5. -> screens/coexpression_matrix.tsv.gz
import json, numpy as np, pandas as pd
A = RADICE + 'archs4_lines/'; M = pd.read_csv(A + 'ewing_meta.tsv', sep='\t')
X = np.load(A + 'ewing_counts.npy'); sym = np.array(open(A + 'genes.txt').read().split('\n')); tot = X.sum(1)
ok = tot >= 5e6; M = M[ok].reset_index(drop=True); X = X[ok]; L = np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1)
txt = (M.title.astype(str) + ' | ' + M.source_name_ch1.astype(str) + ' | ' + M.characteristics_ch1.astype(str))
noti = set(pd.read_csv(RADICE + 'ewing14/samples.tsv', sep='\t').gsm); st_noti = set(M.series_id[M.geo_accession.isin(noti)])
toc = txt.str.contains(r'EWS|FLI1|\bEF\b|shEF|siEF|iEF|EWSR1|\bERG\b|dTAG|degron|E/F', case=False, regex=True)
st_toc = set(M.series_id[toc]) | st_noti
n = M.groupby('series_id').size(); k = M.series_id.isin(n[n >= 6].index).values & ~M.series_id.isin(st_toc).values
L = L[k]; st = M.series_id.values[k]
espr = np.median(L, 0) >= np.log2(6)
# genes with the same symbol: the first is kept (as in archs4_ewing_lines.py, which uses the last index: here the ambiguity is removed by discarding duplicates)
s, c = np.unique(sym, return_counts=True); dop = set(s[c > 1])
tieni = np.array([espr[i] and sym[i] not in dop and sym[i] != '' for i in range(len(sym))])
Lc = L[:, tieni] - pd.DataFrame(L[:, tieni]).groupby(st).transform('mean').values
D = pd.DataFrame(Lc.T, index=sym[tieni], columns=M.geo_accession.values[k]); D.round(4).to_csv(RADICE + 'screens/coexpression_matrix.tsv.gz', sep='\t', compression='gzip')
pd.DataFrame({'gene': sym[tieni], 'livello': np.median(L[:, tieni], 0)}).to_csv(RADICE + 'screens/coexpression_level.tsv', sep='\t', index=False)
print('campioni', int(k.sum()), '| studi', len(set(st)), '| geni', int(tieni.sum()), '| MBNL1', 'MBNL1' in set(D.index), '| MBNL2', 'MBNL2' in set(D.index))
