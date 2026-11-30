import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Inducible-degradation EWS-FLI1 (GSE291060): dose, time, recovery. Rule in the work log.
import sys, re, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + 'degron/'
X = pd.read_csv(D + 'GSE291060_salmon.merged.gene_counts.tsv.gz', sep='\t')
ENS = {'ENSG00000139793': 'MBNL2', 'ENSG00000152601': 'MBNL1', 'ENSG00000169297': 'NR0B1', 'ENSG00000125820': 'NKX2-2', 'ENSG00000113083': 'LOX', 'ENSG00000146674': 'IGFBP3', 'ENSG00000076770': 'MBNL3', 'ENSG00000100320': 'RBFOX2'}
X = X.set_index(X.columns[0]); X.index = [ENS.get(i.split('.')[0], i) for i in X.index]
L = np.log2(X / X.sum(0) * 1e6 + 1)
rx = re.compile(r'^(A2\.2|B3\.1)_(24h|\d+day)_([\d.]+)nM_dTAG(?:_(\d)day_washout)?_rep(\d)$')
R = []
for c in L.columns:
    m = rx.match(c)
    if m: R.append((c, m[1], m[2], float(m[3]), int(m[4] or 0)))
S = pd.DataFrame(R, columns=['col', 'clone', 'durata', 'dose', 'lav']).set_index('col')
G = ['MBNL2', 'MBNL1', 'NR0B1', 'NKX2-2', 'LOX', 'IGFBP3', 'MBNL3', 'RBFOX2']
print('geni presenti', [g for g in G if g in L.index])
M = L.loc[[g for g in G if g in L.index], S.index].T.join(S).groupby(['clone', 'durata', 'lav', 'dose']).mean()
es = {}
for (cl, du, lav), t in M.groupby(level=[0, 1, 2]):
    t = t.droplevel([0, 1, 2]).sort_index(); e = t - t.loc[0.0]
    k = f'{cl} {du} lavaggio{lav}'
    rho = stats.spearmanr(e.index, e['MBNL2'])[0]
    es[k] = {'MBNL2_150': float(e.loc[150.0, 'MBNL2']), 'MBNL1_150': float(e.loc[150.0, 'MBNL1']), 'rho_dose_MBNL2': float(rho),
             'NR0B1_150': float(e.loc[150.0, 'NR0B1']), 'NKX2-2_150': float(e.loc[150.0, 'NKX2-2']), 'LOX_150': float(e.loc[150.0, 'LOX']), 'IGFBP3_150': float(e.loc[150.0, 'IGFBP3']),
             'MBNL2_per_dose': {str(d): round(float(v), 2) for d, v in e['MBNL2'].items()}, 'MBNL2_cpm_log2_dose0': float(t.loc[0.0, 'MBNL2'])}
    print(k, {a: (round(b, 2) if isinstance(b, float) else b) for a, b in es[k].items()})
json.dump(es, open(D + 'result.json', 'w'), indent=1)
