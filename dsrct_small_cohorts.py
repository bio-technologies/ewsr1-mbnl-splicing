import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test V, small replication (R16): fusion gene activity versus MBNL1 in other DSRCT tumors from patients (Treehouse 8, St. Jude Cloud 8).
# Rule in the work log (19/11/2026, 00:42). usage: python dsrct_small_cohorts.py
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''; F = json.load(open(D + 'dsrct_tumors/signature_v.json')); J = json.load(open(D + 'stjude_cloud/signature_h.json')); ACC = F['accesi']; STR = J['stroma']; rk = stats.rankdata
def zmedia(M, g):
    g = [x for x in g if x in M.columns and M[x].std() > 0]; return ((M[g] - M[g].mean()) / M[g].std()).mean(axis=1), len(g)
def res(v, c):
    Z = np.column_stack([np.ones(len(v)), rk(c)]); r = rk(v); return r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]
coorti = {}
T = pd.read_csv(D + 'treehouse/dsrct_all_genes.tsv', sep='\t', index_col=0); T = T[~T.index.duplicated()]
don = pd.Series(T.columns.str.replace(r'_S\d+$', '', regex=True), index=T.columns); keep = don.sort_index().drop_duplicates().index; coorti['Treehouse'] = T[keep].T
C = pd.read_csv(D + 'stjude_cloud/dsrct_counts.tsv', sep='\t', index_col=0); info = pd.read_csv(D + 'stjude_cloud/dsrct_info.tsv', sep='\t'); s = list(info[info.gruppo == 'DSRCT']['sample'])
C = C[s]; C = C.groupby(level=0).sum(); coorti['St. Jude Cloud'] = np.log2(C / C.sum() * 1e6 + 1).T
zs = []; ws = []; out = {}
for nome, M in coorti.items():
    M = M.loc[:, M.std() > 0]; a, n1 = zmedia(M, ACC); st, n2 = zmedia(M, STR); assert n1 >= .8 * len(ACC), n1
    r = float(np.corrcoef(res(M['MBNL1'].values, st.values), res(a.values, st.values))[0, 1]); rs = float(stats.spearmanr(M['MBNL1'], a)[0]); n = len(M)
    print(f'{nome}: tumori {n} | geni {n1}/{len(ACC)} | attività contro MBNL1: parziale (cellule normali ferme) {r:+.3f} | semplice {rs:+.3f} | attività contro cellule normali {stats.spearmanr(a, st)[0]:+.2f}')
    zs.append(np.arctanh(r)); ws.append(n - 4); out[nome] = dict(n=n, parziale=r, semplice=rs)
zs = np.array(zs); ws = np.array(ws); zu = float((zs * ws).sum() / ws.sum()); Z = zu * np.sqrt(ws.sum()); p = float(stats.norm.cdf(Z))
print(f'unite: r {np.tanh(zu):+.3f} | Z {Z:+.2f} | p a una coda {p:.4f} ->', 'REPLICATA' if (zu < 0 and p < .05) else 'NON REPLICATA')
out['unite'] = dict(r=float(np.tanh(zu)), Z=float(Z), p=p, replicata=bool(zu < 0 and p < .05)); json.dump(out, open(D + 'dsrct_tumors/result_v_r16.json', 'w'), indent=1)
