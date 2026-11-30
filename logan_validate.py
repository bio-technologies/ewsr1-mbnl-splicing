import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
import sys, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
import logan_psi as L
D = RADICE + ''
M = pd.read_parquet(D + 'meta.parquet'); INC = np.load(D + 'signature_inc.npy'); SK = np.load(D + 'signature_sk.npy'); P = pd.read_csv(D + 'signature_panel.csv'); seg = P.segno.values
m = M[M.study.isin(['SRP068014', 'SRP074429'])].copy(); m['pos'] = [list(M.rail_id.values).index(r) for r in m.rail_id]
with ThreadPoolExecutor(3) as ex: R = list(ex.map(L.quantifica, m.external_id))
a = []; b = []
for (i, r), q in zip(m.iterrows(), R):
    for n in range(len(P)):
        ts = INC[n, r.pos] + SK[n, r.pos]; li, ls = q[str(n)]
        if ts >= 15 and li + ls >= 3: a.append(INC[n, r.pos] / ts); b.append(li / (li + ls))
print('coppie evento-campione confrontabili:', len(a), '| Pearson', round(stats.pearsonr(a, b)[0], 3), '| Spearman', round(stats.spearmanr(a, b)[0], 3), '| scarto assoluto mediano', round(float(np.median(np.abs(np.array(a) - np.array(b)))), 3))
def T_logan(runs_t, runs_c, soglia=10):
    ti = np.zeros(len(P)); ts = np.zeros(len(P)); ci = np.zeros(len(P)); cs = np.zeros(len(P))
    for run in runs_t:
        q = L.quantifica(run)
        for n in range(len(P)): ti[n] += q[str(n)][0]; ts[n] += q[str(n)][1]
    for run in runs_c:
        q = L.quantifica(run)
        for n in range(len(P)): ci[n] += q[str(n)][0]; cs[n] += q[str(n)][1]
    ok = (ti + ts >= soglia) & (ci + cs >= soglia); d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]
    r = np.abs(P.dKD.values[ok]) * seg[ok]
    return int(ok.sum()), float(o.mean() / (o.std(ddof=1) / np.sqrt(len(o)))), float((d * r).sum() / (r ** 2).sum())
g = lambda st, pat: list(m[(m.study == st) & m.sample_title.str.contains(pat)].external_id)
for nome, t, c, rif in (('MBNL1 spento, shRNA 1 (MDA-MB-231)', g('SRP068014', 'shMBNL1-1'), g('SRP068014', 'shCTRL'), 'Snaptron T=+4,0 S=+1,02'),
                        ('MBNL1 spento, shRNA 2', g('SRP068014', 'shMBNL1-2'), g('SRP068014', 'shCTRL'), 'Snaptron T=+2,1 S=+0,52'),
                        ('METTL14 spento (MDA-MB-231)', g('SRP074429', 'METTL14'), g('SRP074429', 'CON'), 'Snaptron T=-3,7 S=-0,54')):
    n, T, S = T_logan(t, c); print(f'{nome}: Logan eventi {n}, T={T:+.2f}, S={S:+.2f}  [{rif}]')
