import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test DOSE-D (rule in the work log, 14:33 of 22/11/2026): dose-effect in DSRCT in culture. usage: python dsrct_dose_effect.py > results/dsrct_dose.log
import sys, os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); D = RADICE + ''
G = pd.read_csv(D + 'dsrct/groups.csv'); E = pd.read_csv(D + 'dsrct/mbnl.csv')
def somma(runs):
    a = {}; n = 0
    for r in runs:
        f = D + f'dsrct_fusion_rna/colt/{r}.json'
        if not os.path.exists(f): continue
        q = json.load(open(f))
        if 'errore' in q: continue
        n += 1
        for k, v in q['c'].items(): a[k] = a.get(k, 0) + v
    return a, n
ew5 = lambda a: np.mean([a.get(f'N|EWSR1|{i}-{i + 1}', 0) for i in range(1, 7)]); rows = []
for (st, tp, cf), g in G.groupby(['studio', 'tipo', 'confronto'], sort=False):
    tr, nt = somma(g[g.lato != 'controllo'].run); ct, nc = somma(g[g.lato == 'controllo'].run)
    tot = {k: tr.get(k, 0) + ct.get(k, 0) for k in set(tr) | set(ct) if k[0] == 'F'}; j = max(tot, key=tot.get) if tot else None
    Fc = ct.get(j, 0) / max(ew5(ct), 1e-9) if j else 0; Ft = tr.get(j, 0) / max(ew5(tr), 1e-9) if j else 0
    rows.append(dict(studio=st, tipo=tp, confronto=cf, giunzione=(j or '')[2:], cop_ctrl=round(ct.get(j, 0), 1) if j else 0, cop_tratt=round(tr.get(j, 0), 1) if j else 0, F_ctrl=Fc, F_tratt=Ft, K=np.log2((Ft + .005) / (Fc + .005)), letti=f'{nc}+{nt}'))
R = pd.DataFrame(rows).merge(E[['studio', 'tipo', 'confronto', 'S', 'T', 'MBNL1', 'MBNL2', 'WT1', 'div']], on=['studio', 'tipo', 'confronto'], how='left'); print(R.round(3).to_string(index=False))
P = R[R.tipo == 'perdita']; A = R[R.tipo != 'perdita']
print(f'\nVALIDITA\': spegnimenti con fusione leggibile nei controlli {int((P.cop_ctrl >= 3).sum())} su {len(P)}, K < 0 in {int((P.K < 0).sum())} (attesi >= 6), RNA di fusione ridotto in mediana al {100 * 2 ** P.K.median():.0f}% | accensioni: fusione assente nei controlli in {int((A.F_ctrl < .01).sum())} su {len(A)}, presente nei trattati in {int((A.cop_tratt >= 3).sum())} (attesi >= 5)')
V = P[P.cop_ctrl >= 3]; r = lambda a, b: spearmanr(a, b)[0]
print(f'CRITERIO ({len(V)} spegnimenti): K contro S {r(V.K, V.S):+.3f} (attesa >= +0,64) | K contro MBNL1 {r(V.K, V.MBNL1):+.3f} (attesa <= -0,64) | MBNL2 {r(V.K, V.MBNL2):+.3f} | K contro WT1 {r(V.K, V.WT1):+.2f}')
print('->', 'SOSTENUTA' if r(V.K, V.S) >= .64 or r(V.K, V.MBNL1) <= -.64 else 'NON SOSTENUTA')
if len(A) >= 4: print(f'accensioni ({len(A)}): livello di fusione raggiunto contro S {r(A.F_tratt, A.S):+.2f} | MBNL1 {r(A.F_tratt, A.MBNL1):+.2f} | MBNL2 {r(A.F_tratt, A.MBNL2):+.2f}')
R.to_csv(D + 'results/dsrct_dose.csv', index=False)
