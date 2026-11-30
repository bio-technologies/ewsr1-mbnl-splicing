import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test DOSE (rule in the work log, 13:58 of 22/11/2026): in the 14 experiments in culture the shift follows how much RNA of
# fusion was really removed? usage: python ewing_dose_effect.py > results/dose.log
import sys, os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); D = RADICE + ''
G = pd.read_csv(D + 'ewing_groups.csv'); E = pd.read_csv(D + 'ewing14/result_comparisons.csv')
def leggi(run):
    f = D + f'fusion_rna/dose/{run}.json'
    if not os.path.exists(f): return None
    q = json.load(open(f)); return None if 'errore' in q else q['c']
def somma(runs):
    a = {}; n = 0
    for r in runs:
        c = leggi(r)
        if c is None: continue
        n += 1
        for k, v in c.items(): a[k] = a.get(k, 0) + v
    return a, n
ew5 = lambda a: np.mean([a.get(f'N|EWSR1|{i}-{i + 1}', 0) for i in range(1, 7)])
rows = []
for (st, cf), g in G.groupby(['studio', 'confronto'], sort=False):
    ac, nc = somma(g[g.lato == 'controllo'].run); ap, npd = somma(g[g.lato == 'perdita'].run)
    tot = {k: ac.get(k, 0) + ap.get(k, 0) for k in set(ac) | set(ap) if k[0] == 'F'}; j = max(tot, key=tot.get) if tot else None
    Fc = ac.get(j, 0) / max(ew5(ac), 1e-9) if j else np.nan; Fp = ap.get(j, 0) / max(ew5(ap), 1e-9) if j else np.nan
    rows.append(dict(studio=st, confronto=cf, giunzione=(j or '')[2:], cop_ctrl=round(ac.get(j, 0), 1) if j else 0, cop_perd=round(ap.get(j, 0), 1) if j else 0, EWSR1_ctrl=round(ew5(ac), 1), F_ctrl=Fc, F_perd=Fp, K=np.log2((Fp + .005) / (Fc + .005)), letti=f'{nc}+{npd}'))
R = pd.DataFrame(rows).merge(E[['studio', 'confronto', 'S', 'T', 'MBNL1', 'MBNL2', 'NR0B1', 'cpm_MBNL1', 'cpm_MBNL2', 'div']], on=['studio', 'confronto'], how='left')
print(R.round(3).to_string(index=False))
V = R[R.S.notna() & (R.cop_ctrl >= 3)]
print(f'\nconfronti con S e fusione leggibile nei controlli: {len(V)} | K < 0 in {int((V.K < 0).sum())} (attesi almeno 10) | K mediano {V.K.median():+.2f} (cioe\' RNA di fusione ridotto a {100 * 2 ** V.K.median():.0f}%)')
def sp(a, b): r, p = spearmanr(a, b); return r, p
r1, p1 = sp(V.K, V.S); r2, p2 = sp(V.K, V.MBNL2); r3, p3 = sp(V.K, V.MBNL1); r4, p4 = sp(V.K, V.NR0B1)
print(f'CRITERIO: K contro S {r1:+.3f} (attesa >= +0,46; p a due code {p1:.3f}) | K contro variazione di MBNL2 {r2:+.3f} (attesa <= -0,46; p {p2:.3f}) | MBNL1 {r3:+.3f} (p {p3:.3f})')
print('->', 'SOSTENUTA' if r1 >= .46 or r2 <= -.46 else 'NON SOSTENUTA')
print(f'descrittivi: K contro NR0B1 {r4:+.2f} | K contro divisione {sp(V.K, V["div"])[0]:+.2f} | S contro NR0B1 {sp(V.S, V.NR0B1)[0]:+.2f}')
print(f'livello di fusione nei controlli (F) contro MBNL di partenza: MBNL1 {sp(V.F_ctrl, V.cpm_MBNL1)[0]:+.2f}, MBNL2 {sp(V.F_ctrl, V.cpm_MBNL2)[0]:+.2f} ({len(V)} confronti, laboratori diversi)')
print('\n== linee di Ewing del CCLE (stesso laboratorio)')
C = pd.read_csv(D + 'ccle_scores.csv'); C = C[C.malattia.astype(str).str.contains('Ewing', case=False)]; cr = []
for r in C.itertuples():
    c = leggi(r.external_id)
    if c is None: continue
    fj = max(((v, k) for k, v in c.items() if k[0] == 'F'), default=(0, '')); cr.append(dict(linea=r.linea, giunzione=fj[1][2:], cop=round(fj[0], 1), F=fj[0] / max(ew5(c), 1e-9), punteggio=r.score, MBNL1=r.MBNL1, MBNL2=r.MBNL2))
Cc = pd.DataFrame(cr); print(Cc.round(3).to_string(index=False)); cf = Cc[Cc.cop >= 3]
if len(cf) >= 6: print(f'linee con fusione ({len(cf)}): F contro MBNL1 {sp(cf.F, cf.MBNL1)[0]:+.2f}, MBNL2 {sp(cf.F, cf.MBNL2)[0]:+.2f}, punteggio di montaggio {sp(cf.F, cf.punteggio)[0]:+.2f}')
R.to_csv(D + 'results/dose.csv', index=False)
