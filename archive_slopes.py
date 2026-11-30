import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test STIMA (rule in the work log, 19:10 of 21/11/2026): the MBNL2 ruler does not exist (no one has ever induced it at
# increasing doses). It is estimated from the archive, isolating one form at a time, and the explained fraction is recomputed
# counting both forms properly. usage: python archive_slopes.py > results/estimate.log
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)

O = pd.read_pickle(D + 'signature_results.pkl'); L = pd.read_csv(D + 'archive_mbnl_changes.csv').set_index('id')
O = O[(O.orientato == 1) & ~O.tessuto & (O.nt >= 2) & (O.nc >= 2)]
Q = O.join(L[['MBNL1', 'MBNL2']], how='inner')
Q = Q[Q.MBNL1.notna() & Q.MBNL2.notna() & Q.S.notna()]
print(f'archivio: {len(Q)} confronti in {Q.study.nunique()} studi con pannello e quantita\' di MBNL')

def pend(s, col, nb=2000):
    p = float((s.S * s[col]).sum() / (s[col] ** 2).sum())
    rg = np.random.default_rng(0); b = []
    for _ in range(nb):
        t = s.iloc[rg.integers(0, len(s), len(s))]
        b.append(float((t.S * t[col]).sum() / (t[col] ** 2).sum()))
    return p, float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))

sA = Q[(Q.MBNL1.abs() >= .5) & (Q.MBNL2.abs() <= .3)]
s2 = Q[(Q.MBNL2.abs() >= 1) & (Q.MBNL1.abs() <= .3)]
mA, a1, a2 = pend(sA, 'MBNL1'); m2, b1, b2 = pend(s2, 'MBNL2')
kdose = json.load(open(D + 'results/calibration_k.json'))['k']
print(f'\n== i due righelli, misurati isolando una forma per volta')
print(f'   MBNL1: {len(sA)} confronti (MBNL1 mossa, MBNL2 ferma) -> {mA:+.3f} di S per raddoppio [IC95 {a1:+.3f}; {a2:+.3f}]')
print(f'   MBNL2: {len(s2)} confronti (MBNL2 mossa, MBNL1 ferma) -> {m2:+.3f} [IC95 {b1:+.3f}; {b2:+.3f}]')
print(f'   per confronto, la curva a sei dosi in HEK293 da\' {kdose:+.3f}')
ok = len(sA) >= 100 and len(s2) >= 100 and mA < 0 and .5 <= mA / kdose <= 2
print(f'   validita\' (>= 100 confronti ciascuno, mA negativo ed entro un fattore 2 dalla curva): '
      f'{"PASSA" if ok else "NON PASSA"} (rapporto archivio/curva {mA / kdose:.2f})')
if not ok:
    print('   -> la stima non si fa'); sys.exit()

EW = pd.read_csv(D + 'ewing14/result_comparisons.csv')
DS = pd.read_csv(D + 'dsrct/mbnl.csv'); DS = DS[DS.tipo == 'perdita']
print('\n== quota dello spostamento spiegata dalla quantita\', contando tutte e due le forme')
RIG = []
for nome, T in (('Ewing', EW), ('DSRCT', DS)):
    s_oss = float(T.S.median()); dm1 = float(T.MBNL1.median()); dm2 = float(T.MBNL2.median())
    prev_1 = mA * dm1; prev_12 = mA * dm1 + m2 * dm2
    q1, q12 = prev_1 / s_oss, prev_12 / s_oss
    # interval: resampling the comparisons of the two yardsticks
    rg = np.random.default_rng(1); b = []
    for _ in range(2000):
        ta = sA.iloc[rg.integers(0, len(sA), len(sA))]; t2 = s2.iloc[rg.integers(0, len(s2), len(s2))]
        ma = float((ta.S * ta.MBNL1).sum() / (ta.MBNL1 ** 2).sum())
        mb = float((t2.S * t2.MBNL2).sum() / (t2.MBNL2 ** 2).sum())
        b.append((ma * dm1 + mb * dm2) / s_oss)
    lo, hi = float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))
    print(f'   {nome}: S osservato {s_oss:+.3f} | dMBNL1 {dm1:+.2f}, dMBNL2 {dm2:+.2f} | '
          f'previsto con la sola MBNL1 {prev_1:+.3f} (quota {q1:.2f}) | con tutte e due {prev_12:+.3f} '
          f'(quota {q12:.2f} [IC95 {lo:.2f}; {hi:.2f}])')
    RIG.append(dict(gruppo=nome, S=s_oss, dMBNL1=dm1, dMBNL2=dm2, quota_solo1=q1, quota_due=q12, lo=lo, hi=hi))
R = pd.DataFrame(RIG); R.to_csv(D + 'results/estimate.csv', index=False)
qe = float(R.quota_due[R.gruppo == 'Ewing'].iloc[0])
print('\n== lettura fissata prima')
if qe <= .5: print(f'   quota dell\'Ewing {qe:.2f} <= 0,50 -> la conclusione REGGE contando bene tutte e due le forme')
elif qe >= .8: print(f'   quota dell\'Ewing {qe:.2f} >= 0,80 -> il divario era MBNL2: il paper va cambiato')
else: print(f'   quota dell\'Ewing {qe:.2f}: in mezzo, si riporta l\'intervallo')
print(f'\n(descrittivo) S contro MBNL1 nell\'archivio {spearmanr(Q.S, Q.MBNL1)[0]:+.3f}, contro MBNL2 {spearmanr(Q.S, Q.MBNL2)[0]:+.3f}')
