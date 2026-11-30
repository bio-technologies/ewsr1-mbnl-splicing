import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test CAL, quantitative reading (rule in the work log, 21/11/2026): is the increase in MBNL1 that we measure enough to explain the
# panel shift in our comparisons? usage: python calibration_explained_fraction.py > results/calibration_fraction.log
import sys, json, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250)
k = json.load(open(D + 'results/calibration_k.json'))['k']
print(f'pendenza tarata k = {k:+.4f} di S per ogni log2 di MBNL1 (da GSE221838)')
T = []
for f, gr in [('ewing14/result_comparisons.csv', 'Ewing'), ('dsrct/mbnl.csv', 'DSRCT')]:
    t = pd.read_csv(D + f)
    for r in t.itertuples():
        if gr == 'DSRCT' and getattr(r, 'tipo', 'perdita') != 'perdita': continue
        T.append(dict(gruppo=gr, confronto=f'{r.studio} | {r.confronto}', S=float(r.S), MBNL1=float(r.MBNL1), MBNL2=float(r.MBNL2)))
R = pd.DataFrame(T)
R['S_previsto'] = k * R.MBNL1
R['quota_spiegata'] = R.S_previsto / R.S
R.to_csv(D + 'results/calibration_fraction.csv', index=False)
print('\n== S osservato contro S previsto dalla sola quantita\' di MBNL1')
print(R.round(3).to_string(index=False))
for g, s in R.groupby('gruppo'):
    print(f'\n{g} ({len(s)} confronti): S osservato mediano {s.S.median():+.3f} | previsto {s.S_previsto.median():+.3f} | '
          f'quota spiegata mediana {s.quota_spiegata.median():.2f}')
print(f'\ntutti ({len(R)}): quota spiegata mediana {R.quota_spiegata.median():.2f} '
      f'(10o-90o percentile {R.quota_spiegata.quantile(.1):.2f}-{R.quota_spiegata.quantile(.9):.2f})')
print('\nSe MBNL2 contasse quanto MBNL1 (non si puo\' tarare: nell\'esperimento e\' indotta solo MBNL1):')
R['S_prev2'] = k * (R.MBNL1 + R.MBNL2)
for g, s in R.groupby('gruppo'):
    print(f'  {g}: quota spiegata mediana {(s.S_prev2 / s.S).median():.2f}')
