import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test CAL, independent check: the same 18 samples measured by the authors with rMATS (tables attached to GSE221838).
# Used to (1) validate our Logan measure on these data, (2) have the panel also where Logan does not reach.
# usage: python calibration_rmats.py > results/calibration_rmats.log
import sys, os, json, re, numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250)
E = pd.read_csv(D + 'logan_calibration/events.csv', dtype={'id': str}); P = E[E.gruppo == 'pannello'].copy()
# logan_psi convention: cassette exon 1-based b+1..c-1, end of upstream exon a-1, start of downstream exon d+1
P['key'] = list(zip(P.chr, P.b, P.c - 1, P.a - 1, P.d))
DOSI = [100, 170, 250, 280, 1000]
S = json.load(open(D + 'results/calibration_samples.json'))
for x in S: x['dose'] = float(re.search(r'Doxycyline (\d+)', x['tit']).group(1))
ordine = {}   # dose -> list of gsm in replicate order
for d in [0] + DOSI:
    ordine[d] = [x['gsm'] for x in sorted([y for y in S if y['dose'] == d], key=lambda y: y['tit'])]
print('campioni per dose:', {k: len(v) for k, v in ordine.items()})
PSI = {}          # (event, gsm) -> psi
for d in DOSI:
    t = pd.read_csv(D + 'results/cal_rmats/GSE221838_d0_' + ('vs' if str(d) == '280' else 'v') + f'_d{d}_SE.MATS.JCEC.txt.gz', sep='\t')
    t['key'] = list(zip(t.chr, t.exonStart_0base, t.exonEnd, t.upstreamEE, t.downstreamES))
    m = {k: r for k, r in zip(t.key, t.itertuples())}
    trov = 0
    for _, e in P.iterrows():
        r = m.get(e.key)
        if r is None: continue
        trov += 1
        for grp, gsms in ((r.IncLevel1, ordine[0]), (r.IncLevel2, ordine[d])):
            vals = [np.nan if v in ('NA', '') else float(v) for v in str(grp).split(',')]
            for g, v in zip(gsms, vals):
                if v == v: PSI[(e.id, g)] = v
    print(f'  dose {d}: {trov} dei {len(P)} esoni del pannello trovati nella tabella rMATS')
X = pd.Series(PSI).unstack()           # events x samples
seg = P.set_index('id').segno
ori = X.apply(lambda r: r if seg[r.name] > 0 else 1 - r, axis=1)
pan = ori.mean(axis=0, skipna=True)
n = ori.notna().sum(axis=0)
A = pd.DataFrame(dict(gsm=pan.index, pannello_rmats=pan.values, eventi=n.values))
A['dose'] = [next(x['dose'] for x in S if x['gsm'] == g) for g in A.gsm]
A['run'] = [next(x['run'] for x in S if x['gsm'] == g) for g in A.gsm]
A = A.sort_values(['dose', 'gsm'])
A.to_csv(D + 'results/calibration_rmats.csv', index=False)
print('\n== pannello misurato dagli autori (rMATS), per campione')
print(A[['run', 'gsm', 'dose', 'eventi', 'pannello_rmats']].round(4).to_string(index=False))
print('\n== media per dose')
print(A.groupby('dose')[['pannello_rmats']].mean().round(4).to_string())
r, p = spearmanr(A.dose, A.pannello_rmats)
print(f'\ndose - pannello (rMATS): {r:+.3f} (p {p:.5f})')
# S per dose, with the same definition as pilot 22b: S = somma(dPSI x dKD) / somma(dKD^2)
dKD = P.set_index('id').dKD
med = ori.T.join(A.set_index('gsm').dose).groupby('dose').mean().T     # events x dose, oriented PSI
psi = X.T.join(A.set_index('gsm').dose).groupby('dose').mean().T       # Unoriented PSI
SD = []
for d in DOSI:
    com = psi.index[psi[d].notna() & psi[0.0].notna()]
    dd = (psi.loc[com, d] - psi.loc[com, 0.0]).values; rr = dKD[com].values
    SD.append(dict(dose=d, esoni=len(com), S=float((dd * rr).sum() / (rr ** 2).sum()),
                   dPSI_medio_orientato=float((med.loc[com, d] - med.loc[com, 0.0]).mean())))
SS = pd.DataFrame(SD); SS.to_csv(D + 'results/calibration_S.csv', index=False)
print('\n== S per dose (stessa definizione del pilota 22b: S = 1 vuol dire "come spegnere MBNL1+2")')
print(SS.round(3).to_string(index=False))
# comparison with our Logan measure, if present
f = D + 'results/calibration_curve.csv'
if os.path.exists(f):
    C = pd.read_csv(f).set_index('run')
    A2 = A.set_index('run').join(C[['pannello', 'MBNL1']], how='inner').dropna(subset=['pannello'])
    if len(A2) >= 5:
        print(f'\n== confronto con la nostra misura da Logan ({len(A2)} campioni)')
        print(f'  Pearson {pearsonr(A2.pannello, A2.pannello_rmats)[0]:+.3f} | Spearman {spearmanr(A2.pannello, A2.pannello_rmats)[0]:+.3f}'
              f' | scarto mediano {np.median(np.abs(A2.pannello - A2.pannello_rmats)):.3f}')
