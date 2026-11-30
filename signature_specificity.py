import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test SPEC (rule in the work log, 21/11/2026): do the panel exons respond to the MBNL1 dose more than the other exons
# cassette exons measured in the same cells (rMATS tables of GSE221838). usage: python signature_specificity.py > results/specificity.log
import sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250)
t = pd.read_csv(D + 'results/cal_rmats/GSE221838_d0_v_d1000_SE.MATS.JCEC.txt.gz', sep='\t')
def med(s):
    v = [np.nan if x in ('NA', '') else float(x) for x in str(s).split(',')]
    return np.nan if any(np.isnan(v)) else float(np.mean(v))
t['p0'] = [med(x) for x in t.IncLevel1]; t['p1'] = [med(x) for x in t.IncLevel2]
t = t[t.p0.notna() & t.p1.notna()].copy()
t['d'] = t.p1 - t.p0; t['ad'] = t.d.abs()
t['key'] = list(zip(t.chr, t.exonStart_0base, t.exonEnd, t.upstreamEE, t.downstreamES))
print('esoni a cassetta valutabili nella tabella:', len(t))
t['pct'] = t.ad.rank(pct=True) * 100
m = {}
for r in t.itertuples():
    m.setdefault(r.key, (r.pct, r.d))
E = pd.read_csv(D + 'logan_calibration/events.csv', dtype={'id': str}); P = E[E.gruppo == 'pannello'].copy()
P['key'] = list(zip(P.chr, P.b, P.c - 1, P.a - 1, P.d))
A = pd.read_parquet(D + 'signature_all_exons.parquet')
print('colonne degli esoni:', [c for c in A.columns][:12])
# second panel and control, same rules as in the previous days
B = pd.read_csv(D + 'signature_panel.csv'); Bk = set(zip(B.chr, B.b, B.c - 1, B.a - 1, B.d))
def chiavi(df): return list(zip(df.chr, df.b, df.c - 1, df.a - 1, df.d))

INS = {}
INS['pannello (32)'] = P.key.tolist()
if 'dKD_293T' in A.columns:
    ok = A.dKD_293T.notna() & A.dKD_HeLa.notna()
    rispondono = A[ok & (np.sign(A.dKD_293T) == np.sign(A.dKD_HeLa)) & (A.dKD.abs() >= .10)]
    fermi = A[ok & (A.dKD_293T.abs() < .03) & (A.dKD_HeLa.abs() < .03)]
    k2 = [k for k in chiavi(rispondono) if k not in set(P.key)]
    INS['secondo pannello (rispondono a MBNL, fuori dal pannello)'] = k2
    INS['controllo (non rispondono)'] = chiavi(fermi)
for nome, ks in INS.items():
    sub = [m[k] for k in ks if k in m]
    if not sub: print(f'{nome}: nessun esone ritrovato'); continue
    S = pd.DataFrame(sub, columns=['pct', 'd'])
    print(f'\n{nome}: {len(S)} esoni ritrovati su {len(ks)}')
    print(f'  percentile mediano di |dPSI|: {S.pct.median():.1f} | dPSI mediano: {S.d.median():+.3f} | negativi {int((S.d<0).sum())} su {len(S)}')
print('\nSoglie fissate prima: pannello >= 85, secondo pannello >= 75, controllo fra 25 e 75')
