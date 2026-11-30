import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test SAT (rule in the work log, 21/11/2026): does the fraction of the shift explained by the amount of MBNL1 hold, or is it
# an extrapolation of the calibration? 1) the 4 MBNL1 junctions one by one; 2) usable range of the curve;
# 3) fractions of Ewing and DSRCT with the steepest and the flattest slope. usage: python calibration_saturation.py > results/saturation.log
import sys, os, re, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)

E = pd.read_csv(D + 'logan_calibration/events.csv', dtype={'id': str})
PAN = E[E.gruppo == 'pannello']; GEN = E[E.gruppo != 'pannello']
RIF = ['ACTB', 'GAPDH', 'RPLP0', 'PPIA', 'TBP', 'HPRT1', 'PGK1', 'GUSB', 'YWHAZ', 'UBC']
S = json.load(open(D + 'results/calibration_samples.json'))
for x in S: x['dose'] = float(re.search(r'Doxycyline (\d+)', x['tit']).group(1))

# ---------- 1) the MBNL1 junctions one by one
J1 = list(GEN.id[GEN.gruppo == 'MBNL1'])
T = []
for x in S:
    f = D + f"logan_calibration/{x['run']}.json"
    if not os.path.exists(f): continue
    r = json.load(open(f))
    if 'errore' in r: continue
    rif = []
    for g in RIF:
        v = [sum(r.get(i, (0, 0))) for i in GEN.id[GEN.gruppo == g]]
        v = [y for y in v if y > 0]
        if v: rif.append(float(np.mean(v)))
    base = float(np.exp(np.mean(np.log(rif)))) if rif else np.nan
    d = dict(run=x['run'], dose=x['dose'], base=base)
    for j in J1: d['j' + j] = sum(r.get(j, (0, 0)))
    ps = []
    for _, e in PAN.iterrows():
        inc, sk = r.get(e.id, (0, 0))
        if inc + sk >= 10:
            psi = inc / (inc + sk); ps.append(psi if e.segno > 0 else 1 - psi)
    d['pannello'] = float(np.mean(ps)) if len(ps) >= 20 else np.nan
    T.append(d)
C = pd.DataFrame(T).sort_values(['dose', 'run'])
print('== 1) le', len(J1), 'giunzioni di MBNL1, una per una (abbondanza / riferimenti, log2)')
for j in J1:
    C['l' + j] = np.log2((C['j' + j] + .5) / (C.base + .5))
M = C.groupby('dose')[['l' + j for j in J1]].mean()
print(M.round(3).to_string())
print('\n  Spearman di ogni giunzione con la dose (serve >= +0,70 per dire che sale):')
sale, nosale = [], []
for j in J1:
    rho = spearmanr(C.dose, C['l' + j])[0]
    (sale if rho >= .70 else nosale).append(j)
    print(f"   giunzione {j}: rho {rho:+.3f}  (dose 0 {M['l'+j].iloc[0]:+.2f} -> dose max {M['l'+j].iloc[-1]:+.2f})  -> {'sale' if rho>=.70 else 'NON sale'}")
rifai = len(sale) >= 1 and len(nosale) >= 1
print(f"\n  giunzioni che salgono: {len(sale)} su {len(J1)} -> " +
      ('la media sottostima l\'induzione: ricalcolo solo su quelle che salgono' if rifai else 'misura coerente: nessun ricalcolo'))

def mbnl1(js):
    return np.log2((C[['j' + j for j in js]].mean(axis=1) + .5) / (C.base + .5))

C['MBNL1_tutte'] = mbnl1(J1)
C['MBNL1_usata'] = mbnl1(sale if rifai else J1)
C.to_csv(D + 'results/saturation_curve.csv', index=False)

# ---------- 2) usable range
SS = pd.read_csv(D + 'results/calibration_S.csv').set_index('dose')
m = C.groupby('dose').MBNL1_usata.mean(); base0 = float(m.loc[0.0])
P = pd.DataFrame(dict(dose=SS.index, S=SS.S.values))
P['dM'] = [float(m.loc[d]) - base0 for d in P.dose]
P = P.sort_values('dM').reset_index(drop=True)
print('\n== 2) la curva con la quantita\' usata, e le pendenze locali')
pre = [(0.0, 0.0)] + list(zip(P.dM, P.S))
loc = []
for i in range(1, len(pre)):
    dm = pre[i][0] - pre[i-1][0]; ds = pre[i][1] - pre[i-1][1]
    loc.append(ds / dm if abs(dm) > 1e-9 else np.nan)
P['pend_locale'] = loc
print(P.round(3).to_string(index=False))
ok = []
for i in range(1, len(loc)):
    a, b = loc[i-1], loc[i]
    if a == a and b == b and a != 0 and 0.5 <= abs(b / a) <= 2.0: ok += [i-1, i]
if ok:
    lo = pre[min(ok)][0]; hi = P.dM.iloc[max(ok)]
    print(f'  intervallo utilizzabile (pendenze consecutive entro un fattore 2): da {lo:+.2f} a {hi:+.2f} log2 di MBNL1')
else:
    lo = hi = np.nan; print('  nessun tratto con pendenze consecutive entro un fattore 2')
kr = max([abs(x) for x in loc if x == x]); kp = min([abs(x) for x in loc if x == x])
kc = float((P.S * P.dM).sum() / (P.dM ** 2).sum())
print(f'  pendenza piu\' ripida {-kr:.3f} | piu\' piatta {-kp:.3f} | retta per l\'origine {kc:.3f} (prima era -0.6715)')

# ---------- 3) the fractions with the three slopes
T2 = []
for f, gr in [('ewing14/result_comparisons.csv', 'Ewing'), ('dsrct/mbnl.csv', 'DSRCT')]:
    t = pd.read_csv(D + f)
    for r in t.itertuples():
        if gr == 'DSRCT' and getattr(r, 'tipo', 'perdita') != 'perdita': continue
        T2.append(dict(gruppo=gr, S=float(r.S), MBNL1=float(r.MBNL1)))
R = pd.DataFrame(T2)
print('\n== 3) quanta parte dello spostamento spiega la quantita\' di MBNL1, con ciascuna pendenza')
print(f"  (spostamento di MBNL1: Ewing mediano {R.MBNL1[R.gruppo=='Ewing'].median():+.2f} log2, "
      f"DSRCT {R.MBNL1[R.gruppo=='DSRCT'].median():+.2f}; intervallo utilizzabile da {lo:+.2f} a {hi:+.2f})")
righe = []
for nome, k in [('piu\' piatta', -kp), ('retta per l\'origine', kc), ('piu\' ripida', -kr)]:
    d = dict(pendenza=nome, k=k)
    for g, s in R.groupby('gruppo'):
        d[g] = float((k * s.MBNL1 / s.S).median())
    righe.append(d)
Q = pd.DataFrame(righe)
print(Q.round(3).to_string(index=False))
Q.to_csv(D + 'results/saturation_fractions.csv', index=False)
for r in Q.itertuples():
    if r.DSRCT > 1.3: print(f'  (pendenza "{r.pendenza}": il DSRCT viene sovra-spiegato {r.DSRCT:.2f} > 1,3 -> si scarta)')
dentro = (lo == lo) and (lo <= float(R.MBNL1[R.gruppo == 'Ewing'].median()) <= hi)
print('\n== lettura fissata prima')
print(f'  lo spostamento di MBNL1 dell\'Ewing cade {"DENTRO" if dentro else "FUORI (sotto)"} l\'intervallo utilizzabile')
amm = Q[Q.DSRCT <= 1.3]
qmax = float(amm.Ewing.max()) if len(amm) else float('nan')
print(f'  quota dell\'Ewing con le pendenze ammesse: da {amm.Ewing.min():.2f} a {qmax:.2f}')
if dentro:
    print('  -> (a) la quota resta come scritta')
elif qmax > 0.7:
    print('  -> (c) con la pendenza piu\' ripida plausibile la quota supera 0,7: l\'affermazione del secondo motore NON si fa')
else:
    print('  -> (b) estrapolazione: nel paper va dichiarata, e si riporta l\'intervallo di quote')

# ---------- 4) the corrected slope goes into the file that the other programs read (previously it had been updated by hand: now this program does it)
import json as _j
_f = D + 'results/calibration_k.json'; _o = _j.load(open(_f)); _prima = _o.get('k_prima_di_SAT', _o['k'])
_j.dump({'k': kc, 'n_dosi': int(len(P)), 'rho_dose': _o.get('rho_dose'), 'k_prima_di_SAT': _prima, 'nota': 'giunzioni di MBNL1 che salgono (2 su 4: autoregolazione), prova SAT'}, open(_f, 'w'))
