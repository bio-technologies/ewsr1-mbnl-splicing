import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Robustness check (rule in the work log, 21/11/2026): the fraction explained by the amount of MBNL1 holds on other
# exons that respond to MBNL (the second panel of 55), or is it specific to the 32? usage: python calibration_second_panel.py > results/second_panel.log
import sys, os, re, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)

E2 = pd.read_csv(D + 'logan_events/events.csv', dtype={'id': str})
B = E2[E2.gruppo == 'panB'].reset_index(drop=True)
print(f'secondo pannello: {len(B)} esoni, nessuno fra i 32 del pannello principale')
A = pd.read_parquet(D + 'signature_all_exons.parquet')
mp = {(r.chr, r.a, r.b, r.c, r.d): r.dKD for r in A.itertuples()}
B['dKD'] = [mp.get((r.chr, r.a, r.b, r.c, r.d), np.nan) for r in B.itertuples()]
B = B[B.dKD.notna()].reset_index(drop=True)
print(f'  con dKD noto: {len(B)}')
dKDb = B.dKD.values

# ---------- 1) calibration of the second panel on the dose curve (rMATS tables)
def chiave(r): return (r.chr, int(r.b), int(r.c) - 1, int(r.a) - 1, int(r.d))
KB = {chiave(r): i for i, r in enumerate(B.itertuples())}
def med(s):
    v = [np.nan if x in ('NA', '') else float(x) for x in str(s).split(',')]
    return np.nan if any(np.isnan(v)) else float(np.mean(v))
SB = []
for dose, f in ((100, 'd100'), (170, 'd170'), (250, 'd250'), (280, 'd280'), (1000, 'd1000')):
    t = pd.read_csv(D + 'results/cal_rmats/GSE221838_d0_' + ('vs' if str(str(f).lstrip("d")) == '280' else 'v') + f'_d{str(f).lstrip("d")}_SE.MATS.JCEC.txt.gz', sep='\t')
    dp = np.full(len(B), np.nan)
    for r in t.itertuples():
        k = (r.chr, r.exonStart_0base, r.exonEnd, r.upstreamEE, r.downstreamES)
        if k in KB:
            p0, p1 = med(r.IncLevel1), med(r.IncLevel2)
            if p0 == p0 and p1 == p1: dp[KB[k]] = p1 - p0
    m = np.isfinite(dp)
    SB.append(dict(dose=dose, esoni=int(m.sum()),
                   S=float((dp[m] * dKDb[m]).sum() / (dKDb[m] ** 2).sum()) if m.sum() >= 10 else np.nan))
SB = pd.DataFrame(SB)
C = pd.read_csv(D + 'results/saturation_curve.csv')
m1 = C.groupby('dose').MBNL1_usata.mean(); base = float(m1.loc[0.0])
SB['dM'] = [float(m1.loc[d]) - base for d in SB.dose]
print('\n== taratura del secondo pannello sulla curva a dosi')
print(SB.round(3).to_string(index=False))
V = SB.dropna()
kB = float((V.S * V.dM).sum() / (V.dM ** 2).sum())
kA = json.load(open(D + 'results/calibration_k.json'))['k']
print(f'  k del secondo pannello = {kB:+.4f} di S per log2 di MBNL1 (pannello principale {kA:+.4f})')

# ---------- 2) S of the second panel in the comparisons (logan2 measurements, already on disk)
IDS = B.id.tolist()
def Sconf(righe, cart='logan_events'):
    a = np.zeros(len(B)); b = np.zeros(len(B)); c = np.zeros(len(B)); d = np.zeros(len(B))
    for lato in ('perdita', 'controllo'):
        for run in righe[righe.lato == lato].run:
            f = D + f'{cart}/{run}.json'
            if not os.path.exists(f): continue
            r = json.load(open(f))
            if 'errore' in r: continue
            for i, kid in enumerate(IDS):
                inc, sk = r.get(kid, (0, 0))
                if lato == 'perdita': a[i] += inc; b[i] += sk
                else: c[i] += inc; d[i] += sk
    cop = (a + b >= 10) & (c + d >= 10)
    dp = np.where(cop, a / np.maximum(a + b, 1) - c / np.maximum(c + d, 1), np.nan)
    m = np.isfinite(dp)
    return (float((dp[m] * dKDb[m]).sum() / (dKDb[m] ** 2).sum()) if m.sum() >= 10 else np.nan), int(m.sum())

G = pd.read_csv(D + 'ewing_groups.csv')
Gd = pd.read_csv(D + 'dsrct/groups.csv'); Gd['lato'] = Gd.lato.replace({'inversa': 'perdita'})
EW = pd.read_csv(D + 'ewing14/result_comparisons.csv'); DS = pd.read_csv(D + 'dsrct/mbnl.csv'); DS = DS[DS.tipo == 'perdita']
print('\n== quota spiegata dalla quantita\' di MBNL1, sui due pannelli')
RIG = []
for conf, gruppi, nome in ((EW, G, 'Ewing'), (DS, Gd, 'DSRCT')):
    for r in conf.itertuples():
        rr = gruppi[(gruppi.studio == r.studio) & (gruppi.confronto == r.confronto)]
        if not len(rr): continue
        sB, n = Sconf(rr)
        RIG.append(dict(gruppo=nome, studio=r.studio, confronto=r.confronto, MBNL1=float(r.MBNL1),
                        S_A=float(r.S), S_B=sB, esoni_B=n,
                        quota_A=kA * float(r.MBNL1) / float(r.S) if r.S else np.nan,
                        quota_B=kB * float(r.MBNL1) / sB if sB == sB and sB else np.nan))
R = pd.DataFrame(RIG); R.to_csv(D + 'results/second_panel.csv', index=False)
print(R.round(3).to_string(index=False))
print('\n== mediane')
for g, s in R.groupby('gruppo'):
    qa, qb = s.quota_A.median(), s.quota_B.median()
    print(f'  {g}: S pannello {s.S_A.median():+.3f} / secondo pannello {s.S_B.median():+.3f} | '
          f'quota con i 32 esoni {qa:.2f} | quota con i 55 {qb:.2f} | differenza {qb-qa:+.2f}')
qa_e = R.quota_A[R.gruppo == 'Ewing'].median(); qb_e = R.quota_B[R.gruppo == 'Ewing'].median()
qa_d = R.quota_A[R.gruppo == 'DSRCT'].median(); qb_d = R.quota_B[R.gruppo == 'DSRCT'].median()
print('\n== lettura fissata prima')
if abs(qb_e - qa_e) <= .20 and abs(qb_d - qa_d) <= .20:
    print('  -> le due stime stanno entro 0,20 in entrambi i tumori: il risultato non dipende da quali esoni abbiamo scelto')
elif qb_e >= .60:
    print('  -> nell\'Ewing la quota con gli altri esoni e\' >= 0,60: il 70% non spiegato e\' SPECIFICO dei 32 esoni, '
          'il risultato va ridimensionato')
else:
    print(f'  -> in mezzo: si riporta l\'intervallo, Ewing da {min(qa_e,qb_e):.2f} a {max(qa_e,qb_e):.2f}, '
          f'DSRCT da {min(qa_d,qb_d):.2f} a {max(qa_d,qb_d):.2f}')
