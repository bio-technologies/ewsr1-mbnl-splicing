import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test CAL (rule in the work log, 21/11/2026): MBNL1 dose-response curve (GSE221838, 6 doses in HEK293) ->
# calibration k = panel shift per log2 of MBNL1; then new screening with the calibrated residual.
# usage: python calibration_dose_curve.py > results/calibration.log
import sys, os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
E = pd.read_csv(D + 'logan_calibration/events.csv', dtype={'id': str})
PAN = E[E.gruppo == 'pannello']; GEN = E[E.gruppo != 'pannello']
RIF = ['ACTB', 'GAPDH', 'RPLP0', 'PPIA', 'TBP', 'HPRT1', 'PGK1', 'GUSB', 'YWHAZ', 'UBC']
S = json.load(open(D + 'results/calibration_samples.json'))
import re
for x in S: x['dose'] = float(re.search(r'Doxycyline (\d+)', x['tit']).group(1))
T = []
for x in S:
    f = D + f"logan_calibration/{x['run']}.json"
    if not os.path.exists(f): continue
    r = json.load(open(f))
    if 'errore' in r: print('errore', x['run'], r['errore']); continue
    # panel: oriented PSI per event with coverage >= 10
    ps = []
    for _, e in PAN.iterrows():
        inc, sk = r.get(e.id, (0, 0))
        if inc + sk >= 10:
            psi = inc / (inc + sk); ps.append(psi if e.segno > 0 else 1 - psi)
    # gene amounts: mean of the gene's junctions / geometric mean of the references
    def gene(g):
        v = [sum(r.get(i, (0, 0))) for i in GEN.id[GEN.gruppo == g]]
        v = [x for x in v if x > 0]
        return float(np.mean(v)) if v else np.nan
    rif = [gene(g) for g in RIF]; rif = [x for x in rif if x == x and x > 0]
    base = float(np.exp(np.mean(np.log(rif)))) if rif else np.nan
    T.append(dict(run=x['run'], gsm=x['gsm'], dose=x['dose'], eventi=len(ps),
                  pannello=float(np.mean(ps)) if len(ps) >= 20 else np.nan,
                  MBNL1=np.log2((gene('MBNL1') + .5) / (base + .5)), MBNL2=np.log2((gene('MBNL2') + .5) / (base + .5)),
                  byte=r.get('byte', 0)))
C = pd.DataFrame(T).sort_values(['dose', 'run'])
C.to_csv(D + 'results/calibration_curve.csv', index=False)
print('== i 18 campioni della curva')
print(C[['run', 'dose', 'eventi', 'pannello', 'MBNL1', 'MBNL2']].round(3).to_string(index=False))
V = C[C.pannello.notna() & C.MBNL1.notna()]
print('\n== media per dose')
print(V.groupby('dose')[['pannello', 'MBNL1', 'MBNL2']].mean().round(3).to_string())
rd, pd_ = spearmanr(V.dose, V.pannello); rm, pm = spearmanr(V.dose, V.MBNL1)
print(f'\n== validita\' della curva ({len(V)} campioni)')
print(f'  dose - pannello: {rd:+.3f} (serve <= -0,70) | dose - MBNL1: {rm:+.3f} (serve >= +0,70)')
ok = rd <= -.70 and rm >= .70
print('  ->', 'PASSA' if ok else 'NON PASSA')
if ok:
    # the calibration must be done in units of S (not in panel points: they are different scales).
    # S per dose comes from the authors' tables (results/calibration_S.csv); the amount of MBNL1 from Logan.
    SS = pd.read_csv(D + 'results/calibration_S.csv').set_index('dose')
    m1 = V.groupby('dose').MBNL1.mean(); base = float(m1.loc[0.0])
    P2 = pd.DataFrame(dict(dose=SS.index, S=SS.S.values))
    P2['dMBNL1'] = [float(m1.loc[d]) - base if d in m1.index else np.nan for d in P2.dose]
    P2 = P2.dropna()
    print('\n== taratura nelle unita\' di S')
    print(P2.round(3).to_string(index=False))
    k = float((P2.S * P2.dMBNL1).sum() / (P2.dMBNL1 ** 2).sum())   # line through the origin
    print(f'  k = {k:+.4f} di S per ogni log2 di MBNL1 ({len(P2)} dosi; correlazione {spearmanr(P2.dMBNL1, P2.S)[0]:+.3f})')
    print(f'  dose massima: MBNL1 x {2**float(P2.dMBNL1.max()):.1f} rispetto a dose 0')
    for s, nome in [(-0.84, 'Ewing'), (-0.40, 'DSRCT')]:
        print(f'  lo spostamento che vediamo nel {nome} (S = {s}) corrisponde a {s/k:+.2f} log2 di MBNL1, cioe\' {2**abs(s/k):.1f} volte')
    json.dump(dict(k=k, n_dosi=len(P2), rho_dose=rd), open(D + 'results/calibration_k.json', 'w'))
    # ---------- new screening with the calibrated residual
    O = pd.read_pickle(D + 'signature_results.pkl'); L = pd.read_csv(D + 'archive_mbnl_changes.csv').set_index('id'); N = pd.read_csv(D + 'known_mbnl_loss.csv').set_index('idx')
    O = O[(O.orientato == 1) & ~O.tessuto & (O.nt >= 2) & (O.nc >= 2)]
    Q = O.join(L[['MBNL1', 'MBNL2']], how='inner'); Q = Q[Q.MBNL1.notna() & Q.S.notna()].copy()
    Q['Rp'] = Q.S - k * Q.MBNL1
    Q['classe'] = N.classe.reindex(Q.index)
    KD = Q[Q.classe == 'MBNL spento']
    RIPc = Q[Q.classe.isin(['DM contro sani', 'Fuchs']) | Q.index.isin(N.index[N.trattato.astype(str).str.contains('CTG', na=False)])]
    print(f'\n== nuovo screening: {len(Q)} confronti. Residuo tarato R\' = S - k x variazione di MBNL1')
    print(f'  mediana generale {Q.Rp.median():+.4f}')
    print(f'  controllo negativo (MBNL spento, {len(KD)}): R\' mediano {KD.Rp.median():+.4f} -> ' +
          ('PASSA' if abs(KD.Rp.median() - Q.Rp.median()) <= .15 else 'NON PASSA'))
    print(f'  controllo positivo (ripetizioni espanse, {len(RIPc)}): R\' positivo in {int((RIPc.Rp > 0).sum())} su {len(RIPc)} -> ' +
          ('PASSA' if (RIPc.Rp > 0).sum() >= 3 else 'NON PASSA'))
    if abs(KD.Rp.median() - Q.Rp.median()) <= .15 and (RIPc.Rp > 0).sum() >= 3:
        print('\n  controlli superati: la classifica si legge (vedi results/calibration_words.csv)')
    else:
        print('\n  controlli non superati: la classifica non si legge; la taratura resta come risultato a se\'')
