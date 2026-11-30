import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test R (rule in the work log, 19/11/2026): MBNL1 and splicing in patient rhabdomyosarcomas, SRP455459 (R1) and SRP539879 (R2).
# usage: python rhabdomyosarcoma_patients.py misura      (reads the runs from Logan; cache in logan/)
#      python rhabdomyosarcoma_patients.py valuta > rhabdomyosarcoma/result.log
import sys, re, numpy as np, pandas as pd, h5py
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
import logan_psi as L
D = RADICE + ''; H5 = DATI + 'archs4/human_gene_v2.6.h5'; P = L.P; seg = P.segno.values; ne = len(P)
E = pd.read_csv(D + 'other_fusions/ena_arms.tsv', sep='\t', dtype=str); E = E[E.secondary_study_accession.isin(['SRP455459', 'SRP539879'])].rename(columns={'secondary_study_accession': 'studio', 'sample_alias': 'gsm', 'run_accession': 'run'})
runs = sorted(E.run)
if sys.argv[1] == 'misura':
    with ThreadPoolExecutor(4) as ex: R = dict(zip(runs, ex.map(L.quantifica, runs)))
    print('corse', len(runs), '| con errore:', [r for r in runs if 'errore' in R[r]]); raise SystemExit(1 if any('errore' in R[r] for r in runs) else 0)      # a run that could not be measured is an error
R = {r: L.quantifica(r) for r in runs}; bad = [r for r in runs if 'errore' in R[r]]; print('corse', len(runs), '| con errore', bad)
def tutti(Mx, y):
    Rg = Mx.rank().values; Rg = Rg - Rg.mean(0); ry = stats.rankdata(y); ry = ry - ry.mean(); return pd.Series((Rg * ry[:, None]).sum(0) / np.sqrt((Rg ** 2).sum(0) * (ry ** 2).sum()), index=Mx.columns)
def riga(nome, c):
    for g in ['MBNL1', 'MBNL2']: print(f'   {nome}: {g} {c[g]:+.3f}, posizione {int((c <= c[g]).sum())} su {len(c)} ({(c <= c[g]).mean() * 100:.2f}%)')
    print('      primi:', ', '.join(f'{a} {b:+.2f}' for a, b in c.sort_values().head(8).items()))
with h5py.File(H5, 'r') as f:
    gsm = f['meta/samples/geo_accession'][:].astype(str); sym = f['meta/genes/symbol'][:].astype(str); pos = pd.Series(np.arange(len(gsm)), index=gsm); gg = sorted(set(E.gsm) & set(gsm)); idx = np.sort(pos[gg].values); m = f['data/expression']
    X = pd.DataFrame((m[:, idx].T if m.shape[0] == len(sym) else m[idx, :]).astype(float), index=gsm[idx], columns=sym)
X = X.T.groupby(level=0).sum().T; CPM = X.div(X.sum(1), axis=0) * 1e6
for studio in ['SRP455459', 'SRP539879']:
    e = E[(E.studio == studio) & ~E.run.isin(bad)]; camp = sorted(set(e.gsm)); tit = e.drop_duplicates('gsm').set_index('gsm').sample_title
    I = np.zeros((len(camp), ne)); K = np.zeros((len(camp), ne))
    for i, c in enumerate(camp):
        for r in e[e.gsm == c].run: q = R[r]; I[i] += [q[str(n)][0] for n in range(ne)]; K[i] += [q[str(n)][1] for n in range(ne)]
    cov = (I + K) >= 10; ev = cov.mean(0) >= .9; print(f'\n===== {studio}: campioni {len(camp)} | esoni dell insieme fisso {int(ev.sum())} | in ARCHS4 {sum(c in CPM.index for c in camp)}')
    if ev.sum() < 10: print('   NON VALUTABILE (meno di 10 esoni)'); continue
    psi = np.where(cov, I / np.maximum(I + K, 1e-9), np.nan); ori = np.where(seg > 0, psi, 1 - psi)[:, ev]; n = (~np.isnan(ori)).sum(1)
    with np.errstate(all='ignore'): S = pd.Series(np.where(n >= np.ceil(.8 * ev.sum()), np.nanmean(ori, 1), np.nan), index=camp).dropna()
    S = S[S.index.isin(CPM.index)]; T = pd.DataFrame({'titolo': tit.reindex(S.index), 'punteggio': S}); T['MBNL1'] = np.log2(CPM.loc[S.index, 'MBNL1'] + 1); T.to_csv(D + f'rhabdomyosarcoma/{studio}.csv')
    if studio == 'SRP455459':
        M = np.log2(CPM.loc[S.index] + 1); M = M.loc[:, (CPM.loc[S.index].median() >= 1) & (M.std() > 0)]; print(f'  (a) tra {len(S)} campioni, {M.shape[1]} geni'); c = tutti(M, S.values); riga('(a)', c); a2 = (c <= c['MBNL1']).mean() <= .02
        T['paz'] = T.titolo.str.extract(r'Patient (\d+)')[0]; T['fase'] = T.titolo.str.extract(r'(pre|mid)')[0]; pz = [p for p, g in T.groupby('paz') if set(g.fase) == {'pre', 'mid'}]
        dS = np.array([T[(T.paz == p) & (T.fase == 'mid')].punteggio.iloc[0] - T[(T.paz == p) & (T.fase == 'pre')].punteggio.iloc[0] for p in pz]); dM = pd.DataFrame([M.loc[T.index[(T.paz == p) & (T.fase == 'mid')][0]] - M.loc[T.index[(T.paz == p) & (T.fase == 'pre')][0]] for p in pz]); dM = dM.loc[:, dM.std() > 0]
        print(f'  (b) dentro lo stesso malato, {len(pz)} malati'); cb = tutti(dM, dS); riga('(b)', cb); b2 = (cb <= cb['MBNL1']).mean() <= .02
        print('  PROVA R1:', 'REPLICATA' + (' (FORTE)' if b2 else '') if (a2 and cb['MBNL1'] < 0) else 'NON REPLICATA'); print('  punteggio prima/metà cura (mediana):', T.groupby('fase').punteggio.median().round(3).to_dict(), '| MBNL1:', T.groupby('fase').MBNL1.median().round(2).to_dict())
    else:
        T['tipo'] = np.where(T.titolo.str.contains('ontrol'), 'controllo', np.where(T.titolo.str.contains('ARMS'), 'ARMS', np.where(T.titolo.str.contains('ERMS'), 'ERMS', 'altro'))); print('  ', T.tipo.value_counts().to_dict()); tu = T.index[T.tipo.isin(['ARMS', 'ERMS'])]
        if len(tu) == 0: print('  PROVA R2: NON VALUTABILE (nessun campione in ARCHS4)'); continue
        M = np.log2(CPM.loc[tu] + 1); M = M.loc[:, (CPM.loc[tu].median() >= 1) & (M.std() > 0)]; print(f'  solo tumori: {len(tu)}, {M.shape[1]} geni'); c = tutti(M, T.loc[tu, 'punteggio'].values); riga('tumori', c); print('  PROVA R2:', 'PASSA' if (c <= c['MBNL1']).mean() <= .02 else 'NON PASSA')
        print('  mediane per tipo: punteggio', T.groupby('tipo').punteggio.median().round(3).to_dict(), '| MBNL1', T.groupby('tipo').MBNL1.median().round(2).to_dict())
