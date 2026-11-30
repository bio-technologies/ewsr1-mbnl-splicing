import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test Y: does splicing follow MBNL1 in DSRCT tumors from patients? Rule and clarifications in the work log (18/11/2026).
import sys, re, json, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
import logan_psi as L
D = RADICE + ''; P = L.P; seg = P.segno.values; n_ev = len(P)
e = pd.read_csv(D + 'dsrct_tumors/ena.tsv', sep='\t'); e['camp'] = e.sample_title.str.replace(r'_R\d$', '', regex=True)
meta = {}
for s in open(D + 'dsrct_tumors/gsm.txt', encoding='utf-8', errors='replace').read().split('^SAMPLE')[1:]:
    t = re.search('title = (.*)', s)[1].strip(); g = lambda k: (re.search(re.escape(k) + ': (.*)', s) or [0, '-'])[1].strip()
    meta[re.sub(r'_R\d$', '', t)] = dict(tessuto=g('tissue'), paz=g('patient'), fusione=g('fusion protein_identified'), anni=g('survival (years)'), sesso=g('Sex'))
inc = {}; sk = {}
for r in e.itertuples():
    q = json.load(open(D + f'logan/{r.run_accession}.json'))
    if 'errore' in q: print('errore', r.run_accession); continue
    a = inc.setdefault(r.camp, np.zeros(n_ev)); b = sk.setdefault(r.camp, np.zeros(n_ev))
    for n in range(n_ev): a[n] += q[str(n)][0]; b[n] += q[str(n)][1]
C = sorted(inc); manca = [c for c in C if c not in meta]; assert not manca, manca
I = np.array([inc[c] for c in C]); S = np.array([sk[c] for c in C]); cov = I + S
M = pd.DataFrame([meta[c] for c in C], index=C); tum = (M.tessuto == 'DSRCT').values
ok_ev = (cov[tum] >= 10).mean(0) >= .9
print('campioni', len(C), '| tumori', int(tum.sum()), '| normali', int((~tum).sum()), '| pazienti', M[tum].paz.nunique(), '| eventi nell insieme fisso:', int(ok_ev.sum()), 'su', n_ev)
if ok_ev.sum() < 10: print('NON VALUTABILE (meno di 10 eventi)'); raise SystemExit
with np.errstate(all='ignore'): psi = I / cov
o = np.where(seg > 0, psi, 1 - psi); o[cov < 10] = np.nan; oo = o[:, ok_ev]
nval = (~np.isnan(oo)).sum(1); sc = np.nanmean(oo, axis=1); scc = np.nanmean(oo - np.nanmean(oo[tum], axis=0), axis=1)
X = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); X = X.loc[:, ~X.columns.str.startswith('Unnamed')]
X.index = X.index.str.split('_', n=1).str[1]; X = X.groupby(level=0).sum(); X.columns = X.columns.str.replace(r'_R\d$', '', regex=True); X = X.T.groupby(level=0).sum().T
print('campioni con espressione', X.shape[1], '| conteggi per campione: mediana %.1f milioni (min %.1f)' % (X.sum().median() / 1e6, X.sum().min() / 1e6))
lc = np.log2(X / X.sum() * 1e6 + 1)
R = M.copy(); R['punteggio'] = sc; R['punteggio_c'] = scc; R['n_eventi'] = nval; R = R[R.index.isin(lc.columns)]
GENI = ['MBNL1', 'MBNL2', 'WT1', 'MKI67', 'MYBL2', 'PTPRC', 'COL1A1']
for g in GENI: R[g] = lc.loc[g, R.index].values
R.to_csv(D + 'dsrct_tumors/result.csv')
t = R[(R.tessuto == 'DSRCT') & (R.n_eventi >= 8)]; nor = R[R.tessuto != 'DSRCT']
print('tumori valutabili (>= 8 eventi) con espressione:', len(t), '| pazienti', t.paz.nunique(), '| eventi per tumore: mediana', int(t.n_eventi.median()), 'min', int(t.n_eventi.min()))

def perm(x, y, n=20000, seme=0):
    rx = stats.rankdata(x); ry = stats.rankdata(y); r = np.corrcoef(rx, ry)[0, 1]; rng = np.random.default_rng(seme)
    return r, float((np.sum([np.corrcoef(rx, rng.permutation(ry))[0, 1] <= r for _ in range(n)]) + 1) / (n + 1))

print('\n== CRITERIO: tra i tumori, punteggio contro MBNL1 (atteso Spearman <= -0,30, p a una coda < 0,01) ==')
r1, p1 = perm(t.punteggio.values, t.MBNL1.values); print(f'Spearman {r1:+.3f}, p di permutazione a una coda {p1:.5f} ->', 'PASSA' if (r1 <= -.30 and p1 < .01) else 'NON PASSA')
m = t.groupby('paz')[['punteggio', 'punteggio_c'] + GENI].mean()
r2, p2 = perm(m.punteggio.values, m.MBNL1.values); print(f'Un valore per paziente ({len(m)}): Spearman {r2:+.3f}, p a una coda {p2:.5f} ->', 'SOLIDO' if (r1 <= -.30 and p1 < .01 and r2 <= -.30 and p2 < .05) else 'non solido')

print('\n== Descrittivi ==')
for g in GENI:
    r, p = perm(t.punteggio.values, t[g].values); rc_, pc = perm(t.punteggio_c.values, t[g].values); rp = stats.spearmanr(m.punteggio, m[g])[0]
    print(f'punteggio contro {g:6s}: tumori {r:+.2f} (p neg. {p:.4f}) | centrato per evento {rc_:+.2f} (p {pc:.4f}) | per paziente {rp:+.2f}')
def parz(df, y, x, cov):
    rk = df[[y, x] + cov].rank(); Z = np.c_[np.ones(len(rk)), rk[cov].values]; res = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    return np.corrcoef(res(rk[y].values), res(rk[x].values))[0, 1]
print('parziale punteggio-MBNL1 con PTPRC e COL1A1 fermi: %+.2f | con anche MKI67: %+.2f | punteggio-MBNL2 con PTPRC, COL1A1: %+.2f' % (parz(t, 'punteggio', 'MBNL1', ['PTPRC', 'COL1A1']), parz(t, 'punteggio', 'MBNL1', ['PTPRC', 'COL1A1', 'MKI67']), parz(t, 'punteggio', 'MBNL2', ['PTPRC', 'COL1A1'])))
print('MBNL1 contro MBNL2 %+.2f | MBNL1 contro PTPRC %+.2f | MBNL1 contro COL1A1 %+.2f | MBNL1 contro MKI67 %+.2f | MBNL1 contro WT1 %+.2f' % tuple(stats.spearmanr(t.MBNL1, t[g])[0] for g in ['MBNL2', 'PTPRC', 'COL1A1', 'MKI67', 'WT1']))
# within the same patient
k = t.groupby('paz').punteggio.transform('size') >= 2; w = t[k]
if len(w) >= 6:
    dp = (w.punteggio - w.groupby('paz').punteggio.transform('mean')).values; dm = (w.MBNL1 - w.groupby('paz').MBNL1.transform('mean')).values
    r = stats.spearmanr(dp, dm)[0]; rng = np.random.default_rng(0); gr = w.paz.values; cnt = 0; N = 20000
    for _ in range(N):
        y = dm.copy()
        for pz in np.unique(gr): ii = np.where(gr == pz)[0]; y[ii] = y[rng.permutation(ii)]
        cnt += stats.spearmanr(dp, y)[0] <= r
    print(f'dentro lo stesso paziente ({w.paz.nunique()} pazienti con >= 2 tumori, {len(w)} tumori): scarto del punteggio contro scarto di MBNL1 Spearman {r:+.2f}, p a una coda (permutazioni dentro il paziente) {(cnt + 1) / (N + 1):.4f}')
for col in ['punteggio', 'MBNL1', 'MBNL2', 'WT1']:
    a_, b_ = t[t.fusione == 'Yes'][col], t[t.fusione == 'No'][col]
    print(f'fusione identificata sì ({len(a_)}) contro no ({len(b_)}): {col} mediana {a_.median():.3f} contro {b_.median():.3f}, Mann-Whitney p {stats.mannwhitneyu(a_, b_).pvalue:.3f}')
print('\n== Tumori contro i tessuti normali ==')
for col in ['punteggio', 'MBNL1', 'MBNL2', 'WT1', 'MKI67']:
    print(f'{col}: tumori {t[col].median():.3f} | normali {nor[col].median():.3f} ({len(nor)}; valori {", ".join("%.2f" % v for v in sorted(nor[col]))}) | quota di tumori sopra tutti i normali {100 * (t[col] > nor[col].max()).mean():.0f}% | sotto tutti {100 * (t[col] < nor[col].min()).mean():.0f}%')
it = np.isin(C, t.index); inn = np.isin(C, nor.index); ti, ts = I[it].sum(0), S[it].sum(0); ci, cs = I[inn].sum(0), S[inn].sum(0)
ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum()); d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); oo_ = d * seg[ok]; T = oo_.mean() / (oo_.std(ddof=1) / np.sqrt(n)); rr = np.abs(P.dKD.values[ok]) * seg[ok]; Sg = (d * rr).sum() / (rr ** 2).sum()
print(f'a gruppi (come nel pilota 22b), tumori sommati contro normali sommati: eventi {n}, T {T:+.2f}, S {Sg:+.2f} (positivo = tumori più "da perdita di MBNL")')
print('\n== Anni di sopravvivenza (descrittivo, manca lo stato in vita) ==')
ms = t.copy(); ms['anni'] = pd.to_numeric(ms.anni, errors='coerce'); ms = ms.dropna(subset=['anni']).groupby('paz')[['anni', 'punteggio', 'MBNL1', 'MBNL2', 'MKI67', 'MYBL2']].mean()
print('pazienti con gli anni:', len(ms), '| ' + ' | '.join(f'{g} {stats.spearmanr(ms.anni, ms[g])[0]:+.2f} (p {stats.spearmanr(ms.anni, ms[g])[1]:.2f})' for g in ['punteggio', 'MBNL1', 'MBNL2', 'MKI67', 'MYBL2']))
json.dump({'eventi': int(ok_ev.sum()), 'tumori': len(t), 'pazienti': int(t.paz.nunique()), 'rho_tumori': r1, 'p_tumori': p1, 'rho_pazienti': r2, 'p_pazienti': p2, 'T_gruppi': float(T), 'S_gruppi': float(Sg)}, open(D + 'dsrct_tumors/result.json', 'w'), indent=1)
