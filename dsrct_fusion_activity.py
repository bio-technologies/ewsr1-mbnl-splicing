import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test V, step 2: fusion-gene activity (frozen signature in dsrct_tumors/signature_v.json) versus MBNL1 and splicing in the 57 DSRCT tumors.
# Rule in the work log (19/11/2026, 00:35, and clarifications at 00:37). usage: python dsrct_fusion_activity.py
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
D = RADICE + ''; F = json.load(open(D + 'dsrct_tumors/signature_v.json')); J = json.load(open(D + 'stjude_cloud/signature_h.json'))
ACC = F['accesi']; SPE = F['spenti']; PRO = J['pro']; STR = J['stroma']
rk = stats.rankdata
def res(v, cov):
    Z = np.column_stack([np.ones(len(v))] + [rk(c) for c in cov]); r = rk(v); return r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]
def parz(y, x, cov, verso, n=20000, seme=0):
    a = res(y, cov); b = res(x, cov); r = np.corrcoef(a, b)[0, 1]; rng = np.random.default_rng(seme)
    p = (np.sum([verso * np.corrcoef(a, rng.permutation(b))[0, 1] >= verso * r for _ in range(n)]) + 1) / (n + 1); return float(r), float(p)
def zmedia(M, g):                         # M: samples x genes (log2 CPM); mean of the z-scores of the present genes with non-zero variance
    g = [x for x in g if x in M.columns and M[x].std() > 0]; return ((M[g] - M[g].mean()) / M[g].std()).mean(axis=1), len(g)

# ---- DSRCT tumors (GSE264741)
X = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); X = X.loc[:, ~X.columns.str.startswith('Unnamed')]
X.index = X.index.str.split('_', n=1).str[1]; X = X.groupby(level=0).sum(); X.columns = X.columns.str.replace(r'_R\d$', '', regex=True); X = X.T.groupby(level=0).sum().T
lc = np.log2(X / X.sum() * 1e6 + 1); R = pd.read_csv(D + 'dsrct_tumors/result.csv', index_col=0); R['paz'] = R.paz.astype(str)
tum = list(R.index[R.tessuto == 'DSRCT']); nor = list(R.index[R.tessuto != 'DSRCT']); M = lc[tum].T; M = M.loc[:, M.std() > 0]
att, n1 = zmedia(M, ACC); rep, n2 = zmedia(M, SPE); st, n3 = zmedia(M, STR); pr, n4 = zmedia(M, PRO)
print(f'tumori {len(tum)} | pazienti {R.loc[tum].paz.nunique()} | geni usati: accesi {n1}/{len(ACC)}, spenti {n2}/{len(SPE)}, cellule normali {n3}/{len(STR)}, proliferazione {n4}/{len(PRO)}')
assert n1 >= .8 * len(ACC)
T = R.loc[tum].copy(); T['att'] = att; T['rep'] = rep; T['norm'] = st; T['pro'] = pr
# validity: activated targets higher in tumors than in normals (z relative to the tumors)
g = [x for x in ACC if x in M.columns]; zn = ((lc.loc[g, nor].T - M[g].mean()) / M[g].std()).mean(axis=1)
print('validità: attività nei 5 tessuti normali (in unità dei tumori; mediana dei tumori = %.2f): %s | tumori sopra tutti i normali: %d su %d' % (T.att.median(), ', '.join('%.2f' % v for v in sorted(zn)), int((T.att > zn.max()).sum()), len(T)))
P = T.groupby('paz')[['att', 'rep', 'norm', 'pro', 'MBNL1', 'MBNL2', 'punteggio', 'WT1']].mean()
esito = {}
for nome, col, verso in [('MBNL1', 'MBNL1', -1), ('montaggio', 'punteggio', +1)]:
    r1, p1 = parz(T[col].values, T.att.values, [T.norm.values, T.pro.values], verso); r2, p2 = parz(P[col].values, P.att.values, [P.norm.values, P.pro.values], verso)
    s1 = stats.spearmanr(T[col], T.att)[0]; ok1 = (verso * r1 >= .30) and p1 < .01 and (verso * r2 >= .30) and p2 < .05
    print(f'\n(1) attività contro {nome}: parziale tra i tumori {r1:+.3f}, p a una coda {p1:.5f} | per paziente ({len(P)}) {r2:+.3f}, p {p2:.5f} | semplice {s1:+.3f} ->', 'PASSA' if ok1 else 'NON PASSA')
    esito[nome] = dict(parziale=r1, p=p1, paziente=r2, p_paz=p2, semplice=float(s1), c1=bool(ok1))
# (2) random sets matched by expression (tertiles) and by correlation with normal cells (deciles)
fuori = set(ACC) | set(SPE) | set(PRO) | set(STR) | {'MBNL1', 'MBNL2', 'MBNL3', 'WT1', 'EWSR1'}
Rm = M.rank(); Rm = (Rm - Rm.mean()) / Rm.std(ddof=0); sr = rk(T.norm.values); sr = (sr - sr.mean()) / sr.std(); cs = Rm.mul(sr, axis=0).mean()        # Spearman of each gene with normal cells
bin_e = pd.qcut(M.mean().rank(method='first'), 3, labels=False); bin_s = pd.qcut(cs.rank(method='first'), 10, labels=False); cella = bin_e.astype(str) + '_' + bin_s.astype(str)
gA = [x for x in ACC if x in M.columns]; univ = cella[~cella.index.isin(list(fuori))]; per_cella = {c: list(v.index) for c, v in univ.groupby(univ)}
Z = (M - M.mean()) / M.std(); covT = [T.norm.values, T.pro.values]; rng = np.random.default_rng(1)
resM = res(T.MBNL1.values, covT); resS = res(T.punteggio.values, covT); caso_m = []; caso_s = []
for _ in range(2000):
    gs = [rng.choice(per_cella[cella[x]]) for x in gA]; a = res(Z[gs].mean(axis=1).values, covT); caso_m.append(np.corrcoef(a, resM)[0, 1]); caso_s.append(np.corrcoef(a, resS)[0, 1])
caso_m = np.array(caso_m); caso_s = np.array(caso_s)
pm = float((caso_m <= esito['MBNL1']['parziale']).mean()); ps = float((caso_s >= esito['montaggio']['parziale']).mean())
print(f'\n(2) insiemi a caso appaiati (2.000): contro MBNL1 media {caso_m.mean():+.3f}, 2,5° percentile {np.percentile(caso_m, 2.5):+.3f}; quota di insiemi a caso <= osservato: {pm:.4f} ->', 'PASSA' if pm < .025 else 'NON PASSA')
print(f'    contro il montaggio: media {caso_s.mean():+.3f}, 97,5° percentile {np.percentile(caso_s, 97.5):+.3f}; quota di insiemi a caso >= osservato: {ps:.4f} ->', 'PASSA' if ps < .025 else 'NON PASSA')
esito['MBNL1'].update(caso_media=float(caso_m.mean()), caso_quota=pm, c2=bool(pm < .025)); esito['montaggio'].update(caso_media=float(caso_s.mean()), caso_quota=ps, c2=bool(ps < .025))
# descriptive
for nome, v in [('bersagli spenti', T.rep), ('WT1', T.WT1)]:
    print('descrittivo: %s contro MBNL1, parziale %+.2f (semplice %+.2f) | contro montaggio, parziale %+.2f (semplice %+.2f)' % (nome, np.corrcoef(res(v.values, covT), resM)[0, 1], stats.spearmanr(v, T.MBNL1)[0], np.corrcoef(res(v.values, covT), resS)[0, 1], stats.spearmanr(v, T.punteggio)[0]))
print('descrittivo: attività contro cellule normali %+.2f | contro proliferazione %+.2f | contro WT1 %+.2f | contro bersagli spenti %+.2f' % tuple(stats.spearmanr(T.att, T[c])[0] for c in ['norm', 'pro', 'WT1', 'rep']))
w = T[T.groupby('paz').att.transform('size') >= 2]; dv = lambda c: (w[c] - w.groupby('paz')[c].transform('mean')).values
print(f'descrittivo, dentro lo stesso paziente ({w.paz.nunique()} pazienti, {len(w)} tumori): scarto di attività contro scarto di MBNL1 {stats.spearmanr(dv("att"), dv("MBNL1"))[0]:+.2f} | contro scarto del montaggio {stats.spearmanr(dv("att"), dv("punteggio"))[0]:+.2f} | scarto delle cellule normali contro scarto di MBNL1 {stats.spearmanr(dv("norm"), dv("MBNL1"))[0]:+.2f}')
si = T[T.fusione == 'Yes']; no = T[T.fusione != 'Yes']; print('descrittivo: fusione identificata sì (%d) contro no (%d): attività mediana %+.2f contro %+.2f (Mann-Whitney p %.4f)' % (len(si), len(no), si.att.median(), no.att.median(), stats.mannwhitneyu(si.att, no.att).pvalue))

# ---- (3) other sarcomas (Treehouse), same signature versus MBNL1
cl = pd.read_csv(D + 'treehouse/clinical.tsv', sep='\t', low_memory=False).set_index('th_dataset_id')
Y = pd.read_csv(D + 'treehouse/sarcomi_all_genes.tsv', sep='\t', index_col=0); Y = Y[~Y.index.duplicated()].T
Y = Y.loc[[i for i in Y.index if i in cl.index]]; m = cl.loc[Y.index].copy(); m['don'] = m.index.str.replace(r'_S\d+$', '', regex=True)
keep = m.sort_index().drop_duplicates('don').index; m = m.loc[keep]; Y = Y.loc[keep]; dis = m.disease.fillna('')
tipi = dis[dis.str.contains('sarcoma', case=False) & ~dis.isin(['uterine carcinosarcoma', 'gliosarcoma'])].value_counts(); tipi = tipi[tipi >= 40]; ctrl = {}
for t in tipi.index:
    Mt = Y[(dis == t).values]; a, k1 = zmedia(Mt, ACC); s_, k3 = zmedia(Mt, STR); p_, k4 = zmedia(Mt, PRO); cv = [s_.values, p_.values]
    r = float(np.corrcoef(res(Mt['MBNL1'].values, cv), res(a.values, cv))[0, 1]); ctrl[t] = dict(n=len(Mt), parziale=r, semplice=float(stats.spearmanr(Mt['MBNL1'], a)[0]), geni=k1)
    print('(3) %-40s n %3d | attività contro MBNL1, parziale %+.3f | semplice %+.3f | geni %d' % (t, len(Mt), r, ctrl[t]['semplice'], k1))
piu_basso = min(v['parziale'] for v in ctrl.values()); c3 = esito['MBNL1']['parziale'] <= piu_basso - .20
print(f"(3) DSRCT {esito['MBNL1']['parziale']:+.3f}; controllo più basso {piu_basso:+.3f}; differenza {esito['MBNL1']['parziale'] - piu_basso:+.3f} (attesa <= -0,20) ->", 'PASSA' if c3 else 'NON PASSA')
esito['MBNL1']['c3'] = bool(c3); esito['controlli'] = ctrl
v1 = esito['MBNL1']['c1'] and esito['MBNL1']['c2'] and c3; v2 = esito['montaggio']['c1'] and esito['montaggio']['c2']
print('\nPROVA V, MBNL1 (servono 1, 2 e 3):', 'VALE NEI MALATI' if v1 else 'NON VALE', '| montaggio (servono 1 e 2):', 'VALE' if v2 else 'NON VALE')
esito['vale_MBNL1'] = bool(v1); esito['vale_montaggio'] = bool(v2); json.dump(esito, open(D + 'dsrct_tumors/result_v.json', 'w'), indent=1); T.to_csv(D + 'dsrct_tumors/test_v.csv')
