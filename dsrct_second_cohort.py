import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test V3: replication of test V on the 29 French DSRCT tumors (GSE267805, Gustave Roussy), and table for test S (survival).
# Rules in the work log (19/11/2026, 00:48 and 00:51; V3b with corrected normalization: 00:53). usage: python dsrct_second_cohort.py [corretta]
import sys, re, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
D = RADICE + ''; B = D + 'dsrct_cohorts/gr_bulk/'
F = json.load(open(D + 'dsrct_tumors/signature_v.json')); J = json.load(open(D + 'stjude_cloud/signature_h.json')); FER = json.load(open(D + 'dsrct_tumors/signature_v_stable.json'))['fermi_tumorali']
ACC = F['accesi']; SPE = F['spenti']; PRO = J['pro']; STR = J['stroma']; rk = stats.rankdata
def res(v, cov):
    Z = np.column_stack([np.ones(len(v))] + [rk(c) for c in cov]); r = rk(v); return r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]
def parz(y, x, cov, verso, n=20000, seme=0):
    a = res(y, cov); b = res(x, cov); r = np.corrcoef(a, b)[0, 1]; rng = np.random.default_rng(seme)
    return float(r), float((np.sum([verso * np.corrcoef(a, rng.permutation(b))[0, 1] >= verso * r for _ in range(n)]) + 1) / (n + 1))
def zmedia(M, g):
    g = [x for x in g if x in M.columns and M[x].std() > 0]; return ((M[g] - M[g].mean()) / M[g].std()).mean(axis=1), len(g)
# GEO descriptions
rec = open(D + 'dsrct_cohorts/GSE267805_gsm.txt', encoding='utf-8').read().split('^SAMPLE = ')[1:]; rows = []
for r in rec:
    g = lambda k: (re.search(k + r': (.*)', r) or [None, None])[1]
    rows.append(dict(P=re.search(r'!Sample_title = (.*)', r)[1].strip(), paz=g('patient id'), sesso=g('gender'), morto=int(g('deceased')), mesi=float(g(r'follow-up duration_\(months\)')), chemio=int(g('prior chemotherapy')), eta=float(g('age'))))
G = pd.DataFrame(rows); G['ordine'] = G.P.str[1:].astype(int); G = G.sort_values('ordine').reset_index(drop=True)
X = pd.read_csv(B + 'GSE267805_salmon.merged.gene_tpm.csv.gz', sep=';'); nomi = X.gene_name.astype(str); X = X.drop(columns=['gene_id', 'gene_name']).apply(pd.to_numeric, errors='coerce'); X.index = nomi; X = X.groupby(level=0).sum()
cols = sorted(X.columns, key=lambda c: int(re.search(r'GR(\d+)', c)[1])); X = X[cols]; X.columns = G.P.values          # GR codes in increasing order = P1...P29
sx = np.where(X.loc['RPS4Y1'] > X.loc['XIST'], 'M', 'F'); conc = int((sx == G.sesso.values).sum()); print('controllo dell\'abbinamento con i geni del sesso: concordi', conc, 'su', len(G)); assert conc == len(G)
modo = sys.argv[1] if len(sys.argv) > 1 else 'scritta'; suf = 'b' if modo == 'corretta' else ''
if modo == 'corretta':                     # V3b: remove small structural RNAs, one million on the remaining genes, then median of ratios
    piccoli = X.index.str.match(r'^(RN7S|RNU|RNVU|RNA5|RNA18|RNA28|RNA45|RNY|SNOR|SCARNA|MIR|MT-|RPPH1$|RMRP$|7SK$|Y_RNA$|5S_rRNA$|5_8S_rRNA$|U[1-8]$|snoU)')
    print('piccoli RNA tolti:', int(piccoli.sum()), '| quota del totale: min %.0f%%, max %.0f%%' % ((X[piccoli].sum() / X.sum() * 100).min(), (X[piccoli].sum() / X.sum() * 100).max()))
    X = X[~piccoli]; X = X / X.sum() * 1e6; k = (X > 1).all(1); lg = np.log(X[k]); sf = np.exp(lg.sub(lg.mean(1), axis=0).median()); X = X / sf
    print('geni per la mediana dei rapporti:', int(k.sum()), '| fattori: min %.2f, max %.2f' % (sf.min(), sf.max()))
lc = np.log2(X + 1)
# ---- V3: one value per patient (mean of the samples)
Mp = lc.T.groupby(G.paz.values).mean(); Mp = Mp.loc[:, Mp.std() > 0]; n = len(Mp)
att, n1 = zmedia(Mp, ACC); st, n3 = zmedia(Mp, STR); pr, n4 = zmedia(Mp, PRO); pu, n5 = zmedia(Mp, FER); cov = [st.values, pr.values]
print(f'pazienti {n} | geni: accesi {n1}/{len(ACC)}, cellule normali {n3}/{len(STR)}, proliferazione {n4}/{len(PRO)}, fermi {n5}/{len(FER)}'); assert n1 >= .8 * len(ACC)
r1, p1 = parz(Mp['MBNL1'].values, att.values, cov, -1); s1 = stats.spearmanr(Mp['MBNL1'], att)[0]
print(f'\n(1) attività contro MBNL1, parziale (cellule normali e proliferazione ferme): {r1:+.3f}, p a una coda {p1:.5f} (attesi <= -0,30 e < 0,05) | semplice {s1:+.3f}')
fuori = set(ACC) | set(SPE) | set(PRO) | set(STR) | {'MBNL1', 'MBNL2', 'MBNL3', 'WT1', 'EWSR1'}
Rm = Mp.rank(); Rm = (Rm - Rm.mean()) / Rm.std(ddof=0); sr = rk(st.values); sr = (sr - sr.mean()) / sr.std(); cs = Rm.mul(sr, axis=0).mean()
bin_e = pd.qcut(Mp.mean().rank(method='first'), 3, labels=False); bin_s = pd.qcut(cs.rank(method='first'), 10, labels=False); cella = bin_e.astype(str) + '_' + bin_s.astype(str)
gA = [x for x in ACC if x in Mp.columns]; univ = cella[~cella.index.isin(list(fuori))]; per = {c: list(v.index) for c, v in univ.groupby(univ)}; Z = (Mp - Mp.mean()) / Mp.std(); rM = res(Mp['MBNL1'].values, cov); rng = np.random.default_rng(1); caso = []
for _ in range(2000):
    gs = [rng.choice(per[cella[x]]) for x in gA]; caso.append(np.corrcoef(res(Z[gs].mean(axis=1).values, cov), rM)[0, 1])
caso = np.array(caso); q = float((caso <= r1).mean()); print(f'(2) insiemi a caso appaiati (2.000): media {caso.mean():+.3f}, 2,5° percentile {np.percentile(caso, 2.5):+.3f}; quota <= osservato {q:.4f} (attesa < 0,025)')
va = float(stats.spearmanr(st, pu)[0]); porte = (va <= -.20) and (abs(caso.mean()) <= .20)
print(f'porte di validità: cellule normali contro misuratore di cellule tumorali {va:+.2f} (attesa <= -0,20) | media degli insiemi a caso {caso.mean():+.3f} (attesa tra -0,20 e +0,20) ->', 'superate' if porte else 'NON superate')
ok = (r1 <= -.30) and (p1 < .05) and (q < .025)
if modo == 'corretta': print('V3b:', 'NON VALUTABILE' if not porte else ('REPLICATA con normalizzazione corretta' if ok else 'NON REPLICATA'))
else: print('V3:', 'REPLICATA' if ok else 'NON REPLICATA')
c3 = cov + [pu.values]; r3, p3 = parz(Mp['MBNL1'].values, att.values, c3, -1); print(f'\ndescrittivo: con anche il misuratore di cellule tumorali fermo: {r3:+.3f} (p {p3:.5f}) | misuratore contro attività {stats.spearmanr(pu, att)[0]:+.2f}, contro cellule normali {stats.spearmanr(pu, st)[0]:+.2f}, contro MBNL1 parziale {np.corrcoef(res(pu.values, cov), rM)[0, 1]:+.2f}')
print('descrittivo: attività contro MBNL2 parziale %+.3f (semplice %+.2f) | attività contro cellule normali %+.2f, contro proliferazione %+.2f | MBNL1 contro cellule normali %+.2f' % (np.corrcoef(res(Mp['MBNL2'].values, cov), res(att.values, cov))[0, 1], stats.spearmanr(Mp['MBNL2'], att)[0], stats.spearmanr(att, st)[0], stats.spearmanr(att, pr)[0], stats.spearmanr(Mp['MBNL1'], st)[0]))
pg = pd.Series({g: np.corrcoef(res(Mp[g].values, cov), rM)[0, 1] for g in gA}); print('descrittivo: gene per gene, parziale con MBNL1 negativa in %d su %d (mediana %+.2f)' % ((pg < 0).sum(), len(pg), pg.median()))
Ms = lc.T; Ms = Ms.loc[:, Ms.std() > 0]; a2, _ = zmedia(Ms, ACC); s2, _ = zmedia(Ms, STR); p2, _ = zmedia(Ms, PRO); print('descrittivo: sui 29 campioni: parziale %+.3f' % np.corrcoef(res(Ms['MBNL1'].values, [s2.values, p2.values]), res(a2.values, [s2.values, p2.values]))[0, 1])
json.dump(dict(n=n, parziale=r1, p=p1, semplice=float(s1), caso_media=float(caso.mean()), caso_quota=q, replicata=bool(ok), porte=bool(porte), normali_contro_misuratore=va, con_misuratore=r3, p_con_misuratore=p3), open(B + f'result_v3{suf}.json', 'w'), indent=1)
# ---- table for test S: one sample per patient (the oldest = longest observation)
U = G.sort_values('mesi', ascending=False).drop_duplicates('paz').sort_values('ordine'); Mu = lc[U.P.values].T; Mu = Mu.loc[:, Mu.std() > 0]
z = lambda g: ((Mu[g] - Mu[g].mean()) / Mu[g].std())
a, _ = zmedia(Mu, ACC); s_, _ = zmedia(Mu, STR); p_, _ = zmedia(Mu, PRO); u_, _ = zmedia(Mu, FER)
T = U[['P', 'paz', 'sesso', 'eta', 'chemio', 'mesi', 'morto']].copy(); T['MBNL1'] = z('MBNL1').values; T['MBNL2'] = z('MBNL2').values; T['att'] = a.values; T['norm'] = s_.values; T['pro'] = p_.values; T['pur'] = u_.values
Zc = np.column_stack([np.ones(len(T)), T.norm.values, T.pur.values]); T['att_res'] = T.att.values - Zc @ np.linalg.lstsq(Zc, T.att.values, rcond=None)[0]
for c in ['att', 'norm', 'pro', 'pur', 'att_res']: T[c] = (T[c] - T[c].mean()) / T[c].std()
T.to_csv(B + ('patients_s.tsv' if modo == 'corretta' else 'patients_s_grezza.tsv'), sep='\t', index=False); print('\ntabella per la sopravvivenza:', len(T), 'pazienti, deceduti', int(T.morto.sum()))
