import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Check on test Y (rule in the work log, 19/11/2026, 04:55; after the outcome, descriptive):
# how special is MBNL1 among all genes in its link with the splicing score of DSRCT tumors (GSE264741)?
# usage: python dsrct_gene_ranking.py > dsrct_gene_ranking.log
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
D = RADICE + ''; rk = stats.rankdata; E = pd.read_csv(D + 'logan_events/events.csv', dtype={'id': str}).set_index('id')
e = pd.read_csv(D + 'dsrct_tumors/ena.tsv', sep='\t'); e['camp'] = e.sample_title.str.replace(r'_R\d$', '', regex=True); R = pd.read_csv(D + 'insr_exon11_tumors.csv', index_col=0); R['paz'] = R.paz.astype(str); t = R[R.tessuto == 'DSRCT'].copy()
X = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); X = X.loc[:, ~X.columns.str.startswith('Unnamed')]; X.index = X.index.str.split('_', n=1).str[1]; X = X.groupby(level=0).sum(); X.columns = X.columns.str.replace(r'_R\d$', '', regex=True); X = X.T.groupby(level=0).sum().T
lc = np.log2(X / X.sum() * 1e6 + 1); M = lc[list(t.index)].T; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; print('tumori', len(M), '| geni espressi (log2 CPM mediano >= 1)', M.shape[1])
def secondo():
    ids = list(E.index[E.gruppo == 'panB']); seg = E.loc[ids, 'segno'].values; I = []; S = []
    for c in t.index:
        i = np.zeros(len(ids)); s = np.zeros(len(ids))
        for r in e[e.camp == c].run_accession:
            q = json.load(open(D + f'logan_events/{r}.json')); i += [q[k][0] for k in ids]; s += [q[k][1] for k in ids]
        I.append(i); S.append(s)
    I = np.array(I); cv = I + np.array(S); ok = (cv >= 10).mean(0) >= .9
    with np.errstate(all='ignore'): psi = I / cv
    psi[cv < 10] = np.nan; return np.nanmean(np.where(seg[ok] > 0, psi[:, ok], 1 - psi[:, ok]), axis=1)
def resM(cov):                                   # rank residuals of all genes, in one block
    Z = np.column_stack([np.ones(len(M))] + [rk(c) for c in cov]); Rg = M.rank().values; return Rg - Z @ np.linalg.lstsq(Z, Rg, rcond=None)[0], Z
def corr_tutti(y, cov):
    Rr, Z = resM(cov); ry = rk(y); ry = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]; Rr = Rr - Rr.mean(0); ry = ry - ry.mean()
    return pd.Series((Rr * ry[:, None]).sum(0) / np.sqrt((Rr ** 2).sum(0) * (ry ** 2).sum()), index=M.columns)
Rm = M.rank(); Rm = (Rm - Rm.mean()) / Rm.std(ddof=0); sr = rk(t.norm.values); sr = (sr - sr.mean()) / sr.std(); cs = Rm.mul(sr, axis=0).mean()
cella = pd.qcut(M.mean().rank(method='first'), 3, labels=False).astype(str) + '_' + pd.qcut(cs.rank(method='first'), 10, labels=False).astype(str)
print('MBNL1: correlazione con il punteggio "cellule normali" %+.2f (percentile tra i geni %.0f) | MBNL2 %+.2f' % (cs['MBNL1'], (cs <= cs['MBNL1']).mean() * 100, cs['MBNL2']))
for nome, y in [('primo pannello (32 esoni, prova Y)', t.punteggio.values), ('secondo pannello (55 esoni)', secondo())]:
    print(f'\n== {nome}')
    for et, cov in [('semplice', []), ('cellule normali ferme', [t.norm.values]), ('cellule normali e proliferazione ferme', [t.norm.values, t.pro.values]), ('cellule normali, proliferazione e misuratore di cellule tumorali fermi', [t.norm.values, t.pro.values, t.pur.values]), ('anche l\'attività del gene di fusione ferma', [t.norm.values, t.pro.values, t.pur.values, t.att.values])]:
        c = corr_tutti(y, cov); riga = f'   {et}:'
        for g in ['MBNL1', 'MBNL2']:
            pari = cella.index[(cella == cella[g]).values]; riga += f' {g} {c[g]:+.3f} (tra tutti i geni: {(c <= c[g]).mean() * 100:.1f}% fanno uguale o più negativo; tra i {len(pari)} geni paragonabili: {(c[pari] <= c[g]).mean() * 100:.1f}%) |'
        print(riga)
    c = corr_tutti(y, [t.norm.values, t.pro.values, t.pur.values]); print('   i 25 geni più negativi a parità di cellule normali, proliferazione e contenuto tumorale:', ', '.join(f'{g} {v:+.2f}' for g, v in c.sort_values().head(25).items()))

# Check on "muscle" stroma (rule of 04:56): ten classic markers chosen from memory
SM = ['ACTA2', 'TAGLN', 'MYH11', 'CNN1', 'MYL9', 'LMOD1', 'ACTG2', 'MYLK', 'CALD1', 'SMTN']; g = [x for x in SM if x in M.columns]; sm = ((M[g] - M[g].mean()) / M[g].std()).mean(axis=1).values
print('\n== stroma muscolare: marcatori presenti', len(g), '| contro MBNL1 %+.2f | contro punteggio di montaggio %+.2f | contro cellule normali %+.2f | contro misuratore di cellule tumorali %+.2f | contro attività %+.2f' % tuple(stats.spearmanr(sm, v)[0] for v in (t.MBNL1, t.punteggio, t.norm, t.pur, t.att)))
y = t.punteggio.values
for et, cov in [('stroma muscolare fermo', [sm]), ('cellule normali, proliferazione, contenuto tumorale e stroma muscolare fermi', [t.norm.values, t.pro.values, t.pur.values, sm]), ("anche l'attività ferma", [t.norm.values, t.pro.values, t.pur.values, sm, t.att.values])]:
    c = corr_tutti(y, cov); pari = cella.index[(cella == cella['MBNL1']).values]
    print(f'   {et}: MBNL1 {c["MBNL1"]:+.3f} | posizione tra tutti i geni: {int((c <= c["MBNL1"]).sum())} su {len(c)} ({(c <= c["MBNL1"]).mean() * 100:.2f}%) | tra i geni paragonabili {(c[pari] <= c["MBNL1"]).mean() * 100:.1f}% | primi 12: ' + ', '.join(f'{a} {b:+.2f}' for a, b in c.sort_values().head(12).items()))
# per patient (34)
P = t.groupby('paz')[['punteggio', 'MBNL1', 'norm', 'pro', 'pur']].mean(); P['sm'] = pd.Series(sm, index=t.index).groupby(t.paz).mean()
def res(v, cov):
    Z = np.column_stack([np.ones(len(v))] + [rk(c) for c in cov]); r = rk(v); return r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]
cv = [P.norm.values, P.pro.values, P.pur.values, P.sm.values]; a = res(P.punteggio.values, cv); b = res(P.MBNL1.values, cv); r = np.corrcoef(a, b)[0, 1]; rng = np.random.default_rng(0)
p = (np.sum([np.corrcoef(a, rng.permutation(b))[0, 1] <= r for _ in range(20000)]) + 1) / 20001; print(f'   per paziente ({len(P)}), tutti e quattro i fattori fermi: MBNL1 contro punteggio {r:+.3f} (p a una coda {p:.5f})')
# single cells from patients (V4): MBNL1 in normal cells relative to tumor cells (log2 of the CPM ratio)
V4 = json.load(open(D + 'single_nucleus_atlas/v4.json')); q = pd.DataFrame(V4.values()); q = q[q['rap_sos_MBNL1_am'].notna() | q['rap_imm_MBNL1_am'].notna()]
print('\n== cellule singole dei malati: MBNL1, log2(cellule normali / cellule tumorali)'); print(q[['camp', 'coorte', 'n', 'n_imm', 'n_sos', 'rap_imm_MBNL1_am', 'rap_sos_MBNL1_am']].round(2).to_string(index=False))
print('   mediana: immunitarie %+.2f | di sostegno (endotelio, fibroblasti) %+.2f' % (q.rap_imm_MBNL1_am.median(), q.rap_sos_MBNL1_am.median()))
