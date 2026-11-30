import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test CC (rule in the work log, 29/11/2026, 01:13): among 5,652 cassette exons, are those that distinguish Ewing cell lines the MBNL ones?
# usage: python ccle_all_exons.py > archs4_lines/cc.log
import sys, re, gzip, numpy as np, pandas as pd
from scipy import stats
from scipy.io import mmread
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; T2 = DATI + 'trascrittomica/'
K = pd.read_csv(D + 'ccle_scores.csv', usecols=['rail_id', 'external_id', 'linea'])
Mo = pd.read_csv(T2 + 'Model.csv'); pul = lambda s: re.sub(r'[^A-Z0-9]', '', str(s).upper()); mappa = {}
for r in Mo.itertuples():
    for n in (r.CellLineName, r.StrippedCellLineName): mappa.setdefault(pul(n), r.ModelID)
K['mid'] = K.linea.map(lambda s: mappa.get(pul(s))); K = K.merge(Mo[['ModelID', 'OncotreePrimaryDisease', 'OncotreeLineage']], left_on='mid', right_on='ModelID').drop_duplicates('mid')
T = pd.read_parquet(D + 'signature_all_exons.parquet').reset_index(drop=True); s = 'SRP186687'
ids = gzip.open(D + f'r3/{s}.ID.gz', 'rt').read().split()[1:]; col = {str(x): j for j, x in enumerate(ids)}
rr = pd.read_csv(D + f'r3/{s}.RR.gz', sep='\t', usecols=['chromosome', 'start', 'end', 'strand']); pos = {(c, a, b, sd): i for i, (c, a, b, sd) in enumerate(zip(rr.chromosome, rr.start, rr.end, rr.strand))}
ix = np.array([[pos.get((r.chr, r.a, r.b, r.strand), -1), pos.get((r.chr, r.c, r.d, r.strand), -1), pos.get((r.chr, r.a, r.d, r.strand), -1)] for r in T.itertuples()])
righe = np.unique(ix[ix >= 0]); mm = mmread(gzip.open(D + f'r3/{s}.MM.gz', 'rb')).tocsr()[righe]; rmap = {int(r): i for i, r in enumerate(righe)}; jx = np.vectorize(lambda v: rmap.get(int(v), -1))(ix)
K['col'] = [col.get(str(a), col.get(str(b), -1)) for a, b in zip(K.rail_id, K.external_id)]; K = K[K.col >= 0].reset_index(drop=True)
V = np.asarray(mm[:, K.col.values].todense()).astype(float); g = lambda k: np.where(jx[:, [k]] >= 0, V[np.maximum(jx[:, k], 0)], 0.0)
inc = (g(0) + g(1)) / 2; sk = g(2); P = np.where(inc + sk >= 20, inc / np.maximum(inc + sk, 1e-9), np.nan)     # exons x lines
print('linee', len(K), '| esoni', P.shape[0], '| esoni leggibili in almeno meta delle linee', int((np.isfinite(P).mean(1) >= .5).sum()))
dk = T.dKD.values if 'dKD' in T else None
c = [x for x in T.columns if x.lower().startswith('dkd') or 'hela' in x.lower() or '293' in x.lower()]; print('colonne dello spegnimento di MBNL:', c)
if {'dKD_HeLa', 'dKD_293T'} <= set(T.columns): a, b = T.dKD_HeLa.values, T.dKD_293T.values
else: a, b = T[c[-2]].values, T[c[-1]].values
mb = np.isfinite(a) & np.isfinite(b) & (np.sign(a) == np.sign(b)) & (np.abs((a + b) / 2) >= .08); segno = np.sign((a + b) / 2); val2 = np.isfinite(a) & np.isfinite(b)
print('esoni di MBNL (rispondono nelle due linee):', int(mb.sum()), '| valutabili nelle due linee', int(val2.sum()))
def bh(p):
    p = np.where(np.isfinite(p), np.asarray(p, float), 1.0); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)
def prova(sel, nome):
    A, B = P[:, sel], P[:, ~sel]; ok = (np.isfinite(A).sum(1) >= max(5, int(.6 * sel.sum()))) & (np.isfinite(B).sum(1) >= 100) & val2
    d = np.nanmedian(A[ok], 1) - np.nanmedian(B[ok], 1); p = np.array([stats.mannwhitneyu(x[np.isfinite(x)], y[np.isfinite(y)]).pvalue for x, y in zip(A[ok], B[ok])]); q = bh(p)
    dist = (np.abs(d) >= .10) & (q < .05); m = mb[ok]; t = np.array([[int((dist & m).sum()), int((dist & ~m).sum())], [int((~dist & m).sum()), int((~dist & ~m).sum())]])
    orr, pf = stats.fisher_exact(t, alternative='greater'); com = dist & m; conc = int((np.sign(d[com]) == segno[ok][com]).sum())
    pb = stats.binomtest(conc, int(com.sum()), .5, alternative='greater').pvalue if com.sum() else np.nan
    print(f'{nome:<34} linee {int(sel.sum()):>3} | esoni valutabili {int(ok.sum())} | distinguono {int(dist.sum())} | di MBNL fra questi {t[0, 0]} su {int(m.sum())} (fra gli altri {t[0, 1]} su {int((~m).sum())}) OR {orr:.1f} p {pf:.4f}'
          f' | verso "perdita di MBNL" {conc} su {int(com.sum())} (p {pb:.3f}) | Spearman differenza-impronta MBNL {stats.spearmanr(d, ((a + b) / 2)[ok])[0]:+.3f}')
    return orr, pf, conc, int(com.sum())
ew = (K.OncotreePrimaryDisease == 'Ewing Sarcoma').values; fib = K.linea.astype(str).str.contains('Hs 8', regex=False).values   # the two fibroblast lines without the fusion
print('\n== criterio: linee di Ewing con fusione contro tutte le altre'); r = prova(ew & ~fib, 'Ewing')
print('   criterio:', 'PASSA' if (r[0] >= 2 and r[1] < .01 and r[3] and r[2] / r[3] >= .7) else 'NON PASSA')
print('\n== specificita: gli altri tipi di tumore con almeno 9 linee')
n = K.OncotreePrimaryDisease.value_counts()
for tipo in n[n >= 9].index:
    if tipo == 'Ewing Sarcoma': continue
    try: prova((K.OncotreePrimaryDisease == tipo).values, tipo[:34])
    except Exception as e: print(tipo, 'errore', e)
