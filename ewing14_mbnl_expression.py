import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Confirmation that "splicing follows MBNL1" on the 14 experiments after 2019, with ARCHS4 v2.6 gene counts.
# Rule in the work log (18/11/2026), fixed before reading the counts. S is the one already measured from Logan.
import sys, os, json, numpy as np, pandas as pd, h5py
from scipy.stats import spearmanr, rankdata
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''
H5 = DATI + 'archs4/human_gene_v2.6.h5'
GENI = ['MBNL1', 'MBNL2', 'MKI67', 'CCNB1', 'PLK1', 'CDC20', 'AURKA', 'NR0B1', 'NKX2-2', 'FLI1', 'MYBL2', 'MBNL3']
DIV = ['MKI67', 'CCNB1', 'PLK1', 'CDC20', 'AURKA']

G = pd.read_csv(D + 'ewing14/groups_gsm.csv')
T = pd.DataFrame(json.load(open(D + 'ew_result_dedup.json'))['tabella'])
# SRP185614 is not on GEO: the same six samples deposited in GSE164372 ("A673 (ASP14), 7 giorni")
dup = G[(G.studio == 'SRP300739') & (G.confronto == 'A673 (ASP14), 7 giorni')]
grp = {}
for _, r in T.iterrows():
    if r.studio == 'SRP185614':
        g = dup
    else:
        g = G[(G.studio == r.studio) & (G.confronto == r.confronto)]
    grp[(r.studio, r.confronto)] = (sorted(set(g[g.lato == 'perdita'].gsm)), sorted(set(g[g.lato == 'controllo'].gsm)))
tutti = sorted({x for a, b in grp.values() for x in a + b})
print('confronti', len(grp), '| campioni GEO distinti', len(tutti))

fc = D + 'ewing14/counts.npy'
if not os.path.exists(fc):
    with h5py.File(H5, 'r') as f:
        gsm = f['meta/samples/geo_accession'][:].astype(str)
        sym = f['meta/genes/symbol'][:].astype(str)
        pos = pd.Series(np.arange(len(gsm)), index=gsm)
        manc = [x for x in tutti if x not in pos.index]
        assert not manc, manc
        idx = np.sort(pos[tutti].values)
        m = f['data/expression']
        X = (m[:, idx].T if m.shape[0] == len(sym) else m[idx, :]).astype(np.int64)
        info = pd.DataFrame({'gsm': gsm[idx]})
        for k in ('title', 'series_id', 'singlecellprobability', 'library_selection', 'source_name_ch1'):
            if k in f['meta/samples']:
                v = f['meta/samples/' + k][:][idx]
                info[k] = v.astype(str) if v.dtype.kind in 'OS' else v
    info['tot'] = X.sum(1)
    np.save(fc, X); info.to_csv(D + 'ewing14/samples.tsv', sep='\t', index=False)
    open(D + 'ewing14/genes.txt', 'w').write('\n'.join(sym))
X = np.load(fc); info = pd.read_csv(D + 'ewing14/samples.tsv', sep='\t'); sym = np.array(open(D + 'ewing14/genes.txt').read().split('\n'))
riga = {g: i for i, g in enumerate(info.gsm)}
print('letture per campione: min %.1f M, mediana %.1f M, max %.1f M' % (info.tot.min() / 1e6, info.tot.median() / 1e6, info.tot.max() / 1e6))
print('conteggi interi:', bool((X == np.round(X)).all()))

def col(g):
    j = np.where(sym == g)[0]
    if len(j) == 0: return None
    return j[np.argmax(X[:, j].sum(0))]
cg = {g: col(g) for g in GENI}
print('geni trovati:', {g: (c is not None) for g, c in cg.items()})

out = []
for (st, cf), (a, b) in grp.items():
    ia = [riga[x] for x in a]; ib = [riga[x] for x in b]
    ca = X[ia].sum(0); cb = X[ib].sum(0)
    r = {'studio': st, 'confronto': cf, 'n': f'{len(a)}v{len(b)}', 'S': float(T[(T.studio == st) & (T.confronto == cf)].S.iloc[0]),
         'T': float(T[(T.studio == st) & (T.confronto == cf)]['T'].iloc[0]), 'lab': T[(T.studio == st) & (T.confronto == cf)].lab.iloc[0]}
    for g, c in cg.items():
        if c is None: r[g] = np.nan; continue
        pa = ca[c] / ca.sum() * 1e6; pb = cb[c] / cb.sum() * 1e6
        r[g] = float(np.log2((pa + 1) / (pb + 1))); r['cpm_' + g] = round(float(pb), 1)
    r['div'] = float(np.mean([r[g] for g in DIV]))
    out.append(r)
R = pd.DataFrame(out)
pd.set_option('display.width', 260); pd.set_option('display.max_columns', 40)
print(R[['studio', 'confronto', 'n', 'S', 'MBNL1', 'MBNL2', 'div', 'NR0B1', 'NKX2-2', 'FLI1', 'MYBL2']].round(2).to_string(index=False))
print('CPM nel controllo (mediana tra i confronti): MBNL1 %.0f, MBNL2 %.0f, NR0B1 %.0f, NKX2-2 %.0f' % (R.cpm_MBNL1.median(), R.cpm_MBNL2.median(), R.cpm_NR0B1.median(), R['cpm_NKX2-2'].median()))

# validity
val = ((R.NR0B1 <= -1) | (R['NKX2-2'] <= -1)).mean()
print('\nVALIDITA: NR0B1 o NKX2-2 giu di almeno 1 in %d confronti su %d (%.0f%%; serve >= 80%%)' % (((R.NR0B1 <= -1) | (R['NKX2-2'] <= -1)).sum(), len(R), 100 * val))

rng = np.random.default_rng(0)
def perm(x, y, n=200000):
    r0 = spearmanr(x, y)[0]; rx = rankdata(x); ry = rankdata(y); c = 0
    rx = rx - rx.mean(); ry0 = ry - ry.mean(); den = np.sqrt((rx ** 2).sum() * (ry0 ** 2).sum())
    P = np.array([rng.permutation(ry0) for _ in range(n)])
    rr = P @ rx / den
    return r0, float((rr <= r0).mean()), float((np.abs(rr) >= abs(r0)).mean())
print('\nTRA I 14 CONFRONTI (Spearman con S; p a una coda nel verso negativo, p a due code)')
ris = {}
for g in ['MBNL1', 'MBNL2', 'div', 'NR0B1', 'NKX2-2', 'FLI1', 'MYBL2']:
    r0, p1, p2 = perm(R[g].values, R.S.values); ris[g] = (r0, p1, p2)
    print('  %-7s rho %+.2f  p una coda %.4f  p due code %.4f' % (g, r0, p1, p2))
print('MBNL1 sale in %d confronti su %d; MBNL2 sale in %d' % ((R.MBNL1 > 0).sum(), len(R), (R.MBNL2 > 0).sum()))

Rs = R.groupby('studio')[['S', 'MBNL1', 'MBNL2', 'div', 'NR0B1']].mean()
print('\nUN VALORE PER STUDIO (%d studi)' % len(Rs))
print(Rs.round(2).to_string())
for g in ['MBNL1', 'MBNL2', 'div', 'NR0B1']:
    r0, p1, p2 = perm(Rs[g].values, Rs.S.values, 100000)
    print('  %-7s rho %+.2f  p una coda %.4f  p due code %.4f' % (g, r0, p1, p2))

# regression on ranks
Z = np.column_stack([rankdata(R[g].values) for g in ['MBNL1', 'MBNL2', 'div']]); Z = (Z - Z.mean(0)) / Z.std(0)
y = rankdata(R.S.values); y = (y - y.mean()) / y.std()
b = np.linalg.lstsq(Z, y, rcond=None)[0]
print('\nregressione sui ranghi di S: MBNL1 %+.2f, MBNL2 %+.2f, divisione %+.2f' % tuple(b))

n_ok = len(R); n_st = R.studio.nunique()
conf = bool(val >= 0.8 and n_ok >= 10 and n_st >= 7 and ris['MBNL1'][0] < 0 and ris['MBNL1'][1] < 0.05)
print('\nESITO: confronti valutabili %d (>= 10), studi %d (>= 7), validita %.0f%%, rho MBNL1 %+.2f, p una coda %.4f ->' % (n_ok, n_st, 100 * val, ris['MBNL1'][0], ris['MBNL1'][1]), 'CONFERMATO' if conf else 'NON CONFERMATO')
R.to_csv(D + 'ewing14/result_comparisons.csv', index=False)
json.dump({'validita': float(val), 'confronti': int(n_ok), 'studi': int(n_st), 'spearman': {g: {'rho': v[0], 'p_una_coda': v[1], 'p_due_code': v[2]} for g, v in ris.items()},
           'mbnl1_sale': int((R.MBNL1 > 0).sum()), 'regressione_ranghi': {'MBNL1': float(b[0]), 'MBNL2': float(b[1]), 'div': float(b[2])}, 'confermato': conf}, open(D + 'ewing14/result.json', 'w'), indent=1)
