import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# ChIP-Atlas, "target genes" tables (peaks within +/- 10 kb of the gene start). Rule in the work log (29/11/2026, 00:08).
import pandas as pd, numpy as np
D = RADICE + 'screens/chipatlas/'; out = open(RADICE + 'screens/chipatlas.log', 'w', encoding='utf-8')
def P(*a):
    print(*a); print(*a, file=out)
EW = ('A-673', 'SK-N-MC', 'TC-71', 'TC-32', 'TC71', 'TC32', 'CHLA', 'RD-ES', 'SK-ES', 'MHH-ES', 'POE', 'TTC', 'EW', 'ES-', 'A673', 'EWS')
def an(f, chiavi, geni, pos):
    T = pd.read_csv(D + f, sep='\t', index_col=0); T = T[[c for c in T.columns if '|' in c and not c.endswith('|Average')]]
    cel = pd.Series([c.split('|', 1)[1] for c in T.columns], index=T.columns)
    P('\n===', f, '| geni', T.shape[0], '| esperimenti', T.shape[1], '| tipi di cellula', cel.nunique())
    sel = cel[[any(k in x.upper() for k in chiavi) for x in cel]]
    P('   linee scelte:', dict(sel.value_counts()))
    if not len(sel): P('   nessuna linea'); return
    M = T[sel.index].T.groupby(sel.values).mean().T; R = M.rank(pct=True) * 100; n = M.shape[1]; serve = 3 if n >= 6 else max(1, int(np.ceil(n / 2)))
    passa = ((R >= 90) & (M > 0)).sum(axis=1) >= serve
    P('   regola: nel 10%% piu alto in almeno %d linee su %d | geni che passano: %d su %d (%.1f%%)' % (serve, n, passa.sum(), len(passa), 100 * passa.mean()))
    for g in geni:
        if g not in M.index: P('   %-7s non presente (nessun picco in nessun esperimento)' % g); continue
        P('   %-7s %s | linee con picco %d su %d | nel 10%% alto in %d | %s' % (g, 'controllo' if g in pos else '', (M.loc[g] > 0).sum(), n, ((R.loc[g] >= 90) & (M.loc[g] > 0)).sum(), 'PASSA' if passa[g] else 'non passa'))
        P('           per linea (punteggio medio; percentile): ' + '; '.join('%s %.0f (%.0f)' % (c, M.loc[g, c], R.loc[g, c]) for c in M.columns))
    # fraction of experiments with a peak
    for g in geni:
        if g in T.index: P('   %-7s esperimenti con picco: %d su %d' % (g, (T.loc[g, sel.index] > 0).sum(), len(sel)))
for f in ('FLI1.10.tsv', 'FLI1.5.tsv'): an(f, EW, ['MBNL1', 'MBNL2', 'MBNL3', 'NR0B1', 'NKX2-2', 'CCND1', 'MYBL2', 'PRKCB'], ('NR0B1', 'NKX2-2', 'CCND1'))
an('WT1.10.tsv', ('DSRCT', 'JN-', 'BER', 'BOD'), ['MBNL1', 'MBNL2', 'IGF2', 'WT1', 'CCND1'], ())
an('MYBL2.10.tsv', EW, ['MBNL1', 'MBNL2', 'CCNB1', 'PLK1', 'AURKA'], ('CCNB1', 'PLK1'))
out.close()
