import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test N3: genes silenced one by one in LINCS (shRNA consensus signatures). Which ones, when silenced, raise MBNL1 or MBNL2?
# Signatures prepared by lincs_prepare.py (GEO GSE92742) in dati/lincs_prep/ (preparation "lincs" of reproduce/prepare.py).
import numpy as np, pandas as pd
L = DATI + 'lincs_prep/'
X = np.load(L + 'kd_sh.npy'); m = pd.read_csv(L + 'kd_sh.tsv', sep='\t'); g = pd.read_csv(L + 'genes.tsv', sep='\t')
sym = list(g.pr_gene_symbol); assert X.shape == (len(m), len(sym))
out = open(RADICE + 'screens/lincs_knockdown.log', 'w', encoding='utf-8')
def P(*a):
    print(*a); print(*a, file=out)
fe = pd.read_csv(RADICE + 'ewing14/signature_ewing_all_genes.tsv', sep='\t', index_col=0)   # giu = in how many of the 14 comparisons it decreases when the fusion is silenced
P('firme', X.shape, '| geni spenti', m.name.nunique(), '| linee', m.cell.nunique())
def tab(j):
    d = pd.DataFrame({'gene': m.name, 'z': X[:, j]}).groupby('gene').z.agg(['mean', 'count', lambda v: (v > 0).mean()])
    d.columns = ['media', 'linee', 'quota_pos']; return d[d.linee >= 3]
def cand(d):
    c = d[(d.media >= 1) & (d.quota_pos >= 0.75)].copy()
    c['giu14'] = [int(fe.giu[x]) if x in fe.index else -1 for x in c.index]; c['med14'] = [float(fe.med[x]) if x in fe.index else np.nan for x in c.index]
    return c
res = {}
for G in ('MBNL1', 'MBNL2'):
    j = sym.index(G); d = tab(j); res[G] = d
    P('\n==', G, '| geni spenti valutabili', len(d), '| media delle medie %.3f, ds %.3f' % (d.media.mean(), d.media.std()))
    for k in ('MBNL1', 'MBNL2'):
        if k in d.index: P('   controllo: sh%s -> z di %s: media %.2f in %d linee (quota positiva %.2f)' % (k, G, d.media[k], d.linee[k], d.quota_pos[k]))
        else: P('   controllo: sh%s non presente' % k)
    c = cand(d).sort_values('media', ascending=False)
    P('   geni che spenti alzano %s (media >= 1, positivi >= 75%%): %d' % (G, len(c)))
    P(c.head(40).round(2).to_string())
    ok = c[c.giu14 >= 12]
    P('   CANDIDATI (anche giu in >= 12 confronti Ewing su 14):', len(ok), list(ok.index))
    P('   quasi (giu in >= 10 su 14):', list(c[(c.giu14 >= 10) & (c.giu14 < 12)].index))
    d.round(4).to_csv(RADICE + 'screens/lincs_knockdown_%s.csv' % G)
# expected by chance: same rule with 200 measured genes taken at random instead of MBNL
rng = np.random.default_rng(0); n1 = []; n2 = []
for j in rng.choice(len(sym), 200, replace=False):
    c = cand(tab(j)); n1.append(len(c)); n2.append(int((c.giu14 >= 12).sum()))
P('\natteso per caso (200 geni misurati a caso): geni che "alzano" mediana %d (5-95 perc. %d-%d); candidati completi mediana %d, 95 perc. %d, massimo %d'
  % (np.median(n1), np.percentile(n1, 5), np.percentile(n1, 95), np.median(n2), np.percentile(n2, 95), max(n2)))
# the suspects already known
for G in ('MBNL1', 'MBNL2'):
    d = res[G]; P('\nsospetti noti, z di', G, ':')
    for k in ('EZH2', 'HDAC1', 'HDAC2', 'HDAC3', 'KDM1A', 'NKX2-2', 'BCL11B', 'MYBL2', 'E2F1', 'FOXM1', 'PRKCB', 'CELF1', 'EWSR1', 'FLI1', 'STAG2', 'SOX2', 'MYC', 'BRD4', 'CHD4', 'TP53', 'YAP1', 'TEAD1'):
        if k in d.index: P('   sh%-7s media %+.2f  linee %d  quota positiva %.2f' % (k, d.media[k], d.linee[k], d.quota_pos[k]))
out.close()
