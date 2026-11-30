import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test STATO2 (rule in the work log, 23:58 of 23/11/2026): within Ewing, the experiments with more state change (EMT signature
# of MSigDB Hallmark) have a larger part of the shift not explained by MBNL1? usage: python state_vs_residual.py > results/state_vs_residual.log
import sys, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; pd.set_option('display.width', 250)
src = open(D + 'compare_contexts.py', encoding='utf-8').read().split('\n'); fine = [k for k, l in enumerate(src) if l.startswith("M['MBNL1']=")][0]
exec('\n'.join(src[1:fine + 1]).replace("sys.stdout.reconfigure(encoding='utf-8')", ''))
# from compare_contexts.py: L = changes (log2), B = CPM in controls, M = comparison table, s = symbols, ix = index
M['E'] = np.where(M.tipo == 'perdita', -M.S, M.S); sg = np.where(M.tipo == 'perdita', 1.0, -1.0); Lo = L * sg[:, None]
M['dM1'] = Lo[:, ix['MBNL1']]; M['ecc'] = M.E - .591 * M.dM1
Lc = Lo - np.median(Lo, axis=1, keepdims=True)                      # centered on the comparison median
gm = {l.split('\t')[0]: [x for x in l.rstrip('\n').split('\t')[2:] if x] for l in open(D + 'insiemi/MSigDB_Hallmark_2020.gmt', encoding='utf-8')}
emt = [ix[g] for g in gm['Epithelial Mesenchymal Transition'] if g in ix]; pro = [ix[g] for g in sorted(set(gm['E2F Targets']) | set(gm['G2-M Checkpoint'])) if g in ix]
print(f'geni {len(s)} | EMT presenti {len(emt)} su 200 | proliferazione {len(pro)}')
M['S1'] = Lc[:, emt].mean(1); M['S2'] = Lc[:, pro].mean(1); M['dM1c'] = Lc[:, ix['MBNL1']]; M['dM2'] = Lc[:, ix['MBNL2']]
P = (M.tipo == 'perdita').values & M.S.notna().values; ew = (M.tumore == 'ewing').values
rg = np.random.default_rng(0); lev = np.log2(np.median(B, axis=0) + 1); dec = pd.qcut(pd.Series(lev).rank(method='first'), 10, labels=False).values
conta = pd.Series(dec[emt]).value_counts(); fuori = np.ones(len(s), bool); fuori[emt] = False; byd = {d: np.flatnonzero((dec == d) & fuori) for d in range(10)}


def uno(m, nome, soglia):
    x = M.S1.values[m]; y = M.ecc.values[m]; r = stats.spearmanr(x, y)[0]; n = int(m.sum())
    rx, ry = stats.rankdata(x), stats.rankdata(y); p = (sum(np.corrcoef(rg.permutation(rx), ry)[0, 1] >= r for _ in range(20000)) + 1) / 20001
    nul = np.array([stats.spearmanr(Lc[np.ix_(m, np.concatenate([rg.choice(byd[d], int(c), replace=False) for d, c in conta.items()]))].mean(1), y)[0] for _ in range(1000)])
    q = float((nul >= r).mean())
    print(f'\n== {nome}: {n} confronti | Spearman S1-eccesso {r:+.3f}, p a una coda {p:.4f} (atteso >= {soglia:+.2f}) | insiemi a caso: mediana {np.median(nul):+.3f}, 95 percentile {np.percentile(nul, 95):+.3f}; fanno uguale o meglio il {q:.1%}')
    st = M.studio.values[m]; loo = [stats.spearmanr(x[st != k], y[st != k])[0] for k in sorted(set(st)) if (st != k).sum() >= 5]
    if loo: print(f'   togliendo uno studio alla volta: da {min(loo):+.3f} a {max(loo):+.3f}')
    print(f'   specificita\': S1 contro variazione di MBNL1 {stats.spearmanr(x, M.dM1.values[m])[0]:+.3f}; contro MBNL2 {stats.spearmanr(x, M.dM2.values[m])[0]:+.3f}; contro lo spostamento totale {stats.spearmanr(x, M.E.values[m])[0]:+.3f}')
    print(f'   eccesso contro variazione di MBNL1 {stats.spearmanr(y, M.dM1.values[m])[0]:+.3f} | proliferazione (S2) contro eccesso {stats.spearmanr(M.S2.values[m], y)[0]:+.3f}')
    return r, p, q, (min(loo) if loo else np.nan)


r, p, q, lo = uno(P & ew, 'Ewing, gene di fusione spento (criterio)', .46)
print('   ->', 'CRITERIO SODDISFATTO' if r >= .46 and p < .05 and q <= .05 and lo >= .30 else 'CRITERIO NON SODDISFATTO', '(attesi: >= +0,46 con p < 0,05; insiemi a caso <= 5%; minimo togliendone uno >= +0,30)')
r2, p2, q2, _ = uno(P & ~ew, 'altri tumori da fusione, gene spento (ripetizione)', .37)
print('   ->', 'RIPETUTA' if r2 >= .37 and p2 < .05 else 'NON RIPETUTA')
z = M[P & ~ew].copy(); z['S1c'] = z.S1 - z.groupby('tumore').S1.transform('median'); z['eccc'] = z.ecc - z.groupby('tumore').ecc.transform('median')
print(f'   centrato dentro il tipo di tumore: {stats.spearmanr(z.S1c, z.eccc)[0]:+.3f}')
d = (M.tumore == 'dsrct').values & P
if d.sum() >= 6: print(f'   solo DSRCT ({int(d.sum())}): {stats.spearmanr(M.S1[d], M.ecc[d])[0]:+.3f}')
print('\nvalori per confronto (spegnimenti):')
print(M[P][['tumore', 'studio', 'confronto', 'E', 'dM1', 'ecc', 'S1', 'S2', 'dM2']].sort_values(['tumore', 'S1']).round(2).to_string(index=False))
