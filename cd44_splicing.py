import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test CD44 (rule in the work log, 00:06 of 24/11/2026): 32-exon panel in A673 CD44-high versus CD99-high cells
# (GSE344416; fusion gene not manipulated). usage: python cd44_splicing.py > results/cd44.log   (the measurements of each run are stored in cd44/psi; the script that read the runs is not in this repository)
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; pd.set_option('display.width', 250)
P = pd.read_csv(D + 'signature_panel.csv'); R = pd.read_csv(D + 'cd44/ena.tsv', sep='\t')
R['pop'] = np.where(R.sample_title.str.contains('CD44'), 'CD44', 'CD99'); R['clone'] = R.sample_title.str.extract(r'clone(\d)')[0]
print('colonne del pannello:', list(P.columns))
dkd = P['dKD'].values if 'dKD' in P else P.iloc[:, -1].values; n = len(P)


def leggi(runs):
    I = np.zeros(n); S = np.zeros(n); let = 0
    for r in runs:
        q = json.load(open(D + f'cd44/psi/{r}_1.json'))
        if 'errore' in q: print('  errore di lettura', r); continue
        let += q.get('letture', 0)
        for i in range(n): a, b = q.get(str(i), (0, 0)); I[i] += a; S[i] += b
    return I, S, let


def confronto(a, b, nome):
    (ia, sa, la), (ib, sb, lb) = leggi(a), leggi(b); ok = (ia + sa >= 10) & (ib + sb >= 10)
    seg = P.segno.values[ok]; d = ia[ok] / (ia[ok] + sa[ok]) - ib[ok] / (ib[ok] + sb[ok]); k = np.abs(dkd[ok]) * seg; o = d * seg   # as ewing_silencing_confirm.py
    T = o.mean() / (o.std(ddof=1) / np.sqrt(len(o))) if len(o) > 2 else np.nan; S = float((d * k).sum() / (k ** 2).sum()) if len(o) else np.nan
    p = stats.t.cdf(T, len(o) - 1) if len(o) > 2 else np.nan
    print(f'{nome}: letture {la / 1e6:.0f} e {lb / 1e6:.0f} milioni | esoni leggibili {int(ok.sum())} su {n} | T {T:+.2f} (p a una coda {p:.4f}) | S {S:+.2f} | esoni verso l\'adulto {int((o < 0).sum())} su {len(o)}')
    return int(ok.sum()), T, S, p


c44 = R[R['pop'] == 'CD44']; c99 = R[R['pop'] == 'CD99']
print(R[['run_accession', 'sample_title', 'pop', 'clone']].to_string(index=False))
ne, T, S, p = confronto(c44.run_accession, c99.run_accession, 'CD44 alte contro CD99 alte, tutte')
cl = [confronto(c44[c44.clone == c].run_accession, c99[c99.clone == c].run_accession, f'  clone {c}') for c in sorted(R.clone.unique())]
if ne < 10: print('-> NON VALUTABILE con queste letture (meno di 10 esoni): leggere i file per intero')
else:
    ok = S <= -.25 and T < 0 and p < .05 and all(x[2] < 0 for x in cl)
    print('->', 'CRITERIO SODDISFATTO' if ok else 'CRITERIO NON SODDISFATTO', '(attesi: S <= -0,25, T < 0 con p < 0,05, S negativo in entrambi i cloni)')
    for nome, dm in (('espressione normalizzata degli autori', .655), ('conteggi grezzi', .30)):
        att = -.591 * dm; print(f'   S atteso dalla sola MBNL1 ({nome}, {dm:+.2f} log2): {att:+.2f} -> quota spiegata {att / S:.2f}' if S < 0 else f'   S atteso {att:+.2f}')
