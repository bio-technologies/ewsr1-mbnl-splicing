import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test NL2 (rule in the work log, 29/11/2026): panel T and S and fusion RNA (same formulas as study2025_evaluate.py) in the 24 runs of
# GSE263504 / SRP500373 (TC71 and EW8, siRNA against EWS-FLI1 for 48 hours, 3 vs 3). Then the joint reading of the two studies outside the ten
# (this one and GSE293629: study2025/result.csv). usage: python study2024_evaluate.py  -> study2024/result.log, study2024/result.csv, study2024/combined.csv
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
P = pd.read_csv(RADICE + 'signature_panel.csv'); seg = P.segno.values; n_ev = len(P); dKD = P.dKD.values
C = pd.read_csv(RADICE + 'study2024/runs.tsv', sep='\t')
C['linea'] = C.sample_title.str.extract(r'^(EW8|TC71)')[0]; C['lato'] = np.where(C.sample_title.str.contains('siEF1'), 'spento', 'acceso')
q = {r: json.load(open(RADICE + f'study2024/results/{r}.json')) for r in C.run_accession}
err = [r for r, x in q.items() if 'errore' in x]; print('corse', len(q), '| con errore:', err)
def somma(runs):
    i = np.zeros(n_ev); s = np.zeros(n_ev); a = {}
    for r in runs:
        if 'errore' in q[r]: continue
        c = q[r]['c']
        for n in range(n_ev): i[n] += c.get(f'P|{n}|inc', 0); s[n] += c.get(f'P|{n}|sk', 0)
        for k, v in c.items():
            if k[0] in 'NF': a[k] = a.get(k, 0) + v
    return i, s, a
ew5 = lambda a: np.mean([a.get(f'N|EWSR1|{i}-{i + 1}', 0) for i in range(1, 7)])
E = pd.read_csv(RADICE + 'study2024/expression.csv').set_index('linea'); D = pd.read_csv(RADICE + 'study2024/deseq.tsv', sep='\t').set_index(['linea', 'gene'])
out = []
for lin, g in C.groupby('linea', sort=False):
    ti, ts, ap = somma(g[g.lato == 'spento'].run_accession); ci, cs, ac = somma(g[g.lato == 'acceso'].run_accession)
    ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum())
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]
    T = o.mean() / (o.std(ddof=1) / np.sqrt(n)) if n >= 10 else np.nan; r = np.abs(dKD[ok]) * seg[ok]; S = (d * r).sum() / (r ** 2).sum() if n >= 10 else np.nan
    tot = {k: ac.get(k, 0) + ap.get(k, 0) for k in set(ac) | set(ap) if k[0] == 'F'}; j = max(tot, key=tot.get) if tot else None
    Fc = ac.get(j, 0) / max(ew5(ac), 1e-9) if j else np.nan; Fp = ap.get(j, 0) / max(ew5(ap), 1e-9) if j else np.nan
    e = E.loc[lin]
    out.append(dict(linea=lin, n=f"{g[g.lato == 'spento'].sample_alias.nunique()} contro {g[g.lato == 'acceso'].sample_alias.nunique()}", esoni=n, T=T, p_neg=stats.t.cdf(T, n - 1) if n >= 10 else np.nan, S=S,
                    verso_adulto=int((o < 0).sum()), giunzione=(j or '')[2:], cop_acceso=ac.get(j, 0) if j else 0, F_acceso=Fc, F_spento=Fp, K=np.log2((Fp + .005) / (Fc + .005)),
                    NR0B1=e.NR0B1, NKX2_2=e.NKX2_2, MBNL1=e.MBNL1, MBNL2=e.MBNL2, divisione=e.divisione,
                    MBNL1_deseq=D.loc[(lin, 'MBNL1'), 'log2FC'], MBNL2_deseq=D.loc[(lin, 'MBNL2'), 'log2FC']))
R = pd.DataFrame(out); R['valido'] = (R.K < 0) & ((R.NR0B1 <= -1) | (R.NKX2_2 <= -1)); R['quota_MBNL1'] = -0.591 * R.MBNL1 / R.S
R.round(6).to_csv(RADICE + 'study2024/result.csv', index=False); print(R.round(3).to_string(index=False))
# overall reading of the two studies outside the ten: this one and GSE293629 (only the non-duplicate experiments)
A = pd.read_csv(RADICE + 'study2025/result.csv'); A = A[~A.doppio].copy(); Da = pd.read_csv(RADICE + 'study2025/deseq.tsv', sep='\t').set_index(['linea', 'gene'])
A['MBNL1_deseq'] = [Da.loc[(l, 'MBNL1'), 'log2FC'] for l in A.linea]; A['MBNL2_deseq'] = [Da.loc[(l, 'MBNL2'), 'log2FC'] for l in A.linea]
A['studio'] = 'GSE293629'; R['studio'] = 'GSE263504'
c = ['studio', 'linea', 'n', 'esoni', 'T', 'p_neg', 'S', 'K', 'NR0B1', 'NKX2_2', 'MBNL1', 'MBNL2', 'MBNL1_deseq', 'MBNL2_deseq', 'valido']
I = pd.concat([R[c], A[c]], ignore_index=True); I.round(6).to_csv(RADICE + 'study2024/combined.csv', index=False)
print('\nI DUE STUDI FUORI DAI DIECI (4 esperimenti)'); print(I.round(3).to_string(index=False))
neg = int((I['T'] < 0).sum()); med = I.S.median()
print(f'\nT < 0 in {neg} su {len(I)} | S mediano {med:+.3f} | validi {int(I.valido.sum())} su {len(I)}')
print('LETTURA D\'INSIEME:', 'CONFERMANO' if (neg >= 3 and med <= -.25) else ('NON CONFERMANO' if med > -.10 else 'IN PARTE'), '(attesi: T < 0 in almeno 3 su 4 e S mediano <= -0,25)')
rho, p = stats.spearmanr(I.S, I.MBNL1); print(f'descrittivo: S contro variazione di MBNL1, Spearman {rho:+.2f} (4 punti) | contro MBNL2 {stats.spearmanr(I.S, I.MBNL2)[0]:+.2f}')
