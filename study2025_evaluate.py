import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test NL (rule in the work log, 29/11/2026): panel T and S and fusion RNA (same formulas as ewing_silencing_confirm.py and ewing_dose_effect.py)
# in the 24 runs of GSE293629; duplicates with SRP300739 recognized by the number of reads and bases (identical) and by the measurements.
# usage: python study2025_evaluate.py  -> study2025/result.log, study2025/result.csv
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
P = pd.read_csv(RADICE + 'signature_panel.csv'); seg = P.segno.values; n_ev = len(P); dKD = P.dKD.values
C = pd.read_csv(RADICE + 'study2025/runs.tsv', sep='\t')
C['linea'] = C.sample_title.str.extract(r'^(CHLA-10|RD-ES|SK-N-MC|MHH|TC-71)')[0]; C['lato'] = np.where(C.sample_title.str.contains('KD|siEF1'), 'spento', 'acceso')
V = pd.read_csv(RADICE + 'study2025/old_SRP300739.tsv', sep='\t')
dop = C.merge(V, on=['read_count', 'base_count'], suffixes=('', '_vecchia'))
print(f'doppioni (stesso numero di letture e di basi di una corsa di SRP300739): {len(dop)} corse su {len(C)}')
q = {r: json.load(open(RADICE + f'study2025/results/{r}.json')) for r in C.run_accession}
err = [r for r, x in q.items() if 'errore' in x]; print('corse con errore:', err)
# check: duplicate runs give the same panel measures already saved for SRP300739 (logan_psi.py)
dif = []
for r in dop.itertuples():
    f = RADICE + f'logan/{r.run_accession_vecchia}.json'
    if not _os.path.exists(f) or 'errore' in q[r.run_accession]: continue
    o = json.load(open(f)); c = q[r.run_accession]['c']
    for n in range(n_ev):
        a = o[str(n)]; dif += [abs(c.get(f'P|{n}|inc', 0) - a[0]), abs(c.get(f'P|{n}|sk', 0) - a[1])]
print(f'controllo sulle corse doppie: {len(dif)} valori del pannello confrontati con le misure di SRP300739, differenza massima {max(dif) if dif else float("nan"):.4f}')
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
E = pd.read_csv(RADICE + 'study2025/expression.csv').set_index('linea')
out = []
for lin, g in C.groupby('linea', sort=False):
    ti, ts, ap = somma(g[g.lato == 'spento'].run_accession); ci, cs, ac = somma(g[g.lato == 'acceso'].run_accession)
    ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum())
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]
    T = o.mean() / (o.std(ddof=1) / np.sqrt(n)) if n >= 10 else np.nan; r = np.abs(dKD[ok]) * seg[ok]; S = (d * r).sum() / (r ** 2).sum() if n >= 10 else np.nan
    tot = {k: ac.get(k, 0) + ap.get(k, 0) for k in set(ac) | set(ap) if k[0] == 'F'}; j = max(tot, key=tot.get) if tot else None
    Fc = ac.get(j, 0) / max(ew5(ac), 1e-9) if j else np.nan; Fp = ap.get(j, 0) / max(ew5(ap), 1e-9) if j else np.nan
    e = E.loc[lin]; doppio = lin in ('SK-N-MC', 'MHH', 'TC-71')
    out.append(dict(linea=lin, doppio=doppio, n=f"{int((g.lato == 'spento').sum())} contro {int((g.lato == 'acceso').sum())}", esoni=n, T=T, p_neg=stats.t.cdf(T, n - 1) if n >= 10 else np.nan, S=S,
                    verso_adulto=int((o < 0).sum()), giunzione=(j or '')[2:], cop_acceso=ac.get(j, 0) if j else 0, F_acceso=Fc, F_spento=Fp, K=np.log2((Fp + .005) / (Fc + .005)),
                    NR0B1=e.NR0B1, NKX2_2=e.NKX2_2, MBNL1=e.MBNL1, MBNL2=e.MBNL2, divisione=e.divisione))
R = pd.DataFrame(out); R['valido'] = (R.K < 0) & ((R.NR0B1 <= -1) | (R.NKX2_2 <= -1)); R['quota_MBNL1'] = -0.591 * R.MBNL1 / R.S
R.round(4).to_csv(RADICE + 'study2025/result.csv', index=False); print(R.round(3).to_string(index=False))
N = R[~R.doppio & R.valido]
print(f'\nlinee nuove valide: {len(N)} su {int((~R.doppio).sum())} ({", ".join(N.linea)})')
if len(N):
    rip = all((N['T'] < 0) & (N.p_neg < .05) & (N.S <= -.25) & (N.MBNL2 >= .5)); nonrip = any(N.S > -.10)
    print('CRITERIO:', 'RIPETUTO' if rip else ('NON RIPETUTO' if nonrip else 'IN PARTE'), '(attesi in tutte: T < 0 con p < 0,05, S <= -0,25, MBNL2 >= +0,5)')
