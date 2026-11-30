import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test ANA2 (rule in the work log, 29/11/2026, 08:33): MYCN silenced or expressed, studies after 2019, panel from Logan. usage: gruppi | prova | tutto
import sys, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; modo = sys.argv[1]
C = [('SRP336037', 'perdita', 'IMR32, siRNA', r'^IMR32_SiMYCN_2_', r'^IMR32_SiCTR_'),
     ('SRP398213', 'perdita', 'SHEP Tet21N, doxiciclina', r'Dox siControl', r'DMSO siControl'),
     ('ERP125499', 'perdita_wilms', 'Wilms Wit49, siRNA', r'^Wit siMYCN', r'^Wit Control'),
     ('ERP125499', 'perdita_wilms', 'Wilms 17.94, siRNA', r'^17\.94 siMYCN', r'^17\.94 Control'),
     ('SRP331350', 'accensione', 'SK-N-AS, 120 h', r'120h-Tet', r'120h-ETOH'),
     ('SRP331351', 'accensione', 'SK-N-AS, 240 h', r'240h-Tet', r'240h-ETOH'),
     ('SRP386932', 'accensione', 'SHEP, 48 h', r'_Dox_48h', r'_Ctrl_48h'),
     ('SRP464260', 'accensione', 'C8', r'^C8_SN_MYCN_plusDOX_rep', r'^C8_SN_MYCN_minusDOX_rep')]
if modo == 'gruppi':
    E = pd.read_csv(D + 'myc_mycn/ena_mycn.tsv', sep='\t', dtype=str); out = []
    for st, tp, cf, r1, r0 in C:
        q = E[E.secondary_study_accession == st]
        for lato, rx in (('perdita', r1), ('controllo', r0)):
            for r in q[q.sample_title.fillna('').str.contains(rx, regex=True)].itertuples(): out.append((st, tp, cf, lato, r.run_accession, r.sample_title))
    G = pd.DataFrame(out, columns=['studio', 'tipo', 'confronto', 'lato', 'run', 'titolo']); G.to_csv(D + 'myc_mycn/groups2.csv', index=False)
    print(G.groupby(['studio', 'tipo', 'confronto', 'lato'], sort=False).run.count().unstack().to_string()); raise SystemExit
import logan_psi as L
G = pd.read_csv(D + 'myc_mycn/groups2.csv'); P = L.P; seg = P.segno.values; n_ev = len(P); runs = sorted(set(G.run))
if modo == 'prova': runs = [G[G.studio == s].run.iloc[0] for s in G.studio.unique()]
with ThreadPoolExecutor(4) as ex: R = dict(zip(runs, ex.map(L.quantifica, runs)))
print('corse con errore:', {r: q for r, q in R.items() if 'errore' in q})
if modo == 'prova':
    for r in runs: q = R[r]; print(G[G.run == r].studio.iloc[0], r, 'esoni con copertura >= 10:', sum(1 for n in range(n_ev) if q[str(n)][0] + q[str(n)][1] >= 10) if 'errore' not in q else q)
    raise SystemExit
def somma(rr):
    i = np.zeros(n_ev); s = np.zeros(n_ev)
    for r in rr:
        q = R[r]
        if 'errore' in q: continue
        for n in range(n_ev): i[n] += q[str(n)][0]; s[n] += q[str(n)][1]
    return i, s
out = []
for (st, tipo, nome), g in G.groupby(['studio', 'tipo', 'confronto'], sort=False):
    ti, ts = somma(g[g.lato == 'perdita'].run); ci, cs = somma(g[g.lato == 'controllo'].run); ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum())
    if n < 10: out.append((st, tipo, nome, n, np.nan, np.nan, np.nan)); continue
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]; T = o.mean() / (o.std(ddof=1) / np.sqrt(n)); r = np.abs(P.dKD.values[ok]) * seg[ok]
    out.append((st, tipo, nome, n, T, (d * r).sum() / (r ** 2).sum(), stats.t.cdf(T, n - 1)))
O = pd.DataFrame(out, columns=['studio', 'tipo', 'confronto', 'esoni', 'T', 'S', 'p_neg']); O.to_csv(D + 'myc_mycn/result2.csv', index=False); pd.set_option('display.width', 200); print(O.round(3).to_string(index=False))
# verdict: 2 new + 2 from the archive (SRP078495 T +0,92 S +0,09 on 24 exons; SRP163491 T +0,68 S +0,03 on 16)
v = pd.concat([O[O.tipo == 'perdita'][['studio', 'T', 'S', 'esoni']], pd.DataFrame({'studio': ['SRP078495', 'SRP163491'], 'T': [0.92, 0.68], 'S': [0.09, 0.03], 'esoni': [24, 16]})]).dropna()
z = stats.norm.ppf(stats.t.cdf(v['T'], v.esoni - 1)); Z = z.sum() / np.sqrt(len(z)); p = stats.norm.cdf(Z); Sm = v.S.median(); neg = (v['T'] < 0).mean()
print(f"\nMYCN spento nel neuroblastoma, archivio + nuovi: confronti {len(v)} | T<0 in {int((v['T'] < 0).sum())} | S mediano {Sm:+.2f} | z per studio {Z:+.2f} (p {p:.3f}) ->", 'VALE' if (p < .01 and neg >= .7 and Sm <= -.25) else ('NON VALE' if (Sm > -.10 and p > .05) else 'INCERTO'))
a = O[O.tipo == 'accensione'].dropna(); print(f"accensioni: T > 0 in {int((a['T'] > 0).sum())} su {len(a)} | S mediano {a.S.median():+.2f}")
