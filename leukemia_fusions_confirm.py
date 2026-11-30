import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test FUSALL, second part: fusions outside sarcomas after 2019 (same procedure as candidate 4). usage: gruppi | prova | tutto
import sys, json, glob, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''; modo = sys.argv[1]
C = [  # FUSALL second part (rule in the work log, 08:52 of 24/11/2026); groups from sample titles only
 ('RUNX1-RUNX1T1','SRP291095','perdita','Kasumi-1, siRNA',r'siRR treated',r'siMM treated'),
 ('RUNX1-RUNX1T1','SRP268835','perdita','Kasumi-1, degradazione 24 h',r'dTAG_24hr',r'dTAG_0hr'),
 ('RUNX1-RUNX1T1','SRP601296','perdita','Kasumi-1, siRNA (LNP), giorno 3',r'^Kasumi-1 cells, LNP/siRE-mod, Day3',r'^Kasumi-1 cells, LNP/siMM-mod, Day3'),
 ('RUNX1-RUNX1T1','SRP601296','perdita','SKNO-1, siRNA (LNP), giorno 3',r'^SKNO-1 cells, LNP/siRE-mod, Day3',r'^SKNO-1 cells, LNP/siMM-mod, Day3'),
 ('MLL-AF4','SRP293797','perdita','modello fetale, CRISPR',r'^crisprMLL-AF4',r'^control_rep'),
 ('PML-RARA','SRP186203','perdita','NB4, shRNA',r'shPR',r'\.Vec\.'),
 ('TMPRSS2-ERG','SRP132915','perdita','VCaP, shRNA',r'^VCaP shERG',r'^VCaP shCt'),
 ('TMPRSS2-ERG','SRP562704','perdita','VCaP, siRNA',r'siERG',r'siCntrl'),
 ('TMPRSS2-ERG','SRP132915','inversa','LNCaP + ERG',r'^LNCaP ERG',r'^LNCaP Empty'),
]
if modo == 'gruppi':
    E = pd.concat([pd.read_csv(f, sep='\t', dtype=str) for f in glob.glob(D + 'leukemia_fusions/ena_*.tsv')]).drop_duplicates('run_accession'); out = []
    for tu, st, tp, cf, r1, r0 in C:
        q = E[E.secondary_study_accession == st]
        for lato, rx in (('perdita', r1), ('controllo', r0)):
            for r in q[q.sample_title.fillna('').str.contains(rx, regex=True)].itertuples(): out.append((tu, st, tp, cf, lato, r.run_accession, r.sample_title, r.sample_alias))
    G = pd.DataFrame(out, columns=['tumore', 'studio', 'tipo', 'confronto', 'lato', 'run', 'titolo', 'alias']); G.to_csv(D + 'leukemia_fusions/groups2.csv', index=False)
    print(G.groupby(['tumore', 'studio', 'tipo', 'confronto', 'lato'], sort=False).run.count().unstack().to_string()); print('campioni distinti', G.run.nunique()); raise SystemExit
import logan_psi as L
G = pd.read_csv(D + 'leukemia_fusions/groups2.csv'); P = L.P; seg = P.segno.values; n_ev = len(P)
runs = sorted(set(G.run))
if modo == 'prova': runs = [G[G.studio == s].run.iloc[0] for s in G.studio.unique()]
with ThreadPoolExecutor(4) as ex: R = dict(zip(runs, ex.map(L.quantifica, runs)))
print('run con errore:', {r: q for r, q in R.items() if 'errore' in q})
if modo == 'prova':
    for r in runs:
        q = R[r]; print(G[G.run == r].studio.iloc[0], r, 'eventi con copertura >= 10:', sum(1 for n in range(n_ev) if q[str(n)][0] + q[str(n)][1] >= 10) if 'errore' not in q else q)
    raise SystemExit
def somma(rr):
    i = np.zeros(n_ev); s = np.zeros(n_ev)
    for r in rr:
        q = R[r]
        if 'errore' in q: continue
        for n in range(n_ev): i[n] += q[str(n)][0]; s[n] += q[str(n)][1]
    return i, s
out = []
for (tu, st, tipo, nome), g in G.groupby(['tumore', 'studio', 'tipo', 'confronto'], sort=False):
    ti, ts = somma(g[g.lato == 'perdita'].run); ci, cs = somma(g[g.lato == 'controllo'].run)
    ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum()); n1, n0 = int((g.lato == 'perdita').sum()), int((g.lato == 'controllo').sum())
    if n < 10: out.append((tu, st, tipo, nome, n, np.nan, np.nan, np.nan, n1, n0)); continue
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]; T = o.mean() / (o.std(ddof=1) / np.sqrt(n))
    r = np.abs(P.dKD.values[ok]) * seg[ok]; S = (d * r).sum() / (r ** 2).sum()
    out.append((tu, st, tipo, nome, n, T, S, stats.t.cdf(T, n - 1), n1, n0))
O = pd.DataFrame(out, columns=['tumore', 'studio', 'tipo', 'confronto', 'eventi', 'T', 'S', 'p_neg', 'n_lato1', 'n_ctrl'])
pd.set_option('display.width', 220); print(O.round(3).to_string(index=False)); es = {}
for tu in O.tumore.unique():
    v = O[(O.tumore == tu) & (O.tipo == 'perdita') & O['T'].notna()].copy()
    if len(v) < 3 or v.studio.nunique() < 2: es[tu] = 'dati insufficienti'; print(f"\n{tu}: confronti {len(v)}, studi {v.studio.nunique()} -> DATI INSUFFICIENTI", v[['confronto', 'T', 'S']].round(2).to_dict('records')); continue
    v['z'] = stats.norm.ppf(v.p_neg.clip(1e-12, 1 - 1e-12)); zs = v.groupby('studio').z.mean(); z = zs.sum() / np.sqrt(len(zs)); p = stats.norm.cdf(z); neg = (v['T'] < 0).mean(); Sm = v.S.median()
    e = 'VALE' if (p < .01 and neg >= .7 and Sm <= -.25) else ('NON VALE' if (Sm > -.10 and p > .05) else 'INCERTO'); es[tu] = e
    print(f"\n{tu}: confronti {len(v)} da {len(zs)} studi | negativi {int((v['T'] < 0).sum())} | S mediano {Sm:+.2f} | z per studio {z:+.2f} (p {p:.2g}) -> {e}")
O.to_csv(D + 'leukemia_fusions/result2.csv', index=False); json.dump(es, open(D + 'leukemia_fusions/result2.json', 'w'), indent=1)
