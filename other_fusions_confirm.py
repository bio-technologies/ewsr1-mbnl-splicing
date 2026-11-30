import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Candidate 4: in which fusion-gene tumors it holds. Rule in the work log (18/11/2026). usage: gruppi | prova | tutto
import sys, json, glob, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''; modo = sys.argv[1]
C = [  # tumor, study, type, comparison, side 1 regex, control regex
 ('ccs','SRP328539','perdita','DTC1, siRNA',r'^DTC1_siEA',r'^DTC1_siCTRL'),
 ('ccs','SRP474482','perdita','siRNA',r'^siEA',r'^siNeg'),
 ('ccs','SRP310423','perdita','MP-CCS-SY, siRNA',r'MP-CCS-SY siEWS/ATF1',r'MP-CCS-SY siControl'),
 ('mls','SRP337871','perdita','MLS402-91, siRNA',r'siDDIT3',r'siCTRL'),
 ('mls','SRP327483','perdita','1765, shRNA',r'_RNA_1765_shDDIT3',r'_RNA_1765_shSCR'),
 ('mls','SRP327483','perdita','1BD5, shRNA',r'_RNA_1BD5_shDDIT3',r'_RNA_1BD5_shSCR'),
 ('mls','SRP327483','perdita','3AA3, shRNA',r'_RNA_3AA3_shDDIT3',r'_RNA_3AA3_shSCR'),
 ('syn','SRP128693','perdita','shRNA SS18/SSX',r'_SS18\.|_SSX\.',r'_Ren\.'),
 ('syn','SRP126663','perdita','Aska, shRNA',r'^Aska shSSX',r'^Aska shCt'),
 ('syn','SRP126663','perdita','HSSY2, shRNA',r'^HSSY2 shSSX',r'^HSSY2 shCt'),
 ('syn','SRP126663','perdita','SYO1, shRNA',r'^SYO1 shSSX',r'^SYO1 shCt'),
 ('syn','SRP568902','perdita','HSSY, CRISPR',r'^HSSY, sgSSX',r'^HSSY, Empty'),
 ('syn','SRP568902','perdita','SYOI, CRISPR',r'^SYOI, sgSSX',r'^SYOI, Empty'),
 ('syn','SRP126663','inversa','CRL7250 + SS18-SSX',r'^CRL7250 SS18-SSX',r'^CRL7250 naive'),
 ('syn','SRP439429','inversa','hMSC + SS18-SSX1',r'HA-SS18-SSX1',r'empty vector'),
 ('arms','ERP117094','perdita','RH4, shRNA',r'^RH4_shP3F',r'^RH4_shscr'),
 ('arms','SRP427877','perdita','RH4, CRISPR',r'^RH4_sgPAX3-FOXO1',r'^RH4_sgRosa'),
 ('arms','SRP427877','perdita','RH41, CRISPR',r'^RH41_sgPAX3-FOXO1',r'^RH41_sgRosa'),
 ('arms','SRP427877','senza_fusione','RD (senza fusione), CRISPR',r'^RD_sgPAX3-FOXO1',r'^RD_sgRosa'),
 ('arms','SRP427877','senza_fusione','RH18 (senza fusione), CRISPR',r'^RH18_sgPAX3-FOXO1',r'^RH18_sgRosa'),
 ('arms','SRP330273','inversa','HFF + PAX3-FOXO1',r'^HFF-P3F',r'^HFF-PCIG'),
 ('arms','SRP330273','inversa','HFF + PAX7-FOXO1',r'^HFF-P7F',r'^HFF-PCIG'),
 ('asps','SRP295482','perdita','ASPS1, siRNA',r'^siTFE3',r'^siSCR'),
 ('asps','SRP295485','perdita','FU-UR-1, shRNA',r'FU-UR-1, TFE3-3',r'FU-UR-1, SCR'),
 ('asps','SRP402135','perdita','ASPS1, siRNA (2)',r'siTFE3',r'siNC'),
 ('asps','SRP445817','perdita','ASPS-KY, degradazione 24 h',r'KYdTAG_24h',r'KYdTAG_0h'),
 ('nut','SRP439363','inversa','HEK293 + BRD4-NUT',r'BRD4-NUT, biol',r'control, biol'),
]
if modo == 'gruppi':
    E = pd.concat([pd.read_csv(f, sep='\t', dtype=str) for f in glob.glob(D + 'other_fusions/ena_*.tsv')]).drop_duplicates('run_accession'); out = []
    for tu, st, tp, cf, r1, r0 in C:
        q = E[E.secondary_study_accession == st]
        for lato, rx in (('perdita', r1), ('controllo', r0)):
            for r in q[q.sample_title.fillna('').str.contains(rx, regex=True)].itertuples(): out.append((tu, st, tp, cf, lato, r.run_accession, r.sample_title, r.sample_alias))
    G = pd.DataFrame(out, columns=['tumore', 'studio', 'tipo', 'confronto', 'lato', 'run', 'titolo', 'alias']); G.to_csv(D + 'other_fusions/groups.csv', index=False)
    print(G.groupby(['tumore', 'studio', 'tipo', 'confronto', 'lato'], sort=False).run.count().unstack().to_string()); print('campioni distinti', G.run.nunique()); raise SystemExit
import logan_psi as L
G = pd.read_csv(D + 'other_fusions/groups.csv'); P = L.P; seg = P.segno.values; n_ev = len(P)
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
O.to_csv(D + 'other_fusions/result.csv', index=False); json.dump(es, open(D + 'other_fusions/result.json', 'w'), indent=1)
