import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Candidate 3 (DSRCT, EWSR1::WT1): groups from titles, measurement from Logan, verdict according to the rule in the work log (18/11/2026).
# usage: python dsrct_silencing_confirm.py gruppi | prova | tutto
import sys, json, re, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''
modo = sys.argv[1]
if modo == 'gruppi':
    E = pd.read_csv(D + 'dsrct/ena.tsv', sep='\t', dtype=str); out = []
    def agg(st, tipo, conf, lato, q):
        for r in q.itertuples(): out.append((st, tipo, conf, lato, r.run_accession, r.sample_title))
    q = E[E.secondary_study_accession == 'SRP221999']
    agg('SRP221999', 'perdita', 'BER, siRNA', 'perdita', q[q.sample_title.str.startswith('Bsi')]); agg('SRP221999', 'perdita', 'BER, siRNA', 'controllo', q[q.sample_title.str.startswith('Bneg')])
    agg('SRP221999', 'perdita', 'JN, siRNA', 'perdita', q[q.sample_title.str.startswith('JNsi')]); agg('SRP221999', 'perdita', 'JN, siRNA', 'controllo', q[q.sample_title.str.startswith('JNN')])
    q = E[E.secondary_study_accession == 'SRP396315']
    agg('SRP396315', 'perdita', 'JN, shRNA', 'perdita', q[q.sample_title.str.startswith('JN-DSRCT1.shEWSWT1')])
    agg('SRP396315', 'perdita', 'JN, shRNA', 'controllo', q[q.sample_title.str.startswith('JN-DSRCT1.control') | q.sample_title.str.startswith('JN-DSRCT1.shGFP')])
    for iso in ['EWSWT1+KTS-KTS', 'EWSWT1+KTS', 'EWSWT1-KTS']:
        agg('SRP396315', 'inversa', 'MeT-5A, ' + iso, 'perdita', q[q.sample_title.str.startswith('MeT-5A.' + iso + '.RNAseq')])   # "perdita" here = side with the gene expressed
        agg('SRP396315', 'inversa', 'MeT-5A, ' + iso, 'controllo', q[q.sample_title.str.startswith('MeT-5A.control')])
    q = E[E.secondary_study_accession == 'SRP480141']
    for l in ['BER-DSRCT', 'BOD-DSRCT', 'JN-DSRCT-1', 'SK-DSRCT2']:
        agg('SRP480141', 'perdita', l + ', shRNA dox', 'perdita', q[q.sample_title.str.startswith(l + ' shWT1 +dox')]); agg('SRP480141', 'perdita', l + ', shRNA dox', 'controllo', q[q.sample_title.str.startswith(l + ' shWT1 -dox')])
    for iso in ['E+/-KTS', 'E+KTS', 'E-KTS']:
        agg('SRP480141', 'inversa', 'LP9, ' + iso, 'perdita', q[q.sample_title.str.startswith('LP9 ' + iso + ' ')])
        agg('SRP480141', 'inversa', 'LP9, ' + iso, 'controllo', q[q.sample_title.str.startswith('LP9 GFP') | q.sample_title.str.startswith('LP9 ctrl')])
    q = E[E.secondary_study_accession == 'SRP509744']
    agg('SRP509744', 'perdita', 'JN, siRNA', 'perdita', q[q.sample_title.str.contains('siEWSR1')]); agg('SRP509744', 'perdita', 'JN, siRNA', 'controllo', q[q.sample_title.str.contains('siCTRL')])
    G = pd.DataFrame(out, columns=['studio', 'tipo', 'confronto', 'lato', 'run', 'titolo']); G.to_csv(D + 'dsrct/groups.csv', index=False)
    print(G.groupby(['studio', 'tipo', 'confronto', 'lato']).run.count().unstack().to_string()); print('campioni distinti', G.run.nunique()); raise SystemExit
import logan_psi as L
G = pd.read_csv(D + 'dsrct/groups.csv'); P = L.P; seg = P.segno.values; n_ev = len(P)
runs = sorted(set(G.run))
if modo == 'prova': runs = [G[G.studio == s].run.iloc[0] for s in G.studio.unique()]
with ThreadPoolExecutor(4) as ex: R = dict(zip(runs, ex.map(L.quantifica, runs)))
print('run con errore:', [r for r, q in R.items() if 'errore' in q])
if modo == 'prova':
    for r in runs:
        q = R[r]; print(r, 'eventi con copertura >= 10:', sum(1 for n in range(n_ev) if q[str(n)][0] + q[str(n)][1] >= 10) if 'errore' not in q else q)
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
    ti, ts = somma(g[g.lato == 'perdita'].run); ci, cs = somma(g[g.lato == 'controllo'].run)
    ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum()); npd, nc = int((g.lato == 'perdita').sum()), int((g.lato == 'controllo').sum())
    if n < 10: out.append((st, tipo, nome, n, np.nan, np.nan, np.nan, npd, nc)); continue
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]; T = o.mean() / (o.std(ddof=1) / np.sqrt(n))
    r = np.abs(P.dKD.values[ok]) * seg[ok]; S = (d * r).sum() / (r ** 2).sum()
    out.append((st, tipo, nome, n, T, S, stats.t.cdf(T, n - 1), npd, nc))
O = pd.DataFrame(out, columns=['studio', 'tipo', 'confronto', 'eventi', 'T', 'S', 'p_neg', 'n_lato1', 'n_ctrl'])
pd.set_option('display.width', 200); print(O.round(3).to_string(index=False))
v = O[(O.tipo == 'perdita') & O['T'].notna()].copy(); v['z'] = stats.norm.ppf(v.p_neg.clip(1e-12, 1 - 1e-12))
zs = v.groupby('studio').z.mean(); zst = zs.sum() / np.sqrt(len(zs))
a = stats.norm.cdf(zst) < .01; b = (v['T'] < 0).mean() >= .7; c = len(v) >= 3 and v.studio.nunique() >= 3; d_ = v.S.median() <= -.25
print(f"\nPERDITA: confronti valutabili {len(v)} da {v.studio.nunique()} studi | negativi {int((v['T'] < 0).sum())} | S mediano {v.S.median():+.2f} | z per studio {zst:+.2f} (p {stats.norm.cdf(zst):.2g})")
print(f"condizioni: (a) {a} (b) {b} (c) {c} (d) {d_} -> ESITO:", 'CONFERMATA' if (a and b and c and d_) else 'NON CONFERMATA')
nuove = v[v.confronto.str.startswith('BOD') | v.confronto.str.startswith('SK-DSRCT2')]; print('solo linee non presenti nel preprint (BOD, SK-DSRCT2):', nuove[['confronto', 'T', 'S']].round(2).to_dict('records'))
w = O[(O.tipo == 'inversa') & O['T'].notna()].copy(); w['z'] = stats.norm.ppf(w.p_neg.clip(1e-12, 1 - 1e-12))
if len(w):
    zw = w.groupby('studio').z.mean(); zwt = zw.sum() / np.sqrt(len(zw)); pos = int((w['T'] > 0).sum())
    print(f"INVERSA: confronti {len(w)} | positivi {pos} | z per studio {zwt:+.2f} (p a una coda nel verso positivo {1 - stats.norm.cdf(zwt):.2g}) ->", 'SOSTENUTA' if (1 - stats.norm.cdf(zwt) < .05 and pos >= 4) else 'NON SOSTENUTA')
json.dump({'tabella': O.to_dict('records'), 'z_studi_perdita': float(zst), 'confermata': bool(a and b and c and d_)}, open(D + 'dsrct/result.json', 'w'), indent=1, default=float)
