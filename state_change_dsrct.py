import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test STA (rule in the work log, 20/11/2026): the "adult minus immature" score in the 14 DSRCT experiments. usage: python state_change_dsrct.py > test_sta.log
import sys, re, numpy as np, pandas as pd, h5py
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; H5 = DATI + 'archs4/human_gene_v2.6.h5'
rng = np.random.default_rng(0); pd.set_option('display.width', 250); MB = {'MBNL1', 'MBNL2', 'MBNL3'}
F = pd.read_csv(D + 'shared_program.csv', index_col=0); Q = F[['A_DSRCT', 'B_topo', 'C_TCGA', 'D_linee']].dropna(); R = Q.rank(pct=True).values; s = np.sign(Q.values)
imm = set(Q.index[(s > 0).all(1) & ((R >= .9).sum(1) >= 3)]) - MB; adu = set(Q.index[(s < 0).all(1) & ((R <= .1).sum(1) >= 3)]) - MB
G = pd.read_csv(D + 'dsrct/groups.csv'); A = pd.read_csv(D + 'dsrct/alias.tsv', sep='\t', header=None, names=['run', 'alias', 'exp'])
A['gsm'] = [next((m for m in re.findall(r'GSM\d+', str(a) + ' ' + str(e))), None) for a, e in zip(A.alias, A.exp)]
G = G.merge(A[['run', 'gsm']], on='run', how='left'); G = G[G.gsm.notna()]
tutti = sorted(set(G.gsm))
with h5py.File(H5, 'r') as f:
    gsm = f['meta/samples/geo_accession'][:].astype(str); sym = f['meta/genes/symbol'][:].astype(str); pos = pd.Series(np.arange(len(gsm)), index=gsm)
    tutti = [x for x in tutti if x in pos.index]; idx = np.sort(pos[tutti].values); m = f['data/expression']
    X = (m[:, idx].T if m.shape[0] == len(sym) else m[idx, :]).astype(np.int64); ord_gsm = gsm[idx]
C = pd.DataFrame(X.T, index=sym); C.columns = ord_gsm; t = C.sum(1); C = C.loc[t.sort_values(ascending=False).index]; C = C[~C.index.duplicated()]
print('campioni', C.shape[1], '| geni', C.shape[0], '| adulti', len(adu), 'immaturi', len(imm))
DIV = ['MKI67', 'CCNB1', 'PLK1', 'CDC20', 'AURKA']; out = []
for (st, tp, cf), g in G.groupby(['studio', 'tipo', 'confronto'], sort=False):
    tr = [x for x in g[g.lato == 'perdita'].gsm if x in C.columns]; ct = [x for x in g[g.lato == 'controllo'].gsm if x in C.columns]
    if len(tr) < 2 or len(ct) < 2: out.append(dict(studio=st, tipo=tp, confronto=cf, nota='campioni mancanti')); continue
    a = C[tr].sum(1); b = C[ct].sum(1); ca = a / a.sum() * 1e6; cb = b / b.sum() * 1e6; d = np.log2((ca + 1) / (cb + 1)); e = (ca >= 2) | (cb >= 2); lc = np.log2(cb + 1)
    Ag = [x for x in sorted(adu) if x in d.index and e[x]]; Ig = [x for x in sorted(imm) if x in d.index and e[x]]; P = d[Ag].mean() - d[Ig].mean()   # Ag and Ig sorted: same result at every execution
    ok = e[e].index.difference(list(adu | imm | MB)); dec = pd.qcut(lc[e[e].index].rank(method='first'), 10, labels=False)
    ix = {gn: i for i, gn in enumerate(d.index)}; Po = {k: np.array([ix[x] for x in ok[dec[ok] == k]]) for k in range(10)}
    ca_ = dec[Ag].value_counts().sort_index(); ci_ = dec[Ig].value_counts().sort_index(); dv = d.values; nul = np.empty(1000)
    for r in range(1000):
        aa = np.concatenate([rng.choice(Po[k], c, replace=False) for k, c in ca_.items()]); ii = np.concatenate([rng.choice(Po[k], c, replace=False) for k, c in ci_.items()])
        nul[r] = dv[aa].mean() - dv[ii].mean()
    o = 1 if tp == 'perdita' else -1
    out.append(dict(studio=st, tipo=tp, confronto=cf, n=f'{len(tr)}v{len(ct)}', P=round(P, 3), P_orientato=round(P * o, 3), z_orientato=round((P - nul.mean()) / nul.std() * o, 2),
                    MBNL1=round(d['MBNL1'], 2), MBNL2=round(d['MBNL2'], 2), divisione=round(np.mean([d[x] for x in DIV]), 2)))
T = pd.DataFrame(out); T.to_csv(D + 'state_change_dsrct.csv', index=False); print(T.to_string(index=False))
for tp in ('inversa', 'perdita'):
    t = T[(T.tipo == tp) & T.P_orientato.notna()]
    print(f'\n{tp}: {len(t)} confronti | P orientato > 0 in {int((t.P_orientato > 0).sum())} | mediana {t.P_orientato.median():+.3f} | divisione mediana {t.divisione.median():+.2f} | MBNL2 mediana {t.MBNL2.median():+.2f}')
t = T[(T.tipo == 'inversa') & T.P_orientato.notna()]; n = int((t.P_orientato > 0).sum()); med = t.P_orientato.median()
print('\nESITO (accensioni):', 'LO STATO CAMBIA TUTTO' if n >= 5 and med > .3 else ('SI MUOVE SOLO MBNL E IL MONTAGGIO' if med < .1 else 'NON DECISO'), f'(n {n}/6, mediana {med:+.3f}; riferimenti: spegnimento del gene di fusione nell Ewing 1,3; toccare MBNL 0,07)')
