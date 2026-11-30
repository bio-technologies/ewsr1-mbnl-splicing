import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test INS (reading in the work log, 20/11/2026): genes that move with the splicing score in four collections. usage: python shared_program_tumors.py > test_ins.log
import sys, json, os, re, glob, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
import logan_psi as L
D = RADICE + ''; T2 = DATI + 'trascrittomica/'; rk = stats.rankdata; rng = np.random.default_rng(0)
def finte(s): return [(pd.Series(list(s)) == v).values.astype(float) for v in pd.Series(list(s)).unique()[1:]]
def tutti(Mx, yx, cov):
    Z = np.column_stack([np.ones(len(Mx))] + cov); Rg = Mx.rank().values; Rg = Rg - Z @ np.linalg.lstsq(Z, Rg, rcond=None)[0]; ry = rk(yx); ry = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return pd.Series((Rg * ry[:, None]).sum(0) / np.sqrt((Rg ** 2).sum(0) * (ry ** 2).sum()), index=Mx.columns)
PR = {}
# A: DSRCT of patients
t = pd.read_csv(D + 'dsrct_tumors/result.csv', index_col=0); t = t[(t.tessuto == 'DSRCT') & t.punteggio.notna()]
X = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); X = X.loc[:, ~X.columns.str.startswith('Unnamed')]; X.index = X.index.str.split('_', n=1).str[1]; X = X.groupby(level=0).sum(); X.columns = X.columns.str.replace(r'_R\d$', '', regex=True); X = X.T.groupby(level=0).sum().T
lc = np.log2(X / X.sum() * 1e6 + 1); ids = [i for i in t.index if i in lc.columns]; M = lc[ids].T; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; PR['A_DSRCT'] = tutti(M, t.loc[ids, 'punteggio'].values, []); print('A DSRCT:', len(ids), 'tumori,', M.shape[1], 'geni')
# B: pediatric sarcomas in mouse
P = L.P; seg = P.segno.values; ne = len(P); S = pd.read_csv(D + 'stjude/splicing_samples.tsv', sep='\t'); inc = {}; sk = {}; tipo = {}
for r in S.itertuples():
    f = D + f'stjude/psi/{r.run_accession}.json'
    if not os.path.exists(f): continue
    q = json.load(open(f))
    if 'errore' in q: continue
    inc[r.paz] = inc.get(r.paz, 0) + np.array([q[str(n)][0] for n in range(ne)]); sk[r.paz] = sk.get(r.paz, 0) + np.array([q[str(n)][1] for n in range(ne)]); tipo[r.paz] = r._2
paz = sorted(inc); I = np.array([inc[p] for p in paz]); K = np.array([sk[p] for p in paz]); tt = np.array([tipo[p] for p in paz]); cov = (I + K) >= 5; ev = cov.mean(0) >= .9; psi = np.where(cov, I / np.maximum(I + K, 1e-9), np.nan); ori = np.where(seg > 0, psi, 1 - psi)[:, ev]
sc = np.where((~np.isnan(ori)).sum(1) >= 8, np.nanmean(ori, 1), np.nan); ok = ~np.isnan(sc)
C = pd.read_csv(D + 'stjude/paz_Tumor.tsv', sep='\t', index_col=0); sym = C.pop('symbol'); C = C[[c for c in C.columns if not (c.startswith('SJOS') and c.endswith('|EWS'))]]; cpm = np.log2(C / C.sum(0) * 1e6 + 1); cpm.columns = [c.split('|')[0] for c in cpm.columns]
pz = [p for p, o in zip(paz, ok) if o and p in cpm.columns]; M = cpm[pz].T; M.columns = sym.reindex(M.columns).values; M = M.loc[:, ~M.columns.duplicated()]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]
y = pd.Series(sc, index=paz)[pz].values; ty = pd.Series(tt, index=paz)[pz]; PR['B_topo'] = tutti(M, y, finte(ty)); print('B topo:', len(pz), 'pazienti,', M.shape[1], 'geni')
# C: TCGA sarcomas
E = pd.read_csv(D + 'tcga_sarcoma/expression.tsv', sep='\t', index_col=0); tp = pd.read_csv(D + 'tcga_sarcoma/type.tsv', sep='\t').set_index('id'); tu = pd.read_csv(D + 'tcga_sarcoma/tumors.tsv', sep='\t').set_index('id'); ids = [i for i in tp.index if i in E.index]
M = E.loc[ids]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; PR['C_TCGA'] = tutti(M, tu.loc[ids, 'punteggio'].values, finte(tp.loc[ids, 'tipo'])); print('C TCGA sarcomi:', len(ids), 'tumori,', M.shape[1], 'geni')
# D: cell lines
Kc = pd.read_csv(D + 'ccle_scores.csv', usecols=['external_id', 'score', 'malattia', 'linea']); Kc = Kc[Kc.score.notna()]; Mo = pd.read_csv(T2 + 'Model.csv'); pul = lambda s: re.sub(r'[^A-Z0-9]', '', str(s).upper()); mappa = {}
for r in Mo.itertuples():
    for n in (r.CellLineName, r.StrippedCellLineName): mappa.setdefault(pul(n), r.ModelID)
Kc['mid'] = Kc.linea.map(lambda s: mappa.get(pul(s))); Ex = pd.read_csv(T2 + 'CCLE_TPMLogp1.csv', index_col=0); Ex.columns = [c.split(' (')[0] for c in Ex.columns]; Ex = Ex.loc[:, ~Ex.columns.duplicated()]
Kc = Kc[Kc.mid.isin(Ex.index)].drop_duplicates('mid').merge(Mo[['ModelID', 'OncotreeLineage']], left_on='mid', right_on='ModelID'); M = Ex.loc[Kc.mid]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]
lin = Kc.OncotreeLineage.fillna('?'); lin = lin.where(lin.map(lin.value_counts()) >= 8, 'altri'); PR['D_linee'] = tutti(M, Kc.score.values, finte(lin)); print('D linee:', len(Kc), 'linee,', M.shape[1], 'geni')
PR['E_coltura'] = -pd.read_csv(D + 'contexts_A.csv', index_col=0).tutti
F = pd.DataFrame(PR); F.to_csv(D + 'shared_program.csv'); Q = F[['A_DSRCT', 'B_topo', 'C_TCGA', 'D_linee']].dropna(); print('\ngeni comuni alle quattro raccolte:', len(Q))
cc = F.corr(method='spearman', min_periods=1000); print('\nconcordanze (Spearman tra i profili):'); print(cc.round(2).to_string()); v = [cc.iloc[i, j] for i in range(4) for j in range(i + 1, 4)]
print(f'tra A, B, C, D: media {np.mean(v):+.3f}, minima {min(v):+.3f} -> programma comune: {"SI" if min(v) > 0 and np.mean(v) >= .20 else "NO"}')
def cons(Qx):
    R = Qx.rank(pct=True).values; s = np.sign(Qx.values); su = (s > 0).all(1) & ((R >= .9).sum(1) >= 3); giu = (s < 0).all(1) & ((R <= .1).sum(1) >= 3); return su, giu
su, giu = cons(Q); nul = []
for _ in range(200):
    Z = Q.copy()
    for c in Z.columns: Z[c] = rng.permutation(Z[c].values)
    a, b = cons(Z); nul.append(a.sum() + b.sum())
print(f'\ngeni di consenso: salgono con il montaggio immaturo {su.sum()}, scendono {giu.sum()} | attesi per caso: mediana {np.median(nul):.0f}, massimo {max(nul)}')
m = Q.rank(pct=True).mean(1); 
for g in ['MBNL1', 'MBNL2', 'MBNL3', 'RBFOX2', 'QKI', 'RBPMS', 'CELF1', 'PTBP1', 'MKI67', 'MYBL2']:
    if g in Q.index: print(f'   {g:7s} A {Q.loc[g, "A_DSRCT"]:+.2f}  B {Q.loc[g, "B_topo"]:+.2f}  C {Q.loc[g, "C_TCGA"]:+.2f}  D {Q.loc[g, "D_linee"]:+.2f}  coltura {F.loc[g, "E_coltura"] if g in F.index else np.nan:+.2f} | posizione nel profilo medio (dal basso): {int((m < m[g]).sum()) + 1} su {len(m)}')
print('\nscendono con il montaggio immaturo (primi 40 per profilo medio):', ', '.join(m[giu].sort_values().index[:40])); print('\nsalgono (primi 40):', ', '.join(m[su].sort_values(ascending=False).index[:40]))
bg = set(Q.index)
for nome, gs in [('SCENDONO con il montaggio immaturo', set(Q.index[giu])), ('SALGONO con il montaggio immaturo', set(Q.index[su]))]:
    out = []
    for f in sorted(glob.glob(D + 'insiemi/*.gmt')):
        for l in open(f, encoding='utf-8'):
            p = l.rstrip('\n').split('\t'); g = {x.split(',')[0] for x in p[2:] if x} & bg
            if 10 <= len(g) <= 500: k = len(g & gs); out.append((os.path.basename(f)[:12], p[0][:60], k, len(g), stats.hypergeom.sf(k - 1, len(bg), len(g), len(gs))))
    o = pd.DataFrame(out, columns=['libreria', 'insieme', 'in_comune', 'grandezza', 'p']).sort_values('p'); o['q'] = (o.p * len(o) / (np.arange(len(o)) + 1)).iloc[::-1].cummin().iloc[::-1].clip(upper=1).values
    print(f'\n== {nome} ({len(gs)} geni): insiemi con q < 0,05: {(o.q < .05).sum()}'); print(o.head(14).to_string(index=False))
