import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test RUOLI (rule in the work log, 21/11/2026): splicing = MBNL1, program = MBNL2? The four collections of test INS.
# usage: python mbnl1_vs_mbnl2_roles.py > results/roles.log
import sys, json, os, re, glob, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
import logan_psi as L
D = RADICE + ''; T2 = DATI + 'trascrittomica/'; rk = stats.rankdata; rng = np.random.default_rng(0)
def finte(s): return [(pd.Series(list(s)) == v).values.astype(float) for v in pd.Series(list(s)).unique()[1:]]
def tutti(Mx, yx, cov):
    Z = np.column_stack([np.ones(len(Mx))] + cov); Rg = Mx.rank().values; Rg = Rg - Z @ np.linalg.lstsq(Z, Rg, rcond=None)[0]; ry = rk(yx); ry = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return pd.Series((Rg * ry[:, None]).sum(0) / np.sqrt((Rg ** 2).sum(0) * (ry ** 2).sum()), index=Mx.columns)
DAT = {}
# A: DSRCT of patients
t = pd.read_csv(D + 'dsrct_tumors/result.csv', index_col=0); t = t[(t.tessuto == 'DSRCT') & t.punteggio.notna()]
X = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); X = X.loc[:, ~X.columns.str.startswith('Unnamed')]; X.index = X.index.str.split('_', n=1).str[1]; X = X.groupby(level=0).sum(); X.columns = X.columns.str.replace(r'_R\d$', '', regex=True); X = X.T.groupby(level=0).sum().T
lc = np.log2(X / X.sum() * 1e6 + 1); ids = [i for i in t.index if i in lc.columns]; M = lc[ids].T; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; DAT['A_DSRCT'] = (M, t.loc[ids, 'punteggio'].values, []); print('A DSRCT:', len(ids), 'tumori,', M.shape[1], 'geni')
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
y = pd.Series(sc, index=paz)[pz].values; ty = pd.Series(tt, index=paz)[pz]; DAT['B_topo'] = (M, y, finte(ty)); print('B topo:', len(pz), 'pazienti,', M.shape[1], 'geni')
# C: TCGA sarcomas
E = pd.read_csv(D + 'tcga_sarcoma/expression.tsv', sep='\t', index_col=0); tp = pd.read_csv(D + 'tcga_sarcoma/type.tsv', sep='\t').set_index('id'); tu = pd.read_csv(D + 'tcga_sarcoma/tumors.tsv', sep='\t').set_index('id'); ids = [i for i in tp.index if i in E.index]
M = E.loc[ids]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; DAT['C_TCGA'] = (M, tu.loc[ids, 'punteggio'].values, finte(tp.loc[ids, 'tipo'])); print('C TCGA sarcomi:', len(ids), 'tumori,', M.shape[1], 'geni')
# D: cell lines
Kc = pd.read_csv(D + 'ccle_scores.csv', usecols=['external_id', 'score', 'malattia', 'linea']); Kc = Kc[Kc.score.notna()]; Mo = pd.read_csv(T2 + 'Model.csv'); pul = lambda s: re.sub(r'[^A-Z0-9]', '', str(s).upper()); mappa = {}
for r in Mo.itertuples():
    for n in (r.CellLineName, r.StrippedCellLineName): mappa.setdefault(pul(n), r.ModelID)
Kc['mid'] = Kc.linea.map(lambda s: mappa.get(pul(s))); Ex = pd.read_csv(T2 + 'CCLE_TPMLogp1.csv', index_col=0); Ex.columns = [c.split(' (')[0] for c in Ex.columns]; Ex = Ex.loc[:, ~Ex.columns.duplicated()]
Kc = Kc[Kc.mid.isin(Ex.index)].drop_duplicates('mid').merge(Mo[['ModelID', 'OncotreeLineage']], left_on='mid', right_on='ModelID'); M = Ex.loc[Kc.mid]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]
lin = Kc.OncotreeLineage.fillna('?'); lin = lin.where(lin.map(lin.value_counts()) >= 8, 'altri'); DAT['D_linee'] = (M, Kc.score.values, finte(lin)); print('D linee:', len(Kc), 'linee,', M.shape[1], 'geni')

# ---------- gene sets of the program (same rule as test INS)
MB = ['MBNL1', 'MBNL2', 'MBNL3']
F = pd.read_csv(D + 'shared_program.csv', index_col=0); Qi = F[['A_DSRCT', 'B_topo', 'C_TCGA', 'D_linee']].dropna()
Rk = Qi.rank(pct=True).values; sg = np.sign(Qi.values)
imm = sorted(set(Qi.index[(sg > 0).all(1) & ((Rk >= .9).sum(1) >= 3)]) - set(MB))
adu = sorted(set(Qi.index[(sg < 0).all(1) & ((Rk <= .1).sum(1) >= 3)]) - set(MB))
print('insiemi: adulti', len(adu), '| immaturi', len(imm))

def parz(y, x, altro, cov):
    Z = np.column_stack([np.ones(len(y))] + cov + ([rk(altro)] if altro is not None else []))
    ry = rk(y) - Z @ np.linalg.lstsq(Z, rk(y), rcond=None)[0]; rx = rk(x) - Z @ np.linalg.lstsq(Z, rk(x), rcond=None)[0]
    return float((ry * rx).sum() / np.sqrt((ry ** 2).sum() * (rx ** 2).sum()))

T = []
for nome, (M, y, cov) in DAT.items():
    A = [g for g in adu if g in M.columns]; I = [g for g in imm if g in M.columns]
    Z = (M - M.mean()) / M.std().replace(0, np.nan)
    prog = Z[A].mean(axis=1) - Z[I].mean(axis=1)
    d = dict(raccolta=nome, campioni=len(M), geni=M.shape[1], adulti=len(A), immaturi=len(I),
             mont_MBNL1=parz(y, M.MBNL1, M.MBNL2, cov), mont_MBNL2=parz(y, M.MBNL2, M.MBNL1, cov),
             prog_MBNL1=parz(prog, M.MBNL1, M.MBNL2, cov), prog_MBNL2=parz(prog, M.MBNL2, M.MBNL1, cov),
             mont_MBNL1_s=parz(y, M.MBNL1, None, cov), mont_MBNL2_s=parz(y, M.MBNL2, None, cov),
             prog_MBNL1_s=parz(prog, M.MBNL1, None, cov), prog_MBNL2_s=parz(prog, M.MBNL2, None, cov),
             MBNL1_MBNL2=parz(M.MBNL1, M.MBNL2, None, cov))
    cl = tutti(M, prog.values, cov).sort_values(ascending=False)
    d['prog_pos_MBNL1'] = int(cl.index.get_loc('MBNL1')) + 1; d['prog_pos_MBNL2'] = int(cl.index.get_loc('MBNL2')) + 1
    d['prog_primi'] = ', '.join(cl.index[:6])
    T.append(d)
R = pd.DataFrame(T); R.to_csv(D + 'results/roles.csv', index=False)
print('\n== correlazioni parziali (ciascuna tenendo ferma l altra forma)')
print(R[['raccolta', 'campioni', 'MBNL1_MBNL2', 'mont_MBNL1', 'mont_MBNL2', 'prog_MBNL1', 'prog_MBNL2']].round(3).to_string(index=False))
print('\n== semplici (senza tenere ferma l altra)')
print(R[['raccolta', 'mont_MBNL1_s', 'mont_MBNL2_s', 'prog_MBNL1_s', 'prog_MBNL2_s']].round(3).to_string(index=False))
print('\n== posizione nella classifica del programma (su tutti i geni)')
print(R[['raccolta', 'geni', 'prog_pos_MBNL1', 'prog_pos_MBNL2', 'prog_primi']].to_string(index=False))
m = ((R.mont_MBNL1 < 0) & (R.mont_MBNL1.abs() > R.mont_MBNL2.abs())).sum()
p = ((R.prog_MBNL2 > 0) & (R.prog_MBNL2.abs() > R.prog_MBNL1.abs())).sum()
print(f'\n== criterio: montaggio piu MBNL1 (verso giusto) in {m} raccolte su 4; programma piu MBNL2 (verso giusto) in {p} su 4 (ne servono 3 e 3)')
print('  ->', 'VALE NEI MALATI' if m >= 3 and p >= 3 else 'NON VALE con questi dati')
