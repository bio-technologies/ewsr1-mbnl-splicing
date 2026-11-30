import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Ranking "MBNL1 among all genes" by association with the splicing score, in (c) TCGA (591 adult tumors with the 8-exon score)
# and (d) tumor cell lines (CCLE). Rule in the work log (19/11/2026, 04:59; descriptive).
# usage: python tcga_ccle_gene_ranking.py > tcga_ccle_gene_ranking.log
import sys, re, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); rk = stats.rankdata
D = RADICE + ''; T2 = DATI + 'trascrittomica/'
def tutti(Mx, y, cov):
    Z = np.column_stack([np.ones(len(Mx))] + cov) if cov else np.ones((len(Mx), 1)); Rg = Mx.rank().values; Rg = Rg - Z @ np.linalg.lstsq(Z, Rg, rcond=None)[0]; ry = rk(y); ry = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return pd.Series((Rg * ry[:, None]).sum(0) / np.sqrt((Rg ** 2).sum(0) * (ry ** 2).sum()), index=Mx.columns)
def stampa(nome, c):
    riga = f'{nome}:'
    for g in ['MBNL1', 'MBNL2']:
        if g in c.index: riga += f' {g} {c[g]:+.3f}, posizione {int((c <= c[g]).sum())} su {len(c)} ({(c <= c[g]).mean() * 100:.2f}%) |'
    print(riga); print('     i 15 più negativi:', ', '.join(f'{a} {b:+.2f}' for a, b in c.sort_values().head(15).items()))
def finte(s, minimo=5):                          # indicator variables of the groups with at least "minimo" samples (the others together)
    v = s.value_counts(); g = [k for k, n in v.items() if n >= minimo]; return [(s == k).astype(float).values for k in g[1:]] + ([(~s.isin(g)).astype(float).values] if (~s.isin(g)).sum() >= minimo else [])
# (c) TCGA
P = pd.read_csv(D + 'tcga_scores.csv'); P = P[P.score.notna() & (P.tipo == 'Primary Tumor')]; S = pd.read_csv(D + 'samples_tcga.tsv', sep='\t', usecols=['rail_id', 'tcga_barcode'], low_memory=False)
P = P.merge(S, on='rail_id'); P['id'] = P.tcga_barcode.str[:15]; X = pd.read_parquet(T2 + 'tcga.parquet'); P = P[P.id.isin(X.index)].drop_duplicates('id'); M = X.loc[P.id]; M = M.loc[:, M.std() > 0]
print(f'(c) TCGA: tumori primari con punteggio e con espressione {len(P)} | tipi {P.prog.nunique()} | geni {M.shape[1]} | i più numerosi: {P.prog.value_counts().head(6).to_dict()}')
stampa('   semplice', tutti(M, P.score.values, [])); stampa('   tipo di tumore fermo', tutti(M, P.score.values, finte(P.prog)))
for k in P.prog.value_counts().index[:3]:
    q = P[P.prog == k]; Mx = M.loc[q.id]; Mx = Mx.loc[:, Mx.std() > 0]; stampa(f'   solo {k} ({len(q)})', tutti(Mx, q.score.values, []))
# (d) cell lines
K = pd.read_csv(D + 'ccle_scores.csv', usecols=['external_id', 'score', 'malattia', 'linea']); K = K[K.score.notna()]; Mo = pd.read_csv(T2 + 'Model.csv'); pul = lambda s: re.sub(r'[^A-Z0-9]', '', str(s).upper())
mappa = {}
for r in Mo.itertuples():
    for n in (r.CellLineName, r.StrippedCellLineName): mappa.setdefault(pul(n), r.ModelID)
K['mid'] = K.linea.map(lambda s: mappa.get(pul(s))); E = pd.read_csv(T2 + 'CCLE_TPMLogp1.csv', index_col=0); E.columns = [c.split(' (')[0] for c in E.columns]; E = E.loc[:, ~E.columns.duplicated()]
K = K[K.mid.isin(E.index)].drop_duplicates('mid').merge(Mo[['ModelID', 'OncotreeLineage']], left_on='mid', right_on='ModelID'); M = E.loc[K.mid]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]
print(f'\n(d) linee cellulari: con punteggio e con espressione {len(K)} | tessuti di origine {K.OncotreeLineage.nunique()} | geni espressi {M.shape[1]}')
stampa('   semplice', tutti(M, K.score.values, [])); stampa('   tessuto di origine fermo', tutti(M, K.score.values, finte(K.OncotreeLineage.fillna('?'), 8)))
