import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test STAG (rule in the work log, 22/11/2026). usage: python stag2_experiments.py > results/stag.log
import sys, json, re, numpy as np, pandas as pd, h5py
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; H5 = DATI + 'archs4/human_gene_v2.6.h5'
rng = np.random.default_rng(0); pd.set_option('display.width', 250)
M = pd.read_parquet(D + 'nat/archs4_meta.parquet'); M['t'] = M.title + ' | ' + M.characteristics_ch1
fv = json.load(open(D + 'ewing14/signature_ewing.json')); ACC = fv['accesi'] if isinstance(fv, dict) and 'accesi' in fv else [x.strip() for x in open(D + 'ewing14/signature_ewing_on.txt')]
def sel(serie, rx): return list(M.index[(M.series_id == serie) & M.t.str.contains(rx, regex=True)])
S1, S2, S3, S4 = 'GSE116492,GSE116495', 'GSE132966,GSE133228', 'GSE267222,GSE267223', 'GSE150777,GSE150783'
C = [('GSE116495 A673 KO', sel(S1, r'A673 STAG2 KO'), sel(S1, r'A673 STAG2 WT'), 'STAG2'), ('GSE116495 TC71 KO', sel(S1, r'TC71 STAG2 KO'), sel(S1, r'TC71 STAG2 WT'), 'STAG2'),
     ('GSE132966 A673 KO contro WT', sel(S2, r'A673_SA2m'), sel(S2, r'A673_WT'), 'STAG2'), ('GSE132966 A673 KO contro rimesso', sel(S2, r'A673_SA2m'), sel(S2, r'A673_SA2r'), 'STAG2'),
     ('GSE132966 TC71 KO#1', sel(S2, r'TC71_SA2m#1'), sel(S2, r'TC71_WT'), 'STAG2'), ('GSE132966 TC71 KO#2', sel(S2, r'TC71_SA2m#2'), sel(S2, r'TC71_WT'), 'STAG2'),
     ('GSE267223 A673 KO Exp1', sel(S3, r'STAG2ko.*Exp1'), sel(S3, r'A673 WT.*Exp1'), 'STAG2'), ('GSE267223 A673 KO Exp2', sel(S3, r'STAG2ko.*Exp2'), sel(S3, r'A673 WT.*Exp2'), 'STAG2'),
     ('GSE267223 A673 siSTAG2', sel(S3, r'siSTAG2'), sel(S3, r'A673 WT Rep. Exp4'), 'STAG2'),
     ('GSE150783 hMPC cl1 KO', sel(S4, r'hMPC-cl1_STAG2KO'), sel(S4, r'hMPC-cl1_STAG2wt'), 'STAG2'), ('GSE150783 hMPC cl2 KO', sel(S4, r'hMPC-cl2_STAG2KO'), sel(S4, r'hMPC-cl2_STAG2wt'), 'STAG2'),
     ('GSE132966 A673 SA1 KO', sel(S2, r'A673_SA1m'), sel(S2, r'A673_WT'), 'ctrl'), ('GSE267223 A673 STAG1 KO', sel(S3, r'STAG1ko'), sel(S3, r'A673 WT.*Exp3'), 'ctrl'),
     ('GSE267223 A673 EZH2 KO', sel(S3, r'EZH2ko'), sel(S3, r'A673 WT.*Exp2'), 'PRC2'), ('GSE267223 A673 SUZ12 KO', sel(S3, r'SUZ12ko'), sel(S3, r'A673 WT.*Exp2'), 'PRC2'),
     ('GSE132966 A673 siEWS-FLI1 (riferimento)', sel(S2, r'A673_siEWS'), sel(S2, r'A673_siCT'), 'rif'), ('GSE132966 TC71 siEWS-FLI1 (riferimento)', sel(S2, r'TC71_siEWS'), sel(S2, r'TC71_siCT'), 'rif')]
P2 = list(M.index[M.series_id == 'GSE133228,GSE171948'])
idx = sorted(set(sum([a + b for _, a, b, _ in C], [])) | set(P2))
with h5py.File(H5, 'r') as f:
    genes = [x.decode() for x in f['meta/genes/symbol'][:]]; X = f['data/expression'][:, idx] if f['data/expression'].shape[0] == len(genes) else f['data/expression'][idx, :].T
X = pd.DataFrame(X, index=genes, columns=idx).groupby(level=0).sum(); CPM = X / X.sum() * 1e6
rows = []
for nome, a, b, tipo in C:
    if len(a) < 2 or len(b) < 2: print('ESCLUSO (meno di 2 per lato):', nome, len(a), len(b)); continue
    ca, cb = CPM[a].mean(1), CPM[b].mean(1); e = cb >= 5; d = np.log2((ca[e] + 1) / (cb[e] + 1)); d = d - d.median()
    acc = [g for g in ACC if g in d.index]; A = d[acc].mean(); r = dict(confronto=nome, tipo=tipo, n=f'{len(a)}v{len(b)}', bersagli=len(acc), A=A, STAG2=d.get('STAG2', np.nan), EZH2=d.get('EZH2', np.nan), NR0B1=d.get('NR0B1', np.nan), MBNL1=d.get('MBNL1', np.nan), MBNL2=d.get('MBNL2', np.nan), MBNL2_cpm=cb.get('MBNL2', np.nan), MBNL1_cpm=cb.get('MBNL1', np.nan)); rows.append(r); r['_d'] = d
R = pd.DataFrame(rows); print(R.drop(columns='_d').round(2).to_string(index=False))
T = R[R.tipo == 'STAG2']; print(f'\nPARTE 1: confronti STAG2 {len(T)}')
com = set.intersection(*[set(d.index) for d in T._d]); DD = pd.DataFrame({i: d[list(com)] for i, d in zip(T.index, T._d)})
lv = np.log2(CPM.loc[list(com), idx].mean(1) + 1)
for g in ('MBNL2', 'MBNL1'):
    r = spearmanr(T.A, T[g])[0]; forti = T[T.A.abs() >= .15]; opp = int((np.sign(forti.A) != np.sign(forti[g])).sum())
    cand = lv.drop(index=[x for x in ACC + ['MBNL1', 'MBNL2', 'MBNL3'] if x in lv.index]); vic = (cand - lv[g]).abs().sort_values().index[:500]
    nul = np.array([spearmanr(T.A.values, DD.loc[v].values)[0] for v in vic]); q = (nul <= r).mean()
    print(f'  {g}: Spearman A contro variazione {r:+.3f} (atteso <= -0,60) | fra 500 geni di pari espressione: mediana {np.median(nul):+.2f}, quota che fa uguale o meglio {q:.3f} (atteso <= 0,05) | segno opposto ad A in {opp} su {len(forti)} (atteso >= 75%) ->', 'SOSTENUTA' if r <= -.6 and q <= .05 and len(forti) and opp / len(forti) >= .75 and len(T) >= 6 else 'NON SOSTENUTA')
print('\nPRC2:', R[R.tipo == 'PRC2'][['confronto', 'EZH2', 'MBNL2', 'MBNL1', 'A']].round(2).to_string(index=False))
# part 2
L = np.log2(CPM[P2] + 1); e = CPM[P2].median(1) >= 5; L = L[e]; Z = L.sub(L.mean(1), axis=0).div(L.std(1) + 1e-9, axis=0)
acc = [g for g in ACC if g in Z.index]; act = Z.loc[acc].mean(); mut = M.loc[P2, 't'].str.contains('STAG2 mut').values
print(f'\nPARTE 2: linee {len(P2)} | STAG2 rotto {int(mut.sum())} | bersagli {len(acc)}')
lv2 = L.mean(1)
for g in ('MBNL2', 'MBNL1'):
    r = spearmanr(act, L.loc[g])[0]; cand = lv2.drop(index=[x for x in acc + ['MBNL1', 'MBNL2', 'MBNL3'] if x in lv2.index]); vic = (cand - lv2[g]).abs().sort_values().index[:500]
    nul = np.array([spearmanr(act, L.loc[v])[0] for v in vic]); print(f'  {g}: Spearman attivita\' contro livello {r:+.3f} (atteso <= -0,37) | geni di pari espressione: mediana {np.median(nul):+.2f}, quota {((nul <= r).mean()):.3f} (atteso <= 0,05) | rotto {L.loc[g, mut].median():.2f} contro integro {L.loc[g, ~mut].median():.2f}')
print('  attivita\': STAG2 rotto', round(act[mut].median(), 2), '| integro', round(act[~mut].median(), 2))
R.drop(columns='_d').to_csv(D + 'results/stag.csv', index=False)
