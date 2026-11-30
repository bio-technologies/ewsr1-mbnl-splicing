import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test VE, step 2: EWS-FLI1 activity (signature frozen in ewing14/signature_ewing.json) versus MBNL1 and MBNL2 in Ewing tumors from patients, seven cohorts.
# Rule in the work log (19/11/2026, 01:05). usage: python ewing_fusion_activity.py
import sys, os, gzip, json, re, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
D = RADICE + ''; F = json.load(open(D + 'ewing14/signature_ewing.json')); J = json.load(open(D + 'stjude_cloud/signature_h.json')); ACC = F['accesi']; SPE = F['spenti']; PRO = J['pro']; STR = J['stroma']; rk = stats.rankdata
def zmedia(M, g):
    g = [x for x in g if x in M.columns and M[x].std() > 0]; return ((M[g] - M[g].mean()) / M[g].std()).mean(axis=1), len(g)
def resv(v, Zc): r = rk(v); return r - Zc @ np.linalg.lstsq(Zc, r, rcond=None)[0]
C = {}                                          # collections: samples x genes
# 1. Treehouse (Ewing and, as control, the other sarcomas)
cl = pd.read_csv(D + 'treehouse/clinical.tsv', sep='\t', low_memory=False).set_index('th_dataset_id')
Y = pd.read_csv(D + 'treehouse/sarcomi_all_genes.tsv', sep='\t', index_col=0); Y = Y[~Y.index.duplicated()].T; Y = Y.loc[[i for i in Y.index if i in cl.index]]
m = cl.loc[Y.index].copy(); m['don'] = m.index.str.replace(r'_S\d+$', '', regex=True); keep = m.sort_index().drop_duplicates('don').index; m = m.loc[keep]; Y = Y.loc[keep]; dis = m.disease.fillna('')
C['Treehouse'] = Y[(dis == 'Ewing sarcoma').values]
# 2. St. Jude at diagnosis
cm = pd.read_csv(D + 'stjude_cloud/samples.tsv', sep='\t'); d = cm[(cm.tipo == 'Diagnosis') & (cm.gruppo == 'Ewing') & cm.cons.isin(['FFPE', 'Fresh/Frozen']) & (cm['sample'] != '')].sort_values('sample').drop_duplicates('paz').set_index('sample')
si = pd.read_csv(D + 'stjude_cloud/SAMPLE_INFO.tsv', sep='\t', dtype=str); bb = si[(si.sequencing_type == 'RNA-Seq') & (si.file_type == 'BAM')].drop_duplicates('sample_name').set_index('sample_name').attr_subtype_biomarkers.fillna('')
d = d[~bb.reindex(d.index).fillna('').str.contains('USP6').values]; Tc = pd.read_csv(D + 'stjude_cloud/all_counts.tsv', sep='\t', index_col=0)[list(d.index)]
k = (Tc > 0).all(axis=1); lg = np.log(Tc[k]); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); N = np.log2(Tc / sf + 1); N = N[(Tc / sf).median(axis=1) >= 5].T; C['St. Jude'] = N - N.groupby(d.cons.values).transform('median')
# 3-6. collections of pilot 23 (z per gene already computed)
for nome, f in [('ICGC', 'D57'), ('GSE17679', 'A'), ('GSE63155', 'B'), ('GSE63156', 'C')]: C[nome] = pd.read_csv(D + f'survival/{f}_z.tsv.gz', sep='\t', index_col=0).T
# 7. GSE68776 (exon microarray, values per gene)
rows = []; ids = None
with gzip.open(D + 'array/m68776.txt.gz', 'rt', errors='replace') as fh:
    for l in fh:
        if l.startswith('"ID_REF"'): ids = l.rstrip('\n').split('\t')
        elif ids is not None and not l.startswith('!'): rows.append(l.rstrip('\n').split('\t'))
A = pd.DataFrame(rows, columns=[x.strip('"') for x in ids]).set_index('ID_REF'); A.index = A.index.str.strip('"'); A = A.apply(pd.to_numeric, errors='coerce').dropna()
gp = pd.read_csv(D + 'array/GPL5175.txt', sep='\t', skiprows=14, dtype=str, low_memory=False, usecols=['ID', 'gene_assignment'], quoting=3); gp = gp[gp.gene_assignment.notna() & (gp.gene_assignment != '---')]; sy = gp.set_index('ID').gene_assignment.str.split(' // ').str[1]
A = A[A.index.isin(sy.index)]; A.index = sy.reindex(A.index).values; C['GSE68776'] = A.groupby(level=0).mean().T
for k_ in C: C[k_] = C[k_].loc[:, ~C[k_].columns.duplicated()]; C[k_] = C[k_].loc[:, C[k_].std() > 0]
# preparation per collection: rank residuals (normal cells and proliferation held fixed)
prep = {}
for nome, M in C.items():
    a, n1 = zmedia(M, ACC); st, n3 = zmedia(M, STR); pr, n4 = zmedia(M, PRO); Zc = np.column_stack([np.ones(len(M)), rk(st.values), rk(pr.values)])
    prep[nome] = dict(M=M, Zc=Zc, n=len(M), n1=n1, a=a, st=st, rM={g: resv(M[g].values, Zc) for g in ['MBNL1', 'MBNL2'] if g in M.columns}, Zs=(M - M.mean()) / M.std())
    print(f'{nome}: tumori {len(M)} | geni {M.shape[1]} | bersagli presenti {n1}/{len(ACC)} | cellule normali {n3}, proliferazione {n4} | attività contro cellule normali {stats.spearmanr(a, st)[0]:+.2f}, contro proliferazione {stats.spearmanr(a, pr)[0]:+.2f}'); assert n1 >= .7 * len(ACC), nome
def uniti(geni_per_raccolta, gene):             # weighted Fisher z (n - 5) across the collections
    zs = []; ws = []; rs = {}
    for nome, p in prep.items():
        if gene not in p['rM']: continue
        g = [x for x in geni_per_raccolta if x in p['Zs'].columns]; v = resv(p['Zs'][g].mean(axis=1).values, p['Zc']); r = float(np.corrcoef(v, p['rM'][gene])[0, 1]); rs[nome] = r; zs.append(np.arctanh(r)); ws.append(p['n'] - 5)
    zs = np.array(zs); ws = np.array(ws); zu = float((zs * ws).sum() / ws.sum()); return zu, float(zu * np.sqrt(ws.sum())), rs
# random sets: matched on Treehouse-Ewing (expression tertiles, deciles of correlation with normal cells); only genes present in all collections
com = set.intersection(*[set(p['M'].columns) for p in prep.values()]); fuori = set(ACC) | set(SPE) | set(PRO) | set(STR) | {'MBNL1', 'MBNL2', 'MBNL3', 'FLI1', 'ERG', 'ETV1', 'FEV', 'EWSR1'}
Mt = prep['Treehouse']['M']; Rm = Mt.rank(); Rm = (Rm - Rm.mean()) / Rm.std(ddof=0); sr = rk(prep['Treehouse']['st'].values); sr = (sr - sr.mean()) / sr.std(); cs = Rm.mul(sr, axis=0).mean()
cella = pd.qcut(Mt.mean().rank(method='first'), 3, labels=False).astype(str) + '_' + pd.qcut(cs.rank(method='first'), 10, labels=False).astype(str)
univ = cella[[g for g in cella.index if g in com and g not in fuori]]; per = {c: list(v.index) for c, v in univ.groupby(univ)}; gA = [g for g in ACC if g in cella.index]; print('geni comuni alle sette raccolte:', len(com), '| bersagli con cella:', len(gA))
esito = {}
for gene in ['MBNL1', 'MBNL2']:
    zu, Z, rs = uniti(ACC, gene); p = float(stats.norm.cdf(Z)); neg = sum(r < 0 for r in rs.values()); rng = np.random.default_rng(7); caso = np.array([uniti([rng.choice(per[cella[g]]) for g in gA if cella[g] in per], gene)[0] for _ in range(1000)]); q = float((caso <= zu).mean())
    print(f'\n{gene}: per raccolta ' + ' | '.join(f'{k} {v:+.2f}' for k, v in rs.items()))
    print(f'   (1) unito r {np.tanh(zu):+.3f}, Z {Z:+.2f}, p a una coda {p:.5f} (atteso < 0,025); negative {neg} raccolte su {len(rs)} (attese >= 5) ->', 'sì' if (zu < 0 and p < .025 and neg >= 5) else 'no')
    print(f'   (2) insiemi a caso (1.000): media r {np.tanh(caso.mean()):+.3f}, 2,5° percentile {np.tanh(np.percentile(caso, 2.5)):+.3f}; quota <= osservato {q:.4f} (attesa < 0,025) ->', 'sì' if q < .025 else 'no')
    ctrl = {}
    for t, nt in dis[dis.str.contains('sarcoma', case=False) & ~dis.isin(['uterine carcinosarcoma', 'gliosarcoma', 'Ewing sarcoma'])].value_counts().items():
        if nt < 40: continue
        Mo = Y[(dis == t).values]; Mo = Mo.loc[:, Mo.std() > 0]; a, _ = zmedia(Mo, ACC); st, _ = zmedia(Mo, STR); pr, _ = zmedia(Mo, PRO); Zc = np.column_stack([np.ones(len(Mo)), rk(st.values), rk(pr.values)]); ctrl[t] = float(np.corrcoef(resv(a.values, Zc), resv(Mo[gene].values, Zc))[0, 1])
    c3 = min(ctrl.values()) >= np.tanh(zu) + .15; print('   (3) altri sarcomi: ' + ' | '.join(f'{k} {v:+.2f}' for k, v in ctrl.items()) + f' ; più basso {min(ctrl.values()):+.3f}, Ewing {np.tanh(zu):+.3f} (attesa: differenza >= 0,15) ->', 'sì' if c3 else 'no')
    vale = (zu < 0 and p < .025 and neg >= 5) and q < .025 and c3; esito[gene] = dict(per_raccolta=rs, unito=float(np.tanh(zu)), Z=Z, p=p, negative=neg, caso_media=float(np.tanh(caso.mean())), caso_quota=q, controlli=ctrl, c3=bool(c3), vale=bool(vale))
print('\nPROVA VE:', 'VALE NEI MALATI DI EWING per ' + ', '.join(g for g in esito if esito[g]['vale']) if any(v['vale'] for v in esito.values()) else 'NON VALE')
json.dump(esito, open(D + 'ewing14/result_ewing.json', 'w'), indent=1)
