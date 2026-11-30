import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test APL (rule in the work log, 22:54 of 27/11/2026): per-gene counts from ARCHS4 v2.6 for the samples of the experiments and for the patients.
# writes apl/expression_culture.tsv.gz (genes x GSM samples), apl/expression_design.tsv (for DESeq2), apl/expression_patients.parquet, apl/expression.log
import sys, re, numpy as np, pandas as pd, h5py
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; H5 = DATI + 'archs4/human_gene_v2.6.h5'
G = pd.read_csv(D + 'apl/groups.csv'); Pz = pd.read_csv(D + 'apl/patients.csv')
G['gsm'] = [x if re.fullmatch(r'GSM\d+', str(x)) else None for x in G.campione]; Pz['gsm'] = [x if re.fullmatch(r'GSM\d+', str(x)) else None for x in Pz.sample_alias]
with h5py.File(H5, 'r') as f:
    gsm = f['meta/samples/geo_accession'][:].astype(str); sym = f['meta/genes/symbol'][:].astype(str); pos = pd.Series(np.arange(len(gsm)), index=gsm); m = f['data/expression']
    def leggi(lista):
        ok = sorted(set(x for x in lista if x in pos.index)); idx = np.sort(pos[ok].values)
        X = (m[:, idx].T if m.shape[0] == len(sym) else m[idx, :]).astype(np.int64)
        return pd.DataFrame(X.T, index=sym, columns=gsm[idx])
    C = leggi(G.gsm.dropna()); P = leggi(Pz.gsm.dropna())
C = C.groupby(level=0).sum(); P = P.groupby(level=0).sum()
G['in_archs4'] = G.gsm.isin(C.columns)
t = G.drop_duplicates(['parte', 'studio', 'confronto', 'lato', 'campione']).groupby(['parte', 'verdetto', 'studio', 'confronto', 'lato'], sort=False).in_archs4.agg(['sum', 'count'])
print('campioni dei confronti in ARCHS4 (presenti su totale):'); print(t.unstack().to_string())
print('\npazienti in ARCHS4:', P.shape[1], 'su', Pz.gsm.nunique(), '| conteggi mediani per paziente (milioni):', round(P.sum().median() / 1e6, 1) if P.shape[1] else None)
C[C.sum(axis=1) >= 10].to_csv(D + 'apl/expression_culture.tsv.gz', sep='\t')
dis = G[G.in_archs4].drop_duplicates(['parte', 'studio', 'confronto', 'lato', 'gsm'])[['parte', 'verdetto', 'studio', 'unita', 'linea', 'confronto', 'lato', 'gsm']]
# a comparison enters the design only if ALL its samples are in ARCHS4
tot = G.drop_duplicates(['parte', 'studio', 'confronto', 'lato', 'campione']).groupby(['parte', 'studio', 'confronto']).campione.count(); pre = dis.groupby(['parte', 'studio', 'confronto']).gsm.count()
buoni = [k for k in tot.index if pre.get(k, 0) == tot[k]]; dis = dis[[k in buoni for k in zip(dis.parte, dis.studio, dis.confronto)]]
dis.to_csv(D + 'apl/expression_design.tsv', sep='\t', index=False); print('confronti completi in ARCHS4:', len(buoni), 'su', len(tot))
if P.shape[1]: P.astype(np.int32).to_parquet(D + 'apl/expression_patients.parquet')
