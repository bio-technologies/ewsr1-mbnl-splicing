import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Prepares the inputs for tcga_sarcoma_survival.R: TCGA sarcomas with splicing score (tcga_all_scores.csv) and TOIL expression.
# usage: python tcga_sarcoma_prepare.py   -> tcga_sarcoma/expression.tsv, tcga_sarcoma/tumors.tsv
import os, json, numpy as np, pandas as pd
D = RADICE + ''; os.makedirs(D + 'tcga_sarcoma', exist_ok=True)
M = pd.read_csv(D + 'tcga_all_scores.csv'); X = pd.read_parquet(DATI + 'trascrittomica/tcga.parquet')
T = M[(M.prog == 'TCGA-SARC') & (M.tipo == 'Primary Tumor') & M.score.notna() & M.id.isin(X.index)].drop_duplicates('id'); E = X.loc[T.id]; E = E.loc[:, E.std() > 0]
J = json.load(open(D + 'stjude_cloud/signature_h.json')); g = [x for x in J['pro'] if x in E.columns]; pro = ((E[g] - E[g].mean()) / E[g].std()).mean(axis=1)
pd.DataFrame({'id': T.id.values, 'punteggio': T.score.values, 'pro': pro.values, 'MBNL1': E['MBNL1'].values, 'MBNL2': E['MBNL2'].values}).to_csv(D + 'tcga_sarcoma/tumors.tsv', sep='\t', index=False)
E.round(4).to_csv(D + 'tcga_sarcoma/expression.tsv', sep='\t'); print('sarcomi', len(T), '| geni', E.shape[1], '| geni di proliferazione', len(g))
