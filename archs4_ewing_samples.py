import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# All the samples of Ewing sarcoma cells in ARCHS4 v2.6: descriptions only (no expression). -> archs4_lines/ewing_meta.tsv
import h5py, re, numpy as np, pandas as pd
H5 = DATI + 'archs4/human_gene_v2.6.h5'; _os.makedirs(RADICE + 'arch', exist_ok=True)
with h5py.File(H5, 'r') as f:
    m = f['meta/samples']; print(list(m.keys()))
    d = {k: np.array([x.decode('utf-8', 'replace') if isinstance(x, bytes) else str(x) for x in m[k][:]]) for k in ('geo_accession', 'series_id', 'title', 'source_name_ch1', 'characteristics_ch1') if k in m}
    for k in ('singlecellprobability', 'alignedreads'):
        if k in m: d[k] = m[k][:]
D = pd.DataFrame(d); D['i'] = np.arange(len(D)); print('campioni', len(D))
txt = (D.title + ' | ' + D.source_name_ch1 + ' | ' + D.characteristics_ch1)
LIN = {'A673': r'A[- ]?673|ASP[- ]?14|SHA673', 'SKNMC': r'SK[- ]?N[- ]?MC', 'TC71': r'TC[- ]?71\b', 'TC32': r'TC[- ]?32\b', 'EW8': r'\bEW[- ]?8\b', 'CHLA10': r'CHLA[- ]?10\b',
       'CHLA9': r'CHLA[- ]?9\b', 'RDES': r'RD[- ]?ES', 'SKES1': r'SK[- ]?ES[- ]?1', 'MHHES1': r'MHH[- ]?ES', 'EWS502': r'EWS?[- ]?502', 'TTC466': r'TTC[- ]?466', 'EW7': r'\bEW[- ]?7\b',
       'ES2/ES8': r'\bES[- ]?[2-8]\b.*ewing|ewing.*\bES[- ]?[2-8]\b', 'POE': r'\bPOE\b', '5838': r'\b5838\b', 'EW1/3/22/24': r'\bEW[- ]?(1|3|22|24)\b', 'SKPNDW': r'SK[- ]?PN[- ]?DW',
       'TC106': r'TC[- ]?106', 'A4573': r'A[- ]?4573', 'STAET': r'STA[- ]?ET', 'CADOES': r'CADO[- ]?ES'}
lin = pd.Series('', index=D.index)
for n, r in LIN.items():
    k = txt.str.contains(r, case=False, regex=True) & (lin == ''); lin[k] = n
ew = txt.str.contains(r'ewing', case=False); lin[(lin == '') & ew] = 'Ewing (linea non riconosciuta)'
E = D[lin != ''].copy(); E['linea'] = lin[lin != '']
if 'singlecellprobability' in E: E = E[E.singlecellprobability.astype(float) < 0.5]
E.to_csv(RADICE + 'archs4_lines/ewing_meta.tsv', sep='\t', index=False)
print('campioni di Ewing (non a cellula singola):', len(E), '| studi', E.series_id.nunique())
print(E.linea.value_counts().to_string())
s = E.groupby('series_id').size(); print('studi con almeno 4 campioni:', (s >= 4).sum(), '| mediana campioni per studio', s.median())
