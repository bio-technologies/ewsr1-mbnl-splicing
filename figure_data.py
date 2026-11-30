import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Tables for the R figures (paper/figR/*.csv), from the same files used by the Python figures.
# usage: python figure_data.py ; then Rscript figure_mbnl_and_tumors.R
import re, json, pandas as pd
D = RADICE; O = D + 'paper/figR/'; _os.makedirs(O, exist_ok=True)
# 1. axis: S of each comparison
d = json.load(open(D + 'figure/data.json', encoding='utf-8'))
EN = ['Myotonic dystrophy patients', 'MBNL depleted', 'Fusion silenced, Ewing sarcoma', 'Fusion silenced, DSRCT',
      'Fusion expressed, healthy cells', 'Other fusion oncogenes', 'Cells without fusion']
pd.DataFrame([(k + 1, EN[k], p['S'], p['st']) for k, r in enumerate(d['righe']) for p in r['punti']], columns=['ordine', 'gruppo', 'S', 'studio']).to_csv(O + 'axis.csv', index=False)
# 2. dose
E = pd.read_csv(D + 'results/dose.csv').dropna(subset=['K', 'S', 'MBNL1']).assign(tumore='Ewing')
Ds = pd.read_csv(D + 'results/dsrct_dose.csv'); Ds = Ds[Ds.tipo == 'perdita'].assign(tumore='DSRCT')
pd.concat([E[['tumore', 'K', 'S', 'MBNL1']], Ds[['tumore', 'K', 'S', 'MBNL1']]]).to_csv(O + 'dose.csv', index=False)
# 3. MBNL2 and MBNL1 per comparison
e = pd.read_csv(D + 'ewing14/result_comparisons.csv'); x = pd.read_csv(D + 'escla/result.csv', index_col=0); x = x[(x.NR0B1 <= -.5) | (x['NKX2-2'] <= -.5)]
m = pd.read_csv(D + 'dsrct/mbnl.csv')
G = [('Ewing, silenced\n(RNA-seq)', e.MBNL2, e.MBNL1), ('Ewing, silenced\n(microarray)', x.MBNL2_spento - x.MBNL2_acceso, x.MBNL1_spento - x.MBNL1_acceso),
     ('DSRCT, silenced', m[m.tipo == 'perdita'].MBNL2, m[m.tipo == 'perdita'].MBNL1), ('Mesothelial,\nfusion expressed', m[m.tipo != 'perdita'].MBNL2, m[m.tipo != 'perdita'].MBNL1)]
pd.DataFrame([(k + 1, g, gene, v) for k, (g, a, b) in enumerate(G) for gene, vv in (('MBNL2', a), ('MBNL1', b)) for v in vv], columns=['ordine', 'gruppo', 'gene', 'log2']).to_csv(O + 'mbnl.csv', index=False)
# 4. calibration
S = pd.read_csv(D + 'results/calibration_S.csv'); C = pd.read_csv(D + 'results/saturation_curve.csv'); m1 = C.groupby('dose').MBNL1_usata.mean(); base = float(m1.loc[0.0])
S['dM'] = [float(m1.loc[q]) - base for q in S.dose]; S[['dose', 'dM', 'S']].to_csv(O + 'tar_doses.csv', index=False)
pd.read_csv(D + 'results/calibration_fraction.csv')[['gruppo', 'MBNL1', 'S', 'quota_spiegata']].to_csv(O + 'tar_comparisons.csv', index=False)
k = json.load(open(D + 'results/calibration_k.json'))['k']
lo, hi = [float(v) for v in re.search(r'da \+?(-?[\d.]+) a \+?(-?[\d.]+) log2', open(D + 'results/saturation.log', encoding='utf-8').read()).groups()]
pd.DataFrame([dict(k=k, lo=lo, hi=hi)]).to_csv(O + 'tar_par.csv', index=False)
# 5. tumors: score versus MBNL1
t = pd.read_csv(D + 'dsrct_tumors/result.csv', index_col=0); t = t[t.tessuto == 'DSRCT'].dropna(subset=['punteggio', 'MBNL1'])
eb = pd.read_csv(D + 'results/biopsies.csv').dropna(subset=['punteggio', 'MBNL1']); tp = pd.read_csv(D + 'results/pdx_tumors.csv').dropna(subset=['punteggio', 'MBNL1'])
sa = pd.read_csv(D + 'tcga_sarcoma/tumors.tsv', sep='\t'); rm = pd.read_csv(D + 'rhabdomyosarcoma/SRP455459.csv', index_col=0).dropna(subset=['punteggio', 'MBNL1'])
P = [('DSRCT, patient tumors', t, None), ('Ewing sarcoma, patient biopsies', eb, None), ('Rhabdomyosarcoma, patient tumors', rm, None),
     ('Pediatric sarcomas, xenografts', tp, 'tipo'), ('Adult sarcomas (TCGA)', sa, None)]
pd.concat([pd.DataFrame(dict(ordine=i + 1, raccolta=n, MBNL1=q.MBNL1.values, punteggio=q.punteggio.values, tipo=(q[c].values if c else ''))) for i, (n, q, c) in enumerate(P)]).to_csv(O + 'tumors.csv', index=False)
# 6. all genes versus the score
pd.read_csv(D + 'shared_program.csv', index_col=0)[['A_DSRCT', 'B_topo', 'C_TCGA', 'D_linee']].to_csv(O + 'genes.csv')
print('scritte', ['axis.csv', 'dose.csv', 'genes.csv', 'mbnl.csv', 'tar_comparisons.csv', 'tar_doses.csv', 'tar_par.csv', 'tumors.csv'])      # only the tables written by this program
