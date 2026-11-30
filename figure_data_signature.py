import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Tables for the three new figures of the fifth draft (paper/figR/): the signature measures MBNL; silencing the fusion;
# specificity among fusion genes. All from results already saved. usage: python figure_data_signature.py ; then Rscript figure_signature_validation.R
import re, json, numpy as np, pandas as pd
D = RADICE; O = D + 'paper/figR/'; _os.makedirs(O, exist_ok=True)
d = json.load(open(D + 'figure/data.json', encoding='utf-8'))['righe']

# --- Figure 1A: known conditions of MBNL loss (independent comparisons, not used to build the signature)
r = [('Myotonic dystrophy patients', d[0]), ('MBNL depleted in cell lines', d[1])]
pd.DataFrame([(k + 1, n, p['S'], p['st']) for k, (n, q) in enumerate(r) for p in q['punti']], columns=['ordine', 'gruppo', 'S', 'studio']).to_csv(O + 'known.csv', index=False)

# --- Figure 1B: MBNL1 induced at six doses (signature score from the rMATS tables of the authors)
c = pd.read_csv(D + 'results/calibration_rmats.csv'); c[['dose', 'pannello_rmats', 'gsm']].sort_values('dose').to_csv(O + 'doses18.csv', index=False)

# --- Figure 1C: sensitivity to MBNL1 of each cassette exon (maximum dose versus zero), as in signature_specificity.py
t = pd.read_csv(D + 'results/cal_rmats/GSE221838_d0_v_d1000_SE.MATS.JCEC.txt.gz', sep='\t')
def med(s):
    v = [np.nan if x in ('NA', '') else float(x) for x in str(s).split(',')]
    return np.nan if any(np.isnan(v)) else float(np.mean(v))
t['p0'] = [med(x) for x in t.IncLevel1]; t['p1'] = [med(x) for x in t.IncLevel2]; t = t[t.p0.notna() & t.p1.notna()].copy()
t['ad'] = (t.p1 - t.p0).abs(); t['pct'] = t.ad.rank(pct=True) * 100
t['key'] = list(zip(t.chr, t.exonStart_0base, t.exonEnd, t.upstreamEE, t.downstreamES))
m = {}
for q in t.itertuples(): m.setdefault(q.key, (q.pct, q.ad))
E = pd.read_csv(D + 'logan_calibration/events.csv', dtype={'id': str}); P = E[E.gruppo == 'pannello'].copy()
def chiavi(df): return list(zip(df.chr, df.b, df.c - 1, df.a - 1, df.d))
A = pd.read_parquet(D + 'signature_all_exons.parquet'); ok = A.dKD_293T.notna() & A.dKD_HeLa.notna()
risp = A[ok & (np.sign(A.dKD_293T) == np.sign(A.dKD_HeLa)) & (A.dKD.abs() >= .10)]; fermi = A[ok & (A.dKD_293T.abs() < .03) & (A.dKD_HeLa.abs() < .03)]
kp = chiavi(P); ins = [('Signature exons', kp), ('Other MBNL-responsive exons', [k for k in chiavi(risp) if k not in set(kp)]), ('Control exons', chiavi(fermi))]
S = pd.DataFrame([(i + 1, n, m[k][0], m[k][1]) for i, (n, ks) in enumerate(ins) for k in ks if k in m], columns=['ordine', 'gruppo', 'pct', 'ad'])
S.to_csv(O + 'specificity.csv', index=False)
med_ = S.groupby('gruppo', sort=False).pct.median().round(1).tolist(); print('esoni nella tabella', len(t), '| percentili mediani', med_, '| n', S.groupby('gruppo', sort=False).size().tolist())
assert len(t) == 73013 and med_ == [95.3, 87.8, 41.2], med_       # must match results/specificity.log

# --- Figure 2A: fusion silenced (Ewing, DSRCT), spontaneously lost (A673), expressed in healthy cells
cd = open(D + 'results/cd44.log', encoding='utf-8').read(); cl = [float(x) for x in re.findall(r'clone \d: .*?\| S (-?[\d.]+)', cd)]; assert len(cl) == 2, cl
r = [('Fusion silenced, Ewing sarcoma', [(p['S'], p['st']) for p in d[2]['punti']]), ('Fusion lost spontaneously, Ewing sarcoma', [(s, 'GSE344416') for s in cl]),
     ('Fusion silenced, DSRCT', [(p['S'], p['st']) for p in d[3]['punti']]), ('Fusion expressed, mesothelial cells', [(p['S'], p['st']) for p in d[4]['punti']])]
pd.DataFrame([(k + 1, n, s, st) for k, (n, q) in enumerate(r) for s, st in q], columns=['ordine', 'gruppo', 'S', 'studio']).to_csv(O + 'asse5.csv', index=False)

# --- Figure 3: the same experiment for the other fusion genes
f = pd.read_csv(D + 'other_fusions/result.csv'); f = f[f.S.notna()]; g = pd.read_csv(D + 'leukemia_fusions/result2.csv'); g = g[g.S.notna()]
N = {'ccs': 'EWSR1::ATF1, clear cell sarcoma', 'asps': 'ASPSCR1::TFE3, alveolar soft part sarcoma', 'arms': 'PAX3::FOXO1, alveolar rhabdomyosarcoma',
     'syn': 'SS18::SSX, synovial sarcoma', 'mls': 'FUS::DDIT3, myxoid liposarcoma'}
L = {'RUNX1-RUNX1T1': 'RUNX1::RUNX1T1, acute myeloid leukemia', 'PML-RARA': 'PML::RARA, acute promyelocytic leukemia',
     'MLL-AF4': 'KMT2A::AFF1, infant leukemia model', 'TMPRSS2-ERG': 'TMPRSS2::ERG, prostate cancer'}
righe = [('EWSR1::FLI1, Ewing sarcoma', 'EWSR1, small round cell', [(p['S'], p['st']) for p in d[2]['punti']]),
         ('EWSR1::WT1, DSRCT', 'EWSR1, small round cell', [(p['S'], p['st']) for p in d[3]['punti']])]
for k, n in N.items(): q = f[(f.tumore == k) & (f.tipo == 'perdita')]; righe.append((n, 'other sarcomas', list(zip(q.S, q.studio))))
for k, n in L.items(): q = g[(g.tumore == k) & (g.tipo == 'perdita')]; righe.append((n, 'leukemia and carcinoma', list(zip(q.S, q.studio))))
q = f[f.tipo == 'senza_fusione']; righe.append(('Cells without the fusion, same guide RNA', 'control', list(zip(q.S, q.studio))))
X = pd.DataFrame([(k + 1, n, cl_, s, st) for k, (n, cl_, v) in enumerate(righe) for s, st in v], columns=['ordine', 'gruppo', 'classe', 'S', 'studio'])
X.to_csv(O + 'specificity_fus.csv', index=False)
print(X.groupby('gruppo', sort=False).S.agg(['size', 'median']).round(3).to_string())
