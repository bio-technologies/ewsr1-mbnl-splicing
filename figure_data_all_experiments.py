import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Tables for the two figures remade with all the public experiments (search of 29-30 November 2026): shift of the signature when the
# fusion is silenced or expressed (paper/figR/asse11.csv, dose11.csv), and the other fusion oncogenes (paper/figR/specificity_fus11.csv).
# It starts from the tables of all_experiments_tables.py and, for what does not change (fusion lost by itself, DSRCT, cells without the fusion), from those of figure_data_signature.py.
# usage: python figure_data_signature.py ; python all_experiments_tables.py > all_experiments/paper.log ; python figure_data_all_experiments.py ; then Rscript figure_fusion_silencing.R
import pandas as pd
D = RADICE; O = D + 'paper/figR/'
E = pd.read_csv(D + 'all_experiments/paper_ewing.csv'); X = pd.read_csv(D + 'all_experiments/paper_expressed.csv'); A = pd.read_csv(D + 'all_experiments/paper_other.csv')
a5 = pd.read_csv(O + 'asse5.csv'); d5 = pd.read_csv(O + 'dose.csv'); s5 = pd.read_csv(O + 'specificity_fus.csv')
assert len(E) == 47 and len(A) == 43, (len(E), len(A))

# --- fig112, panel A: one row per set; "primi" = the 14 experiments of the ten studies chosen before any measurement
r = []
for x in E[E.periodo == 'dal 2020'].itertuples(): r.append((1, 'Ewing sarcoma, fusion silenced, since 2020', x.S, x.studio, int(x.gruppo == 'i 14 fissati prima'), int(x.valido)))
for x in E[E.periodo == 'fino al 2019'].itertuples(): r.append((2, 'Ewing sarcoma, fusion silenced, until 2019', x.S, x.studio, 0, int(x.valido)))
for x in a5[a5.ordine == 2].itertuples(): r.append((3, 'Ewing sarcoma, fusion lost spontaneously', x.S, x.studio, 0, 1))
for x in a5[a5.ordine == 3].itertuples(): r.append((4, 'DSRCT, fusion silenced', x.S, x.studio, 0, 1))
for x in a5[a5.ordine == 4].itertuples(): r.append((5, 'EWSR1::WT1 expressed in mesothelial cells', x.S, x.studio, 0, 1))
for x in X[X.leggibile].itertuples(): r.append((6, 'EWSR1::FLI1 expressed in non-Ewing cells', x.S, x.studio, 0, 1))
F = pd.DataFrame(r, columns=['ordine', 'gruppo', 'S', 'studio', 'primi', 'valido']); F.to_csv(O + 'asse11.csv', index=False)
print(F.groupby('gruppo', sort=False).S.agg(['size', 'median']).round(3).to_string())

# --- fig112, panel B: dose. Ewing sarcoma: all the experiments; "rna" = 1 if the silencing acts on the RNA (siRNA, shRNA), 0 if CRISPR, dCas9 or degradation of the protein
rna = ~E.esperimento.str.contains('degradazione|CRISPR|dCas9|knockout|fusione tolta', case=False)
d = pd.concat([pd.DataFrame(dict(tumore='Ewing', K=E.K, S=E.S, rna=rna.astype(int))), pd.DataFrame(dict(tumore='DSRCT', K=d5[d5.tumore == 'DSRCT'].K, S=d5[d5.tumore == 'DSRCT'].S, rna=1))], ignore_index=True)
d.to_csv(O + 'dose11.csv', index=False); print('dose: Ewing', int((d.tumore == 'Ewing').sum()), '| con siRNA o shRNA', int(rna.sum()), '| DSRCT', int((d.tumore == 'DSRCT').sum()))

# --- fig113: the other fusion oncogenes, all the experiments
N = {'EWSR1::ATF1': ('EWSR1::ATF1, clear cell sarcoma', 'other sarcomas'), 'ASPSCR1::TFE3': ('ASPSCR1::TFE3, alveolar soft part sarcoma', 'other sarcomas'),
     'PAX3::FOXO1': ('PAX3::FOXO1, alveolar rhabdomyosarcoma', 'other sarcomas'), 'SS18::SSX': ('SS18::SSX, synovial sarcoma', 'other sarcomas'),
     'FUS::DDIT3': ('FUS::DDIT3, myxoid liposarcoma', 'other sarcomas'), 'RUNX1::RUNX1T1': ('RUNX1::RUNX1T1, acute myeloid leukemia', 'leukemia and carcinoma'),
     'PML::RARA': ('PML::RARA, acute promyelocytic leukemia', 'leukemia and carcinoma'), 'KMT2A::AFF1': ('KMT2A::AFF1, acute lymphoblastic leukemia', 'leukemia and carcinoma'),
     'TMPRSS2::ERG': ('TMPRSS2::ERG, prostate cancer', 'leukemia and carcinoma')}
righe = [('EWSR1::FLI1 or EWSR1::ERG, Ewing sarcoma', 'EWSR1, small round cell', list(zip(E.S, E.studio))),
         ('EWSR1::WT1, DSRCT', 'EWSR1, small round cell', [(x.S, x.studio) for x in s5[s5.gruppo == 'EWSR1::WT1, DSRCT'].itertuples()])]
for k, (n, c) in N.items(): q = A[A.fusione == k]; righe.append((n, c, list(zip(q.S, q.studio))))
q = s5[s5.classe == 'control']; righe.append(('Cells without the fusion, same guide RNA', 'control', list(zip(q.S, q.studio))))
S = pd.DataFrame([(k + 1, n, c, s, st) for k, (n, c, v) in enumerate(righe) for s, st in v], columns=['ordine', 'gruppo', 'classe', 'S', 'studio'])
S.to_csv(O + 'specificity_fus11.csv', index=False); print(S.groupby('gruppo', sort=False).S.agg(['size', 'median']).round(3).to_string())
