import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Systematic search: single tables for the paper and numbers of the sentences with "all" (rules in the work log, 29-30/11/2026).
# Measures nothing: merges the results already written by all_experiments_evaluate.py, all_experiments_other_fusions.py, all_experiments_study_table.py.
#  - all_experiments/paper_ewing.csv     : all public experiments with EWSR1::FLI1 or EWSR1::ERG silenced (line, T, S, K, MBNL1, MBNL2, valid)
#  - all_experiments/paper_expressed.csv  : experiments with EWSR1::FLI1 expressed in cells that do not have it
#  - all_experiments/paper_other.csv     : silencing experiments of the other nine fusions
#  - all_experiments/paper.log           : the numbers
# usage: python all_experiments_tables.py > all_experiments/paper.log
import sys, re, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); pd.set_option('display.max_rows', 300); pd.set_option('display.max_colwidth', 70)
R = RADICE
LINEE = {'A673': 'A673', 'ASP14': 'A673', 'CHLA10': 'CHLA-10', 'EW1': 'EW1', 'TC71': 'TC-71', 'MHHES1': 'MHH-ES-1', 'MHH': 'MHH-ES-1', 'SKNMC': 'SK-N-MC', 'EW8': 'EW8',
         'RDES': 'RD-ES', 'EWS502': 'EWS502', 'CHP100': 'CHP-100', 'TC32': 'TC-32', 'TTC466': 'TTC-466'}
def linea(s):
    k = re.sub('[^A-Z0-9]', '', re.split('[,(/]', str(s))[0].upper())
    return LINEE[k]
T = pd.read_csv(R + 'all_experiments/ewing_before2020/combined_all.csv')
# MBNL expression (simple ratios, log2 silenced / active) from the tables of the individual datasets
m = {}
c = pd.read_csv(R + 'ewing14/result_comparisons.csv')
for x in c.itertuples(): m[(x.studio, x.confronto)] = (x.MBNL1, x.MBNL2, 'ARCHS4 v2.6')
i4 = pd.read_csv(R + 'study2024/combined.csv')
for x in i4.itertuples(): m[(x.studio, x.linea)] = (x.MBNL1, x.MBNL2, 'conteggi degli autori')
for f, fonte in (('ewing_extension/result.csv', None), ('all_experiments/ewing/result.csv', 'ARCHS4 v2.6 o tabelle degli autori'), ('all_experiments/ewing_before2020/result.csv', 'ARCHS4 v2.6')):
    e = pd.read_csv(R + f)
    for x in e.itertuples(): m[(x.studio, x.esperimento)] = (x.MBNL1, x.MBNL2, fonte or x.fonte_espr)
T['linea'] = [linea(x) for x in T.esperimento]
T['MBNL1'] = [m.get((a, b), (np.nan,) * 3)[0] for a, b in zip(T.studio, T.esperimento)]; T['MBNL2'] = [m.get((a, b), (np.nan,) * 3)[1] for a, b in zip(T.studio, T.esperimento)]
T['fonte_espressione'] = [m.get((a, b), ('', '', ''))[2] if not pd.isna(m.get((a, b), (np.nan,))[0]) else '' for a, b in zip(T.studio, T.esperimento)]
T['periodo'] = np.where(T.gruppo == 'fino al 2019', 'fino al 2019', 'dal 2020')
T.round(6).to_csv(R + 'all_experiments/paper_ewing.csv', index=False)

def conto(t, nome):
    zs = t.groupby('studio').z.mean(); zst = zs.sum() / np.sqrt(len(zs)); neg = int((t['T'] < 0).sum())
    print(f'{nome}: esperimenti {len(t)} | studi {t.studio.nunique()} | linee {t.linea.nunique()} | T < 0 in {neg} | S mediano {t.S.median():+.4f} | z per studio {zst:+.2f} | p {stats.norm.cdf(zst):.2g}')
def mb(t, nome):
    e = t[t.MBNL2.notna()]
    print(f'{nome}: con espressione {len(e)} di {len(t)} | MBNL2 su in {int((e.MBNL2 > 0).sum())} (mediana {e.MBNL2.median():+.3f}) | MBNL1 su in {int((e.MBNL1 > 0).sum())} (mediana {e.MBNL1.median():+.3f})')
print('1. SARCOMA DI EWING, FUSIONE SPENTA (EWSR1::FLI1 o EWSR1::ERG)')
d20 = T[T.periodo == 'dal 2020']; d19 = T[T.periodo == 'fino al 2019']
conto(d20, 'dal 2020, tutti i leggibili'); conto(d20[d20.valido], 'dal 2020, validi')
conto(d20[d20.gruppo == 'i 14 fissati prima'], 'dal 2020, i 14 fissati prima'); conto(d20[d20.gruppo != 'i 14 fissati prima'], 'dal 2020, gli altri')
conto(d19, 'fino al 2019, tutti i leggibili'); conto(d19[d19.valido], 'fino al 2019, validi')
conto(T, 'tutti gli esperimenti pubblici'); conto(T[T.valido], 'tutti, validi')
print('linee dal 2020:', ', '.join(sorted(d20.linea.unique()))); print('linee in tutto:', ', '.join(sorted(T.linea.unique())))
print('linee per numero di esperimenti (tutti):', T.linea.value_counts().to_dict())
print('fuori da A673 (tutti):', end=' '); conto(T[T.linea != 'A673'], '')
print('con T >= 0:'); print(T[T['T'] >= 0][['periodo', 'studio', 'esperimento', 'T', 'S', 'K', 'valido']].round(3).to_string(index=False))
print('non validi:'); print(T[~T.valido][['periodo', 'studio', 'esperimento', 'T', 'S', 'K']].round(3).to_string(index=False))
mb(d20, 'MBNL dal 2020'); mb(d20[d20.gruppo != 'i 14 fissati prima'], 'MBNL dal 2020, oltre i 14'); mb(d19, 'MBNL fino al 2019'); mb(T, 'MBNL tutti'); mb(T[T.valido], 'MBNL tutti, validi')
e = T[T.MBNL1.notna()]
print(f'S contro variazione di MBNL1, tutti ({len(e)}): Spearman {stats.spearmanr(e.S, e.MBNL1)[0]:+.3f} (p {stats.spearmanr(e.S, e.MBNL1)[1]:.2g}) | contro MBNL2 {stats.spearmanr(e.S, e.MBNL2)[0]:+.3f} (p {stats.spearmanr(e.S, e.MBNL2)[1]:.2g})')
e2 = e[e.gruppo != 'i 14 fissati prima']
print(f'S contro variazione di MBNL1, oltre i 14 ({len(e2)}): Spearman {stats.spearmanr(e2.S, e2.MBNL1)[0]:+.3f} (p {stats.spearmanr(e2.S, e2.MBNL1)[1]:.2g}) | contro MBNL2 {stats.spearmanr(e2.S, e2.MBNL2)[0]:+.3f} (p {stats.spearmanr(e2.S, e2.MBNL2)[1]:.2g})')

print('\n2. EWSR1::FLI1 ESPRESSA IN CELLULE CHE NON LA HANNO')
E = []
for f in ('ewing_extension/result.csv', 'all_experiments/ewing/result.csv', 'all_experiments/ewing_before2020/result.csv'):
    e = pd.read_csv(R + f); e = e[e.tipo.str.contains('espressa')]
    E.append(e[['studio', 'esperimento', 'linea', 'n', 'esoni', 'T', 'S', 'K', 'NR0B1', 'NKX2_2', 'MBNL1', 'MBNL2']])
E = pd.concat(E, ignore_index=True); E['leggibile'] = E['T'].notna()
E['bersagli_accesi'] = np.where(E.NR0B1.isna(), '', np.where((E.NR0B1 >= 1) | (E.NKX2_2 >= 1), 'sì', 'no'))
E.round(6).to_csv(R + 'all_experiments/paper_expressed.csv', index=False); print(E.round(3).to_string(index=False))
L = E[E.leggibile]; ce = L[L.bersagli_accesi != '']
print(f'esperimenti {len(E)} | studi {E.studio.nunique()} | leggibili {len(L)} di {L.studio.nunique()} studi | T > 0 in {int((L["T"] > 0).sum())} | S mediano {L.S.median():+.4f} | S fra {L.S.min():+.3f} e {L.S.max():+.3f}')
print(f'leggibili con espressione {len(ce)} | bersagli noti accesi (NR0B1 o NKX2-2 almeno +1 log2) in {int((ce.bersagli_accesi == "sì").sum())} | trascritto di fusione presente (K > 0) in {int((L.K > 0).sum())} di {len(L)}')

print('\n3. LE ALTRE NOVE FUSIONI, FUSIONE SPENTA')
A = pd.read_csv(R + 'all_experiments/other_fusions/combined.csv'); A.round(6).to_csv(R + 'all_experiments/paper_other.csv', index=False); P = pd.read_csv(R + 'all_experiments/other_fusions/per_fusion.csv')
print(P.round(4).to_string(index=False))
print(f'in tutto: esperimenti {len(A)} | studi {A.studio.nunique()} | fusioni {A.fusione.nunique()} | T < 0 in {int((A["T"] < 0).sum())} | S mediano {A.S.median():+.4f}')
for fu, q in A.groupby('fusione', sort=False): print(f'   {fu}: S = ' + '; '.join('%+.2f' % s for s in q.S))
sar = ['EWSR1::ATF1', 'FUS::DDIT3', 'SS18::SSX', 'PAX3::FOXO1', 'ASPSCR1::TFE3']
print('sarcomi:', len(A[A.fusione.isin(sar)]), 'esperimenti di', A[A.fusione.isin(sar)].studio.nunique(), 'studi | leucemie e prostata:', len(A[~A.fusione.isin(sar)]), 'di', A[~A.fusione.isin(sar)].studio.nunique())

print('\n4. LA RICERCA')
C = pd.read_csv(R + 'all_experiments/table_counts.tsv', sep='\t'); S = pd.read_csv(R + 'all_experiments/table_studies.tsv', sep='\t', dtype=str).fillna('')
print(C.to_string(index=False))
print(f'voci {len(S)} | chiavi diverse {S.chiave.nunique()} | fasi {S.fase.nunique()} | con RNA-seq e fusione o linea {int(C.con_RNA_seq_e_fusione_o_linea.sum())} | con manipolazione nel testo {int(C.con_manipolazione_nel_testo.sum())}')
print('etichette:', S.etichetta.value_counts().to_dict())
ew = C[C.fase.isin(['ewing', 'ewing_prima'])]; al = C[~C.fase.isin(['ewing', 'ewing_prima', 'dsrct'])]
print(f'Ewing: voci {int(ew.voci.sum())} | lette (RNA-seq e fusione o linea) {int(ew.con_RNA_seq_e_fusione_o_linea.sum())} | DSRCT: voci {int(C[C.fase == "dsrct"].voci.sum())} | altre nove: voci {int(al.voci.sum())}')

print('\n5. QUOTA DELLO SPOSTAMENTO SPIEGATA DALLA QUANTITA DI MBNL1 (come calibration_explained_fraction.py: mediana, fra gli esperimenti, di k x variazione di MBNL1 / S)')
import json
k = json.load(open(R + 'results/calibration_k.json'))['k']; q = T[T.MBNL1.notna()].copy(); q['quota'] = k * q.MBNL1 / q.S
for nome, t in (('i 14 fissati prima', q[q.gruppo == 'i 14 fissati prima']), ('tutti gli altri', q[q.gruppo != 'i 14 fissati prima']), ('tutti', q), ('tutti, A673', q[q.linea == 'A673']), ('tutti, altre linee', q[q.linea != 'A673'])):
    print(f'{nome}: esperimenti {len(t)} | pendenza {k:+.4f} | quota mediana {t.quota.median():.3f} | S mediano {t.S.median():+.3f} | variazione mediana di MBNL1 {t.MBNL1.median():+.3f}')
