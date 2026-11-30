import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Supplementary tables of the manuscript: paper/supplementary_tables.xlsx (Tables S1, S2, S3, S6, S7 and S8) and paper/supplementary_table_s8.tsv.
# Tables S4 and S5 (experiments of the first ten studies on Ewing sarcoma and of DSRCT) are in the Supplementary Materials section of the manuscript PDF.
# Everything from the results stored in the repository; the numbers and the outcomes of Table S8 come from the reproduction block reproduce/c26_criteria.py.
# Usage: python supplementary_tables.py
import re, pickle, importlib.util, pandas as pd, numpy as np

# --- S1, S2 and S3: experiments of the first ten studies on Ewing sarcoma, of DSRCT and of the other fusions; analyses with a negative outcome
import pandas as pd, numpy as np
D = RADICE
TU = {'ccs': 'Clear cell sarcoma (EWSR1::ATF1)', 'mls': 'Myxoid liposarcoma (FUS::DDIT3)', 'syn': 'Synovial sarcoma (SS18::SSX)', 'arms': 'Alveolar rhabdomyosarcoma (PAX3::FOXO1)',
      'asps': 'Alveolar soft part sarcoma (ASPSCR1::TFE3)', 'nut': 'NUT carcinoma (BRD4::NUT)', 'RUNX1-RUNX1T1': 'Acute myeloid leukemia (RUNX1::RUNX1T1)', 'MLL-AF4': 'Infant leukemia (KMT2A::AFF1)',
      'PML-RARA': 'Acute promyelocytic leukemia (PML::RARA)', 'TMPRSS2-ERG': 'Prostate cancer (TMPRSS2::ERG)'}
TP = {'perdita': 'fusion silenced', 'accensione': 'fusion expressed', 'inversa': 'fusion expressed', 'senza_fusione': 'cells without fusion (control)'}
LA = {'perdita': 'treated', 'controllo': 'control'}
# S1: samples and groups
e = pd.read_csv(D + 'ewing_groups.csv').assign(tumore='Ewing sarcoma (EWSR1::FLI1)', tipo='perdita')
d = pd.read_csv(D + 'dsrct/groups.csv').assign(tumore='DSRCT (EWSR1::WT1)')
f = pd.concat([pd.read_csv(D + 'other_fusions/groups.csv'), pd.read_csv(D + 'leukemia_fusions/groups2.csv')]); f['tumore'] = f.tumore.map(TU)
S1 = pd.concat([e, d, f])[['tumore', 'studio', 'tipo', 'confronto', 'lato', 'run', 'titolo']]
S1['tipo'] = S1.tipo.map(TP); S1['lato'] = S1.lato.map(LA).fillna('treated')
S1.columns = ['Tumor (fusion)', 'Study (SRA)', 'Experiment type', 'Comparison', 'Group', 'Run', 'Sample title']
# S2: comparisons
ce = pd.read_csv(D + 'ewing14/result_comparisons.csv')[['studio', 'confronto', 'n', 'S', 'T', 'MBNL1', 'MBNL2']].assign(tumore='Ewing sarcoma (EWSR1::FLI1)', tipo='perdita')
ke = pd.read_csv(D + 'results/dose.csv')[['studio', 'confronto', 'K']]; ce = ce.merge(ke, on=['studio', 'confronto'], how='left')
cd = pd.read_csv(D + 'dsrct/mbnl.csv')[['studio', 'tipo', 'confronto', 'S', 'T', 'MBNL1', 'MBNL2']].assign(tumore='DSRCT (EWSR1::WT1)')
kd = pd.read_csv(D + 'results/dsrct_dose.csv')[['studio', 'confronto', 'K']]; cd = cd.merge(kd, on=['studio', 'confronto'], how='left')
cf = pd.concat([pd.read_csv(D + 'other_fusions/result.csv'), pd.read_csv(D + 'leukemia_fusions/result2.csv')])
cf = cf.merge(pd.read_csv(D + 'other_fusions/mbnl.csv')[['studio', 'confronto', 'MBNL1', 'MBNL2']], on=['studio', 'confronto'], how='left')
cf['n'] = cf.n_lato1.astype(str) + 'v' + cf.n_ctrl.astype(str); cf['tumore'] = cf.tumore.map(TU)
S2 = pd.concat([ce, cd, cf])[['tumore', 'studio', 'tipo', 'confronto', 'n', 'S', 'T', 'MBNL1', 'MBNL2', 'K']]
S2['tipo'] = S2.tipo.map(TP)
for c in ('S', 'T', 'MBNL1', 'MBNL2', 'K'): S2[c] = S2[c].astype(float).round(3)
S2.columns = ['Tumor (fusion)', 'Study (SRA)', 'Experiment type', 'Comparison', 'Samples (treated v control)', 'Splicing shift S', 'T statistic',
              'MBNL1 change (log2)', 'MBNL2 change (log2)', 'Fusion transcript change (log2)']
# S3: analyses with a negative or inconclusive outcome (from the analysis log)
S3 = pd.DataFrame([
 ('Explaining the Ewing sarcoma excess', 'MBNL2 abundance', 'Effect of MBNL2 abundance on the signature is at most one tenth of that of MBNL1 across 898 public comparisons', 'Not explained'),
 ('Explaining the Ewing sarcoma excess', 'Other MBNL1 isoforms (exons of 204, 36, 95 and 93 nt)', 'No exon changed outside the A-673 line (median change below 0.05)', 'Not explained'),
 ('Explaining the Ewing sarcoma excess', 'RBFOX2 (ENCODE knockdown footprint and eCLIP sites)', 'Footprint valid, but adds 0.015 of variance across exons', 'Not explained'),
 ('Explaining the Ewing sarcoma excess', 'CELF1 (ENCODE knockdown footprint)', 'Footprint not reproducible across cell lines; not consistent with CELF2 footprint', 'Not explained'),
 ('Explaining the Ewing sarcoma excess', 'TDP-43, hnRNP H/F, hnRNP A3 footprints', 'No similarity with the unexplained component', 'Not explained'),
 ('Explaining the Ewing sarcoma excess', '125 knockdown footprints of 72 splicing regulators', 'No regulator reproducible across two independent studies', 'Not explained'),
 ('Explaining the Ewing sarcoma excess', 'Epithelial-mesenchymal transition signature', 'Correlation with the excess 0.67 within Ewing sarcoma, not above random gene sets; not replicated in other tumors', 'Inconclusive'),
 ('Explaining the Ewing sarcoma excess', 'PKC-beta (PRKCB) expression, isoforms and phosphoproteomics', 'No association with the excess within Ewing sarcoma', 'Not explained'),
 ('Sequence features', 'UG-rich motifs upstream of exons included more than expected', 'Enriched within 60 nt upstream (two exon sets); bound by CELF2 in CLIP data', 'Positive, descriptive'),
 ('Mechanism of MBNL repression', 'Fusion protein binding near MBNL1 (ChIP-seq)', 'EWSR1::WT1 binds the first intron of MBNL1 in DSRCT cells; EWSR1::FLI1 binding varies among Ewing sarcoma lines', 'Inconclusive'),
 ('Mechanism of MBNL repression', 'DNA methylation of MBNL1/MBNL2 promoters (18 Ewing sarcoma lines)', 'No relation with expression; no change upon fusion silencing', 'Negative'),
 ('Mechanism of MBNL repression', 'HDAC inhibitors', 'Raise MBNL2 about 2-fold, lower MBNL1, do not move the signature', 'Negative for the signature'),
 ('Mechanism of MBNL repression', 'STAG2 loss (isogenic cell lines)', 'MBNL2 follows the change in fusion program (rho = -0.75, 11 comparisons)', 'Positive in culture; not seen in patient tumors'),
 ('Patient tumors', 'Fusion activity vs MBNL in Ewing sarcoma (419 tumors, 7 collections)', 'Pooled partial correlation +0.15 (MBNL1) and +0.07 (MBNL2)', 'Negative'),
 ('Patient tumors', 'Fusion activity vs MBNL1 in DSRCT (three collections)', '-0.45 in the largest collection; -0.16 and -0.17 in two smaller ones', 'Partly replicated'),
 ('Patient tumors', 'Directly measured fusion transcript vs MBNL1 (DSRCT, Ewing biopsies)', 'No association after accounting for sample composition', 'Negative'),
 ('Patient tumors', 'Single-cell analyses (DSRCT and Ewing sarcoma, 10 patients each)', 'Expected direction in DSRCT, not above random gene sets in pure tumor cells', 'Inconclusive'),
 ('Patient tumors', 'MBNL2 and overall survival, Ewing sarcoma (171 patients, 4 collections)', 'Hazard ratio 1.33 per SD decrease; not independent of MYBL2', 'Not independent'),
 ('Patient tumors', 'Signature and survival, adult sarcomas', 'Associated with death in TCGA, opposite direction for metastasis in a second collection', 'Not replicated'),
 ('Drugs', 'Trabectedin (biopsies of 8 patients), lurbinectedin, seclidemstat', 'Do not reproduce fusion silencing on the signature', 'Negative'),
 ('Other fusion oncogenes', 'RUNX1::RUNX1T1, KMT2A::AFF1, PML::RARA, TMPRSS2::ERG', 'Small or absent shift; too few experiments for PML::RARA', 'Negative or insufficient data'),
], columns=['Topic', 'Analysis', 'Result', 'Outcome'])

# --- additions: Ewing sarcoma cells that lost the fusion (GSE344416); retinoic acid with and without PML::RARA (Note S3)
c1, c2 = list(S1.columns), list(S2.columns)
# --- A673 cells without fusion transcript
log = open(D + 'results/cd44.log', encoding='utf-8').read()
righe = re.findall(r'^\s*(SRR\d+)\s+(CD\d+High_clone\d_biol rep \d)\s+(CD\d+)\s+(\d)\s*$', log, flags=re.M); assert len(righe) == 8, righe
EW = 'Ewing sarcoma (EWSR1::FLI1)'; NOME = 'A-673, CD44-high (no fusion transcript) v CD99-high'
S1 = pd.concat([S1, pd.DataFrame([(EW, 'GSE344416', 'fusion lost spontaneously', NOME, 'treated' if p == 'CD44' else 'control', r, t) for r, t, p, k in righe], columns=c1)])
m = re.search(r'tutte: .*?T (-?[\d.]+) .*?\| S (-?[\d.]+)', log); cl = re.findall(r'clone (\d): .*?T (-?[\d.]+) .*?\| S (-?[\d.]+)', log)
S2 = pd.concat([S2, pd.DataFrame([(EW, 'GSE344416', 'fusion lost spontaneously', NOME, '4v4', float(m.group(2)), float(m.group(1)), np.nan, np.nan, np.nan)]
                                 + [(EW, 'GSE344416', 'fusion lost spontaneously', NOME + ', clone ' + k, '2v2', float(s), float(t), np.nan, np.nan, np.nan) for k, t, s in cl], columns=c2)])
# --- retinoic acid, arsenic and expression of PML::RARA
TIPO = {'A1': 'retinoic acid, cells with PML::RARA', 'A2': 'arsenic trioxide, cells with PML::RARA', 'A3-HL60': 'retinoic acid, cells without fusion',
        'A3-T': 'retinoic acid, cells without fusion', 'A3-AP1060': 'retinoic acid, resistant cells with PML::RARA', 'A4': 'fusion expressed'}
APL = 'Acute promyelocytic leukemia (PML::RARA)'
g = pd.read_csv(D + 'apl/groups.csv'); g = g[(g.verdetto == 'si') & g.parte.isin(TIPO) & ~g.confronto.str.contains('shRNA contro PML-RARA')]
S1 = pd.concat([S1, pd.DataFrame(dict(zip(c1, [APL, g.studio, g.parte.map(TIPO), g.confronto, g.lato.map({'trattato': 'treated', 'controllo': 'control'}).fillna(g.lato), g.run, g.titolo])))])
a = pd.read_csv(D + 'apl/culture.csv'); a = a[(a.verdetto == 'si') & a.parte.isin(TIPO) & ~a.confronto.str.contains('shRNA contro PML-RARA')]
S2 = pd.concat([S2, pd.DataFrame(dict(zip(c2, [APL, a.studio, a.parte.map(TIPO), a.confronto + np.where(a.valido == 'no', ' (not valid: duplicated samples)', ''),
                                                a.nt.astype(str) + 'v' + a.nc.astype(str), a.S.round(3), a['T'].round(3), np.nan, np.nan, np.nan])))])
# --- negative analyses added
S3 = S3[S3.Analysis != 'RUNX1::RUNX1T1, KMT2A::AFF1, PML::RARA, TMPRSS2::ERG']
S3 = pd.concat([S3, pd.DataFrame([
 ('Other fusion oncogenes', 'RUNX1::RUNX1T1, KMT2A::AFF1, TMPRSS2::ERG', 'Small or absent shift (median S -0.13 for RUNX1::RUNX1T1; one or two comparisons for the others)', 'Negative or insufficient data'),
 ('Other fusion oncogenes', 'PML::RARA: retinoic acid in cells with (NB4) and without (HL-60) the fusion', 'Median S -0.22 (8 comparisons) v -0.15 (6 comparisons), p = 0.21; expressing PML::RARA does not induce the fetal state', 'Not specific to the fusion'),
 ('Patient tumors', 'Natural experiments in Ewing sarcoma (fusion type, stage, STAG2 mutation, xenograft v patient tumor, hypoxia)', 'None changed fusion activity measurably in bulk tumors', 'Not informative'),
 ('Patient tumors', 'Chemotherapy in DSRCT (5 untreated v 22 treated tumors)', 'MBNL1 and MBNL2 lower in untreated tumors, fusion activity unchanged; explained by proliferation', 'Not attributable to the fusion'),
 ('Patient tumors', 'Deconvolution of tumor-cell expression (BayesPrism)', 'Did not recover a planted effect in mixtures with known truth', 'Not usable'),
], columns=list(S3.columns))])

# --- the word "experiment" as in the text; Table S6: experiments with known loss of MBNL used to validate the signature
S1 = S1.rename(columns={'Comparison': 'Experiment'}); S2 = S2.rename(columns={'Comparison': 'Experiment'})
for c in S3.columns:
    S3[c] = S3[c].astype(str).str.replace('comparisons', 'experiments').str.replace('comparison', 'experiment')
# names of the experiments: they were partly in Italian
TRAD = [('A673 (ASP14), 7 giorni', 'A673 (ASP14), 7 days (same samples as SRP185614; not counted)'), ('shRNA inducibile', 'inducible shRNA'),
        ('TC71, spegnimento', 'TC71, silencing'), ('EF basso contro alto', 'low v high fusion'), ('contro ri-espressione', 'v re-expression'),
        ('(senza fusione)', '(no fusion)'), ('degradazione', 'degradation'), ('giorno 3', 'day 3'), ('modello fetale', 'fetal model'),
        ('arsenico', 'arsenic trioxide'), ('4 giorni', '4 days'), ('(linfoma T)', '(T-cell lymphoma)'), ('(APL resistente)', '(resistant APL)'),
        ('PML-RARA acceso con zinco', 'PML-RARA induced with zinc'), ('NB4 e sh0', 'NB4 and sh0'), (' contro ', ' v ')]
for T_ in (S1, S2):
    for a_, b_ in TRAD: T_['Experiment'] = T_['Experiment'].astype(str).str.replace(a_, b_, regex=False)
import re as _re
_it = _re.compile(r'\b(contro|giorn[oi]|senza|spegniment\w*|acces[oa]|inducibile|degradazione|modello|linfoma|resistente|arsenico|basso|alto|fetale)\b')
_res = sorted(set(x for T_ in (S1, S2) for x in T_['Experiment'] if _it.search(x))); assert not _res, _res
# survival: same form as Note S4
k_ = S3.Analysis.str.startswith('MBNL2 and overall survival'); assert k_.sum() == 1
S3.loc[k_, 'Result'] = 'Hazard ratio 0.58 for MBNL2 above the median (p = 0.025); clear in two of four cohorts; not independent of MYBL2'
# analyses of 28-29 November 2026 (standard tools)
S3 = pd.concat([S3, pd.DataFrame([
    dict(Topic='Patient tumors', Analysis='Purity correction with ESTIMATE (stromal and immune scores) instead of the in-house normal-cell score', Result='Signature v MBNL1: -0.64 in DSRCT tumors (57), -0.66 in adult sarcomas (224); fusion activity v MBNL1 in DSRCT: -0.38 across tumors, -0.29 per patient (p = 0.051)', Outcome='Main association confirmed; fusion activity borderline'),
    dict(Topic='Patient tumors', Analysis='Activity of the MBNL1 co-expression network (corto) in tumors other than those used to build it', Result='Signature v network activity: -0.46 (DSRCT), -0.64 (xenografts), -0.17 (adult sarcomas); adds nothing to MBNL1 expression; survival in Ewing sarcoma: hazard ratio 0.96 (p = 0.38)', Outcome='Not better than MBNL1 expression'),
    dict(Topic='Mechanism', Analysis='Inherited risk loci of Ewing sarcoma (Open Targets)', Result='MBNL1, MBNL2 and MBNL3 are not among the 31 genes with genetic evidence', Outcome='No evidence'),
    dict(Topic='Mechanism', Analysis='Genes whose knockdown raises MBNL1 or MBNL2 (LINCS shRNA signatures, 3,808 genes, 8 cell lines)', Result='Two candidates for MBNL2 that are also activated by the fusion (NUDT14, NDUFS6); up to 7 expected by chance', Outcome='No candidate'),
    dict(Topic='Mechanism', Analysis='Transcription factors upstream of MBNL1 or MBNL2 in tumor co-expression networks (corto, Ewing sarcoma and DSRCT)', Result='No factor has MBNL1 or MBNL2 as a negative target in both networks', Outcome='No candidate'),
    dict(Topic='Mechanism', Analysis='Public ChIP-seq of the fusion near MBNL1 and MBNL2 (ReMap 2022, ChIP-Atlas; 13 Ewing sarcoma cell lines, one DSRCT cell line)', Result='A peak within 10 kb of the MBNL1 start in 6 of 13 Ewing sarcoma lines and in the DSRCT line; none consistent for MBNL2; one gene in eight passes the same rule', Outcome='Weak evidence for MBNL1; none for MBNL2'),
])], ignore_index=True)
# analyses of 29 November 2026
S3 = pd.concat([S3, pd.DataFrame([
    dict(Topic='Specificity', Analysis='Silencing of MYCN in neuroblastoma (4 experiments, 4 studies) and of MYC (3 experiments, 3 studies); expression of MYCN (4) and MYC (8)', Result='MYCN silenced: median S +0.06; MYC silenced: median S -0.34 with no change of MBNL1 or MBNL2; expression shifts toward the fetal form in 1 of 4 and 3 of 8 experiments', Outcome='Not shared by MYC or MYCN'),
    dict(Topic='Mechanism', Analysis='Fusion program v MBNL2 across Ewing sarcoma cell-line samples, centered within study, proliferation held constant (ARCHS4)', Result='Studies in which the fusion was not manipulated (492 samples, 42 studies): partial rho -0.26, none of 1,000 random gene sets; all studies (1,050 samples): -0.24, pre-set threshold -0.30', Outcome='Same direction, below threshold'),
    dict(Topic='Specificity', Analysis='All cassette exons in 1,001 cancer cell lines (CCLE): are the exons that distinguish Ewing sarcoma the MBNL-sensitive ones?', Result='14 of 45 distinguishing exons are MBNL-sensitive (odds ratio 14), 11 of 14 in the MBNL-loss direction; the same direction in neuroblastoma (36 of 42) and neuroendocrine lung tumors (34 of 41)', Outcome='Confirmed, not exclusive to Ewing sarcoma'),
    dict(Topic='Patient tumors', Analysis='Third single-cell dataset of Ewing sarcoma models (GSE319124): MBNL in the 5% of tumor cells with the lowest fusion program', Result='MBNL2 higher in 4 of 5 valid samples (2 patients), above random gene sets (p = 0.003 by sample); three datasets combined by patient (10 patients), p = 0.004', Outcome='Same direction; pre-set rule not met (one of two patients)'),
    dict(Topic='Method', Analysis='Splicing re-measured with STAR and rMATS in three experiments (Ewing sarcoma A673; DSRCT BER and JN-DSRCT-1)', Result='Agreement with the Logan measure r = 0.98, 0.94, 0.91; S with rMATS -1.16, -0.85, -0.95 (Logan: -1.05, -0.67, -0.78)', Outcome='Confirmed'),
])], ignore_index=True)
# --- Table S6: experiments with known loss of MBNL
n = pd.read_csv(D + 'known_mbnl_loss.csv'); r = pickle.load(open(D + 'signature_results.pkl', 'rb'))
m = n.merge(r[['n_ev', 'T', 'S', 'q']], left_on='idx', right_index=True, how='left')
TIPO = {'MBNL spento': 'MBNL1 or MBNL2 knockdown', 'DM contro sani': 'Myotonic dystrophy v unaffected controls',
        'DM contro corretto': 'Patient cells with the expansion v corrected cells', 'correzione': 'Expansion targeted in patient cells v untreated patient cells',
        'Fuchs': 'Fuchs corneal dystrophy with repeat expansion v controls', 'DM contro altro': 'Other disease v congenital myotonic dystrophy',
        'ripetizioni CTG': 'Cells without v with expressed CTG repeats'}
val = m.S.notna(); ok = (m.S * m.atteso > 0)
fig = val & m.classe.isin(['MBNL spento', 'DM contro sani', 'DM contro corretto'])
S6 = pd.DataFrame({'Study (SRA)': m.study, 'Type': m.classe.map(TIPO), 'Treated group': m.trattato, 'Control group': m.controllo,
                   'Expected direction of S': np.where(m.atteso > 0, 'positive (MBNL loss)', 'negative (MBNL restored)'),
                   'Evaluable': np.where(val, 'yes', 'no (fewer than 10 exons measurable)'), 'Exons': m.n_ev, 'Splicing shift S': m.S.round(3),
                   'T statistic': m['T'].round(3), 'q': m.q.map(lambda x: '' if pd.isna(x) else '%.2g' % x),
                   'In the expected direction': np.where(val, np.where(ok, 'yes', 'no'), ''), 'Shown in Figure 1A': np.where(fig, 'yes', 'no')})
assert int(val.sum()) == 21 and int((val & ok).sum()) == 19 and int(fig.sum()) == 14, (val.sum(), (val & ok).sum(), fig.sum())
k_ = S3.Analysis.str.startswith('125 knockdown footprints'); assert k_.sum() == 1
S3.loc[k_, 'Result'] = 'No regulator whose footprint resembles the unexplained component in two independent studies'

# --- the two studies on Ewing sarcoma after 2019 not among the first ten (GSE263504, GSE293629); analyses of how the fusion represses the MBNL genes
TUM = 'Ewing sarcoma (EWSR1::FLI1)'; TIPO = 'fusion silenced (study outside the ten)'
ESP = {('GSE293629', 'RD-ES'): ('SRP576045', 'RD-ES, inducible shRNA, 7 days'), ('GSE293629', 'CHLA-10'): ('SRP576045', 'CHLA-10, inducible shRNA, 7 days'),
       ('GSE263504', 'TC71'): ('SRP500373', 'TC71, siRNA, 48 h'), ('GSE263504', 'EW8'): ('SRP500373', 'EW8, siRNA, 48 h')}
# S1: samples
r1 = []
C = pd.read_csv(D + 'study2025/runs.tsv', sep='\t'); C['linea'] = C.sample_title.str.extract(r'^(CHLA-10|RD-ES|SK-N-MC|MHH|TC-71)')[0]; C['lato'] = np.where(C.sample_title.str.contains('KD|siEF1'), 'treated', 'control')
for x in C[C.linea.isin(['RD-ES', 'CHLA-10'])].sort_values(['linea', 'lato', 'run_accession'], ascending=[False, False, True]).itertuples():
    s, e = ESP[('GSE293629', x.linea)]; r1.append({'Tumor (fusion)': TUM, 'Study (SRA)': s, 'Experiment type': TIPO, 'Experiment': e, 'Group': x.lato, 'Run': x.run_accession, 'Sample title': x.sample_title})
C = pd.read_csv(D + 'study2024/runs.tsv', sep='\t'); C['linea'] = C.sample_title.str.extract(r'^(EW8|TC71)')[0]; C['lato'] = np.where(C.sample_title.str.contains('siEF1'), 'treated', 'control')
for x in C.sort_values(['linea', 'lato', 'run_accession'], ascending=[False, False, True]).itertuples():
    s, e = ESP[('GSE263504', x.linea)]; r1.append({'Tumor (fusion)': TUM, 'Study (SRA)': s, 'Experiment type': TIPO, 'Experiment': e, 'Group': x.lato, 'Run': x.run_accession, 'Sample title': x.sample_title})
n1 = len(S1); S1 = pd.concat([S1, pd.DataFrame(r1)], ignore_index=True)
# S2: experiments (same definitions as the other rows: ratios of the counts per million for MBNL, fusion junction for the transcript)
I = pd.read_csv(D + 'study2024/combined.csv'); r2 = []
for x in I.itertuples():
    s, e = ESP[(x.studio, x.linea)]
    r2.append({'Tumor (fusion)': TUM, 'Study (SRA)': s, 'Experiment type': TIPO, 'Experiment': e, 'Samples (treated v control)': x.n.replace(' contro ', 'v'),
               'Splicing shift S': round(x.S, 3), 'T statistic': round(x.T, 3), 'MBNL1 change (log2)': round(x.MBNL1, 3), 'MBNL2 change (log2)': round(x.MBNL2, 3), 'Fusion transcript change (log2)': round(x.K, 3)})
n2 = len(S2); S2 = pd.concat([S2, pd.DataFrame(r2)], ignore_index=True)
# S3: analyses of 29 November 2026 of how the fusion represses the MBNL genes
M = 'Mechanism of MBNL repression'
RIGA_FUORI = ('Fusion transcript reduced in 4 of 4 experiments; shift in the direction of the adult form in 4 of 4 (S = -0.70, -0.49, -0.30 and -0.04; median -0.40); '
              'MBNL2 increases in 4 of 4 and MBNL1 in 3 of 4 (DESeq2, padj < 0.05); in CHLA-10 MBNL1 does not change and the shift is almost absent',
              'Consistent with the 14 experiments')
NUOVE = [
    dict(Topic='Fusion silencing', Analysis='Two Ewing sarcoma studies outside the ten (GSE263504: TC71 and EW8, siRNA for 48 hours; GSE293629: RD-ES and CHLA-10, inducible shRNA for 7 days); 12 of the 24 runs of GSE293629 are files already deposited in SRP300739 and are not counted again',
         Result=RIGA_FUORI[0], Outcome=RIGA_FUORI[1]),
    dict(Topic=M, Analysis='Type of fusion binding site near MBNL1 and MBNL2 (ChIP-seq in SK-N-MC cells with and without the fusion, GSE61944): GGAA repeat (usually activating) or single ETS site (usually repressing)',
         Result='MBNL1: one strong fusion-dependent peak, on a GGAA repeat; MBNL2: no strong fusion-dependent peak; a single ETS site lies near 23.5% of fusion-repressed genes and 31.6% of unchanged genes', Outcome='Binding sites do not explain the repression'),
    dict(Topic=M, Analysis='LSD1 and the NuRD complex (CHD4, HDAC2, MTA2, RBBP4) at promoters (A673 cells with the fusion on, silenced and re-expressed, GSE144651; SK-N-MC cells, GSE224003)',
         Result='When the fusion is silenced LSD1 rises at fusion-repressed promoters (+0.36 v -0.09 at unchanged promoters); FLI1 with at least two NuRD subunits at 0.8% of fusion-repressed and 0.8% of unchanged promoters; H3K27ac rises at fusion-repressed promoters (+0.57 v -0.03) and at the MBNL2 start (+0.50; -0.46 when the fusion is re-expressed)',
         Outcome='No evidence for LSD1 or NuRD; the activity of the MBNL2 promoter follows the fusion'),
    dict(Topic=M, Analysis='Fusion binding at the MBNL2 start in 18 Ewing sarcoma cell lines (GSE176400) v the increase of MBNL2 when the fusion is silenced',
         Result='Binding above the peak threshold in 1 of 18 cell lines; the positive control (binding at NR0B1 v decrease of NR0B1 across cell lines) is not met (rho +0.20)', Outcome='No strong binding; comparison across cell lines not readable'),
    dict(Topic=M, Analysis='Proteins bound at the MBNL2 start in public ChIP-seq (ReMap 2022) and activated by the fusion',
         Result='4 proteins (PAX7, FEZF1, IKZF2, SOX2); control promoters: median 2, 95th percentile 5; none can be verified with a public knockdown', Outcome='No candidate'),
    dict(Topic=M, Analysis='Knockdown of IKZF2 or PAX7 in public RNA-seq (4 experiments, none in Ewing sarcoma cells); IKZF2 ChIP-seq in EW-1 cells (GSE293630)',
         Result='IKZF2: the knockdown is not validated at the RNA level in 3 of 3 experiments; PAX7 (A549 cells): MBNL2 +0.34; no IKZF2 peak at the start of MBNL2 or MBNL1', Outcome='Not confirmed'),
    dict(Topic=M, Analysis='Transcription factors linked to MBNL1 or MBNL2 in a co-expression network of Ewing sarcoma cell lines (corto; 492 samples of 42 studies in which the fusion was not manipulated)',
         Result='7 factors linked to MBNL2 and 9 to MBNL1, all with positive sign', Outcome='No repressor found'),
    dict(Topic=M, Analysis='Dose series of fusion degradation at 24 hours (GSE291060): transcription factors that decrease at a lower dose than the dose at which MBNL2 increases',
         Result='1 of 35 factors (PAX7); with 200 random increasing genes in place of MBNL2: median 1, 95th percentile 9', Outcome='No candidate'),
    dict(Topic=M, Analysis='Newly made RNA 3 to 5 hours after the start of fusion degradation (SLAM-seq, GSE291133)',
         Result='MBNL2 at the highest dose: 89th percentile of 11,759 genes; rho with dose +0.94; pre-set threshold: 90th percentile', Outcome='Early response; pre-set threshold missed by one point'),
    dict(Topic=M, Analysis='Fusion binding across doses of the degrader (CUT&RUN, GSE291134)',
         Result='The sites near NR0B1 keep at least 49% of their signal at the highest dose; fusion-activated genes have a detaching site as often as unchanged genes (7% v 7%)', Outcome='Not readable in these data'),
]
n3 = len(S3); S3 = pd.concat([S3, pd.DataFrame(NUOVE)], ignore_index=True)

# --- all public experiments (search of 29-30 November 2026); Table S7: all the studies found, with the decision and the reason
EW = 'Ewing sarcoma (EWSR1::FLI1)'
# --- corrections to the rows already present
for T in (S1, S2):
    k = T['Tumor (fusion)'].str.contains('KMT2A::AFF1'); assert k.sum() >= 1
    T.loc[k, 'Experiment type'] = 'fusion created in cells that lack it'; T.loc[k, 'Tumor (fusion)'] = 'Acute lymphoblastic leukemia (KMT2A::AFF1)'
    T.loc[T['Experiment type'] == 'fusion silenced (study outside the ten)', 'Experiment type'] = 'fusion silenced'
    k = (T['Tumor (fusion)'] == EW) & (T['Experiment type'] == 'fusion silenced') & ~T['Study (SRA)'].isin(['SRP500373', 'SRP576045'])
    T.loc[k, 'Experiment type'] = 'fusion silenced (first ten studies, selected in advance)'
assert (S2['Experiment type'] == 'fusion silenced (first ten studies, selected in advance)').sum() == 14
S2['Remarks'] = ''

TR = [('shRNA contro EWS/ERG', 'shRNA against EWS/ERG'), ('contro ERG', 'against ERG'), ('fusione tolta (knockout)', 'fusion knocked out'),
      ('con vettore vuoto contro shRNA di controllo e fusione rimessa', 'with empty vector v control shRNA and fusion re-expressed'),
      ('con vettore vuoto contro shRNA di controllo e EWS/FLI rimessa', 'with empty vector v control shRNA and EWS/FLI re-expressed'),
      ('con vettore vuoto contro shRNA con EWS/FLI rimessa', 'with empty vector v shRNA with EWS/FLI re-expressed'),
      ('con vettore vuoto contro fusione rimessa', 'with empty vector v fusion re-expressed'),
      ('EWS/FLI espressa (714) contro vettore vuoto (197)', 'EWS/FLI expressed (714) v empty vector (197)'),
      ('EWS-FLI1 espressa da plasmide contro siRNA di controllo', 'EWS-FLI1 expressed from a plasmid v control siRNA'),
      ('EWS-FLI1 inducibile contro vettore, passaggio p8', 'inducible EWS-FLI1 v vector, passage p8'),
      ('EWS-FLI1 espressa contro non espressa', 'EWS-FLI1 expressed v not expressed'),
      ('dCas9-KRAB con guide sul promotore della fusione', 'dCas9-KRAB with guides on the fusion promoter'),
      ('serie del farmaco seclidemstat', 'series of the drug seclidemstat'), ('pubblico dal 10/2019, non presente nell archivio fino al 2019', 'public since 10/2019'),
      ("doxiciclina 4 giorni; controllo in un'altra serie", 'doxycycline 4 days; control from another series'),
      ('degradazione della proteina', 'protein degradation'), ('degradazione', 'protein degradation'), ('fusione tolta', 'fusion knocked out'),
      ('shRNA inducibile', 'inducible shRNA'), ('shRNA stabile', 'stable shRNA'), ('RNA totale', 'total RNA'), ('coltura da tumore', 'tumor-derived culture'),
      ('un campione per lato', 'one sample per arm'), ('colpisce anche EWSR1 normale', 'also targets normal EWSR1'), ('colpisce anche FOXO1 normale', 'also targets normal FOXO1'),
      ('ARID1A tolto e rimesso', 'ARID1A removed and restored'), ('lentivirus di controllo', 'control lentivirus'), ('siRNA di controllo', 'control siRNA'),
      ('vettore vuoto', 'empty vector'), ('linea senza fusione', 'cell line without the fusion'), ('TFE3 ridotto', 'TFE3 knockdown'),
      ('sul punto di fusione (due guide)', 'on the fusion junction (two guides)'), ('guida su FOXO1', 'guide on FOXO1'), ('due oligo', 'two oligos'),
      ('esperimento ', 'experiment '), ('doxiciclina', 'doxycycline'), (' giorni', ' days'), (' ore', ' hours'), ('linea ', 'line '),
      (' contro ', ' v '), (' con ', ' with ')]
def tr(s):
    for a, b in TR: s = s.replace(a, b)
    assert not re.search(r'\b(con|contro|di|della|del|dal|giorni|ore|tolta|rimessa|espressa|linea|lato|serie del)\b', s), s
    return s
TIPI = {'verdetto': 'fusion silenced', 'a parte: fusione espressa in cellule che non la hanno': 'fusion expressed', 'a parte: fusione espressa': 'fusion expressed',
        'a parte: un campione per lato': 'fusion silenced, one sample per arm (not counted)',
        'a parte: secondo esperimento della stessa linea e dello stesso studio': 'fusion silenced, second experiment of the same cell line and study (not counted)',
        'a parte: secondo esperimento della stessa linea': 'fusion silenced, second experiment of the same cell line and study (not counted)',
        'a parte: secondo esperimento dello stesso lavoro': 'fusion silenced, second experiment of the same work (not counted)',
        "a parte: controllo in un'altra serie": 'fusion silenced, control from another series (not counted)',
        'a parte: siRNA su EWSR1': 'siRNA on EWSR1, which also targets normal EWSR1 (not counted)',
        'a parte: linea senza fusione': 'cells without fusion (control)', 'a parte: guida su FOXO1': 'guide on FOXO1, which also targets normal FOXO1 (not counted)'}
TUM = {'ASPSCR1::TFE3': 'Alveolar soft part sarcoma (ASPSCR1::TFE3)', 'SS18::SSX': 'Synovial sarcoma (SS18::SSX)', 'PAX3::FOXO1': 'Alveolar rhabdomyosarcoma (PAX3::FOXO1)',
       'RUNX1::RUNX1T1': 'Acute myeloid leukemia (RUNX1::RUNX1T1)', 'PML::RARA': 'Acute promyelocytic leukemia (PML::RARA)',
       'KMT2A::AFF1': 'Acute lymphoblastic leukemia (KMT2A::AFF1)', 'TMPRSS2::ERG': 'Prostate cancer (TMPRSS2::ERG)'}
LATO = {'spento': 'treated', 'acceso': 'control', 'espressa': 'treated', 'controllo': 'control', 'X': 'treated', 'Y': 'control'}
r1 = []; r2 = []
for cart in ('ewing_extension', 'all_experiments/ewing', 'all_experiments/ewing_before2020', 'all_experiments/other_fusions'):
    G = pd.read_csv(D + cart + '/groups.csv'); E = pd.read_csv(D + cart + '/result.csv')
    esc = set(pd.read_csv(D + cart + '/runs_excluded.tsv', sep='\t').run) if _os.path.exists(D + cart + '/runs_excluded.tsv') else set()
    if cart == 'all_experiments/ewing':            # the same experiment is measured in all_experiments/ewing_before2020
        G = G[~G.tipo.str.contains('fino al 2019')]; E = E[~E.tipo.str.contains('fino al 2019')]
    def nomi(x):
        if cart == 'all_experiments/other_fusions': fu, e = x.esperimento.split(' | ', 1); return TUM[fu], tr(e)
        return ('Ewing sarcoma (EWSR1::ERG)' if 'TTC-466' in x.esperimento else EW), tr(x.esperimento)
    for x in G[~G.run.isin(esc)].itertuples():
        t, e = nomi(x); r1.append({'Tumor (fusion)': t, 'Study (SRA)': x.studio, 'Experiment type': TIPI[x.tipo], 'Experiment': e, 'Group': LATO[x.lato], 'Run': x.run, 'Sample title': x.titolo})
    for x in E.itertuples():
        t, e = nomi(x); nota = []
        if pd.isna(x.T): nota.append('fewer than 10 signature exons readable')
        elif TIPI[x.tipo] == 'fusion silenced' and cart != 'all_experiments/other_fusions' and not x.valido: nota.append('fusion transcript not reduced')
        if cart == 'all_experiments/other_fusions' and TIPI[x.tipo] == 'fusion silenced' and str(x.validita).startswith('valido'): nota.append('fusion partner gene reduced by at least 1 log2')
        if x.studio == 'SRP460509' and 'A673' in x.esperimento: nota.append('fusion transcript higher in the samples labelled as silenced; authors\' tables show the knockdown')
        f = lambda v: None if pd.isna(v) else round(float(v), 3)
        r2.append({'Tumor (fusion)': t, 'Study (SRA)': x.studio, 'Experiment type': TIPI[x.tipo], 'Experiment': e, 'Samples (treated v control)': str(x.n).replace(' contro ', 'v'),
                   'Splicing shift S': f(x.S), 'T statistic': f(x.T), 'MBNL1 change (log2)': f(x.MBNL1), 'MBNL2 change (log2)': f(x.MBNL2),
                   'Fusion transcript change (log2)': f(x.K) if cart != 'all_experiments/other_fusions' else None, 'Remarks': '; '.join(nota)})
m1 = len(S1); m2 = len(S2); S1 = pd.concat([S1, pd.DataFrame(r1)], ignore_index=True); S2 = pd.concat([S2, pd.DataFrame(r2)], ignore_index=True)
assert not S1.Run.duplicated(keep=False)[S1['Experiment type'].eq('fusion silenced')].all()
# check of the counts against all_experiments/paper_*.csv
ew = S2[S2['Tumor (fusion)'].str.startswith('Ewing') & S2['Experiment type'].isin(['fusion silenced', 'fusion silenced (first ten studies, selected in advance)']) & S2['Splicing shift S'].notna()]
al = S2[S2['Tumor (fusion)'].isin(list(TUM.values()) + ['Clear cell sarcoma (EWSR1::ATF1)', 'Myxoid liposarcoma (FUS::DDIT3)']) & (S2['Experiment type'] == 'fusion silenced') & S2['Splicing shift S'].notna()]
print('Ewing, fusione spenta, leggibili:', len(ew), '| studi', ew['Study (SRA)'].nunique(), '| altre fusioni:', len(al), '| studi', al['Study (SRA)'].nunique())
assert len(ew) == 47 and ew['Study (SRA)'].nunique() == 37 and len(al) == 43 and al['Study (SRA)'].nunique() == 35, 'i conti non tornano'

# --- S7: all the studies of the search
A = pd.read_csv(D + 'all_experiments/table_studies.tsv', sep='\t', dtype=str).fillna('')
DEC = {'ammesso': 'included', 'ammesso; a parte': 'included', 'a parte': 'measured, reported separately', 'già misurato': 'already in the earlier collections',
       'già contato': 'same samples as an included study', 'serie madre': 'parent series of series already listed', 'altra fusione': 'concerns another fusion',
       'fuori': 'excluded', 'non misurabile': 'eligible, but the sequencing reads are not public', 'fuori dalle date': 'outside the date window of this search'}
STD = {'nessun campione di RNA-seq': 'no RNA-seq sample', 'nessuna manipolazione della fusione nel testo (titolo, disegno, campioni)': 'no manipulation of the fusion in title, design or sample descriptions',
       'il testo non nomina la fusione né una manipolazione in una linea con la fusione': 'the text names neither the fusion nor a manipulation in a cell line with the fusion',
       'data di pubblicazione fuori dalla finestra della fase': 'publication date outside the window of this search', 'descrizione non disponibile': 'description not available'}
CAT = [(r'un (solo )?campione', 'one sample per arm'), (r'cellule singole', 'single-cell data'), (r'microarray', 'microarray, not RNA-seq'), (r"estremo 3|nascente", "3'-end or nascent-RNA library"),
       (r'non pubblic|EGA|not public', 'sequencing reads not public'), (r'topo', 'mouse cells or mouse model'), (r'pazient', 'patient samples, no manipulation'),
       (r'creata', 'the fusion is created, not silenced'), (r'mutant|varianti', 'mutants or variants of the fusion'), (r'circolare', 'circular RNA of the fusion, not the fusion'),
       (r'non dichiarato', 'target of the silencing not stated'), (r'espress', 'fusion or another gene expressed, not silenced'), (r'farmac|compost|molecol', 'drug or compound; the fusion is not removed'),
       (r'non è toccata|non la fusione|nessuno spegnimento|nessuna manipolazione|non è spenta|non c.entra|spent|tolt|ridott|degradat', 'another gene or condition is manipulated, not the fusion'),
       (r'altr[ae] fusion', 'another fusion'), (r'tecnico|struttura|CUT|ChIP|ATAC', 'other assay or technical study')]
def motivo(et, mo):
    if et in ('ammesso', 'ammesso; a parte', 'a parte'): return ''
    if mo in STD: return STD[mo]
    if et == 'già misurato': return 'measured in the fixed set, in the two later studies or in the first extension'
    if et in ('serie madre', 'già contato', 'altra fusione', 'fuori dalle date', 'non misurabile'): return ''
    for p, c in CAT:
        if re.search(p, mo, re.I): return c
    return 'other reason (see the study list in the code repository)'
S7 = pd.DataFrame({'Fusion searched': A.fusione.str.replace(', dal 2020', ', studies since 2020').str.replace(', fino al 2019', ', studies until 2019'),
                   'GEO series or SRA study': A.chiave, 'SRA study': A.studio_sra, 'Public since': A.data, 'Samples': A.campioni, 'Library strategies': A.strategie,
                   'Decision': A.etichetta.map(DEC), 'Reason': [motivo(a, b) for a, b in zip(A.etichetta, A.motivo)], 'Title': A.titolo})
assert S7.Decision.notna().all()
print(S7.Decision.value_counts().to_string()); print(S7[S7.Decision == 'excluded'].Reason.value_counts().to_string())
altri = A[(A.etichetta == 'fuori') & (S7.Reason == 'other reason (see the study list in the code repository)')].motivo
if len(altri): print('MOTIVI NON CLASSIFICATI:'); print(altri.to_string())
X9 = pd.read_csv(D + 'all_experiments/paper_expressed.csv'); L9 = X9[X9.leggibile]; c9 = L9[L9.bersagli_accesi.notna() & (L9.bersagli_accesi != '')]
S3 = pd.concat([S3, pd.DataFrame([dict(Topic='Fusion expression', Analysis='EWSR1::FLI1 expressed in cells that lack it (U2OS, HEK293, mesenchymal stem-like cells): all public experiments',
    Result='%d readable experiments from %d studies: median S %+.2f (range %+.2f to %+.2f); NR0B1 or NKX2-2 induced by at least 1 log2 in %d of the %d experiments with expression data'
           % (len(L9), L9.studio.nunique(), L9.S.median(), L9.S.min(), L9.S.max(), int((c9.bersagli_accesi == 'sì').sum()), len(c9)),
    Outcome='Not informative: in these cells the fusion does not switch on its known targets')])], ignore_index=True)
# test without the MBNL1 exon (without_mbnl1_exon.py)
import json as _json
SE = pd.read_csv(D + 'results/without_exon.csv'); J = _json.load(open(D + 'results/without_exon.json'))
ew = SE[SE.tumore == 'Ewing']; ds = SE[SE.tumore == 'DSRCT']
S3 = pd.concat([S3, pd.DataFrame([dict(Topic='Circularity', Analysis='All analyses repeated without the signature exon that lies in MBNL1 (31 exons instead of 32)',
    Result='Ewing sarcoma: shift toward the adult pattern in %d of %d experiments (%d with 32 exons), median S %+.2f (%+.2f with 32 exons); shift versus MBNL1 increase rho %+.2f (p = %.4f); MBNL1 dose calibration %+.2f per doubling (%+.2f with 32 exons); known MBNL-loss experiments recognized %d of %d'
           % (int((ew.T_senza < 0).sum()), len(ew), int((ew['T'] < 0).sum()), ew.S_senza.median(), ew.S.median(), J['rho_mbnl1_senza'], J['p_mbnl1_senza'],
              J['k_senza'], J['k_con'], J['noti_segno_senza'], J['noti_valutabili_senza']),
    Outcome='No result depends on the MBNL1 exon')])], ignore_index=True)

# --- Table S8: the criteria written before the measurements, with the date and the outcome
sp = importlib.util.spec_from_file_location('c26', D + 'reproduce/c26_criteria.py'); c26 = importlib.util.module_from_spec(sp); sp.loader.exec_module(c26)
V = c26.valori(); E = c26.esiti(V); C = c26.conti(E)

s2 = lambda x: '%+.2f' % x
def pe(x): return ('%.1e' % x) if x < 1e-4 else (('%.3g' % x) if x < .02 else '%.2g' % x)      # enough digits to see on which side of the threshold it is
PARTE = dict(a='A. The measure', b='B. Fusion silenced or expressed', c='C. Specificity', d='D. MBNL genes', e='E. Patient tumors')
REGOLA = 'at least 3 experiments from at least %d studies; toward the adult pattern in at least 70%% of them; median S of -0.25 or less; Stouffer p per study < 0.01'
REGOLA_M = REGOLA[0].upper() + REGOLA[1:]      # capitalize() also put S and Stouffer in lower case
R = {}      # key -> (question, criterion, date, result, where)
v = V['a1']; R['a1'] = ('Does the signature recognize experiments with a known loss of MBNL?',
    'At least 8 measurable experiments from at least 6 studies; expected direction in at least 70%; q < 0.05 in the expected direction in at least 50%', '16 Nov 2026',
    '%d of %d experiments measurable, from %d studies; expected direction in %d (%.0f%%); q < 0.05 in %d (%.0f%%)' % (v['val'], v['tot'], v['studi'], v['segno'], 100 * v['segno'] / v['val'], v['sig'], 100 * v['sig'] / v['val']), 'Results 3.1; Table S6')
v = V['a2']; R['a2'] = ('Do control exons, with signs assigned at random, give significant shifts?', 'Fewer than 1% of the comparisons with q < 0.05, and at most one of the known experiments', '16 Nov 2026',
    '%d of %s comparisons; %d of the known experiments' % (v['sig'], format(v['conf'], ','), v['noti']), 'Results 3.1')
v = V['a3']; R['a3'] = ('Do the two halves of the signature agree with each other?', 'In the significant comparisons: same direction in at least 90%, and Spearman rho between the two halves of at least 0.5', '16 Nov 2026',
    '%s comparisons: same direction in %.0f%%; rho = %.2f' % (format(v['conf'], ','), v['segno'], v['rho']), 'This table')
v = V['a4']; R['a4'] = ('Does the measurement from the Logan assemblies agree with the junction counts of Snaptron?', 'Pearson r of at least 0.8 on the same samples', '16 Nov 2026',
    '%d exon-sample pairs: r = %.3f' % (v['coppie'], v['r']), 'Methods')
v = V['a5']; R['a5'] = ('Does a standard pipeline (STAR and rMATS) give the same measure?',
    'In each of three experiments: Pearson r with our measure of at least 0.90; same direction in at least 90% of the exons; shift toward the adult pattern (S of -0.25 or less, p < 0.05)', '29 Nov 2026',
    'r = %s; same direction in %s exons; S = %s' % (', '.join('%.2f' % x for x in v['r']), ', '.join('%d of %d' % x for x in v['segno']), ', '.join(s2(x) for x in v['S'])), 'Methods; Table S3')
v = V['a6']; R['a6'] = ('Does the signature follow the dose of MBNL1?', 'In cells with MBNL1 induced at six doses: Spearman rho between dose and signature score of -0.70 or less, and between dose and MBNL1 of +0.70 or more', '21 Nov 2026',
    'rho = %s and %s (%s with the splicing tables of the original authors)' % (s2(v['rho']), s2(v['rho_mbnl1']), s2(v['rho_rmats'])), 'Results 3.1; Note S1')
v = V['a7']; R['a7'] = ('Are the signature exons more sensitive to MBNL1 than the other exons?',
    'Median percentile of the change among all cassette exons: at least 85 for the signature exons, at least 75 for a second set of MBNL-sensitive exons, between 25 and 75 for exons that do not respond to MBNL', '21 Nov 2026',
    'Percentiles %.0f, %.0f and %.0f (among %s exons)' % (v['perc'][0], v['perc'][1], v['perc'][2], format(v['esoni'], ',')), 'Results 3.1')
v = V['a8']; R['a8'] = ('Do the results depend on the signature exon that lies in MBNL1?', 'Every criterion that relates the signature to MBNL must still be met with the other 31 exons', '30 Nov 2026',
    'Ewing sarcoma: %d of %d experiments toward the adult pattern (median S %s); DSRCT: %d of 8 (median S %s) and %d of 6; shift v MBNL1 increase rho = %s; calibration slope changed by %.1f%%; %d of %d known experiments recognized'
    % (v['ew_neg'], v['ew_n'], s2(v['ew_S']), v['ds_neg'], s2(v['ds_S']), v['acc'], s2(v['rho']), v['var'], v['noti'], v['noti_val']), 'Methods; Results 3.5; Table S3')
v = V['b1']; R['b1'] = ('Prediction 1, Ewing sarcoma, first ten studies after 2019: does silencing the fusion move the signature toward the adult pattern?', REGOLA_M % 3, '16 Nov 2026',
    '%d of %d experiments, from %d studies; median S %s; p = %s' % (v['neg'], v['n'], v['studi'], s2(v['S']), pe(v['p'])), 'Results 3.2; Table S4')
v = V['b2']; R['b2'] = ('Does it hold in the studies after 2019 that were not among the first ten?',
    'At least 6 valid experiments from at least 4 studies; toward the adult pattern in at least 80%; median S of -0.25 or less; p per study < 0.01', '29 Nov 2026',
    '%d valid experiments of %d, from %d studies: %d of %d toward the adult pattern; median S %s; p = %s' % (v['val'], v['tot'], v['studi'], v['neg'], v['su'], s2(v['S']), pe(v['p'])), 'Results 3.2; Table S2')
v = V['b3']['validi']; u = V['b3']['tutti']; R['b3'] = ('Does it hold on all the public experiments? (criterion written before the systematic search, when more than half of these experiments had already been measured)',
    'On the valid experiments (fusion transcript reduced, or known targets reduced when the protein is degraded): toward the adult pattern in at least 80%; median S of -0.25 or less; p per study < 0.01', '29 Nov 2026',
    '%d of %d valid experiments, from %d studies; median S %s; p = %s. All the %d readable experiments: %d, median S %s' % (v['neg'], v['n'], v['studi'], s2(v['S']), pe(v['p']), u['n'], u['neg'], s2(u['S'])), 'Results 3.2; Tables S2 and S7')
v = V['b4']; R['b4'] = ('Prediction 1, DSRCT: does silencing EWSR1::WT1 move the signature toward the adult pattern?', REGOLA_M % 3, '18 Nov 2026',
    '%d of %d experiments, from %d studies; median S %s; p = %s' % (v['neg'], v['n'], v['studi'], s2(v['S']), pe(v['p'])), 'Results 3.2; Table S5')
v = V['b5']; R['b5'] = ('Prediction 2, DSRCT: does expressing EWSR1::WT1 in normal mesothelial cells move the signature toward the fetal pattern?', 'Toward the fetal pattern in at least 4 of 6 experiments, and p per study < 0.05', '18 Nov 2026',
    '%d of %d experiments; p = %s' % (v['pos'], v['n'], pe(v['p'])), 'Results 3.2; Table S5')
v = V['b6']; R['b6'] = ('Prediction 2, Ewing sarcoma: does expressing EWSR1::FLI1 in cells that lack it move the signature toward the fetal pattern?', 'None fixed in advance', '-',
    '%d readable experiments from %d studies: median S %s; the known targets of the fusion are induced in %d of the %d experiments with expression data' % (v['leggibili'], v['studi'], s2(v['S']), v['accesi'], v['con_espr']),
    'Results 3.2; Table S3. Not informative: in these cells the fusion does not act on its known targets')
v = V['b7']; R['b7'] = ('Is the fusion transcript really reduced, and does the shift grow with the reduction? (first 14 experiments)',
    'Transcript reduced in at least 10 of the 14 experiments; Spearman rho between reduction and shift of +0.46 or more, or between reduction and change of MBNL2 of -0.46 or less', '22 Nov 2026',
    'Reduced in %d of %d; rho with the shift = %s (one-sided p = %s); rho with MBNL2 = %s' % (v['kneg'], v['n'], s2(v['rho']), pe(v['p']), s2(v['rho_mbnl2'])), 'Results 3.2')
v = V['b8']; R['b8'] = ('The same on all the experiments that use siRNA or shRNA', 'rho of +0.25 or more, with one-sided p of 0.05 or less', '30 Nov 2026',
    '%d experiments, transcript reduced in %d; rho = %s (p = %s)' % (v['n'], v['kneg'], s2(v['rho']), pe(v['p'])), 'Results 3.2')
v = V['b9']; R['b9'] = ('In DSRCT, does the shift grow with the reduction of the fusion transcript?', 'Transcript reduced in at least 6 of the 8 experiments; Spearman rho between reduction and shift of +0.64 or more, or between reduction and change of MBNL1 of -0.64 or less', '22 Nov 2026',
    'Transcript reduced in %d of %d experiments, but rho with the shift = %s and rho with MBNL1 = %s' % (v['kneg'], v['n'], s2(v['rho']), s2(v['rho_mbnl1'])), 'Results 3.2 (reduction in 8 of 8); the dose relation is reported in this table')
v = V['b10']; R['b10'] = ('Do A673 cells that lost the expression of the fusion spontaneously show the adult pattern?', 'S of -0.25 or less with one-sided p < 0.05, and negative S in both clones', '24 Nov 2026',
    'S = %s (p = %s); in the two clones %s and %s' % (s2(v['S']), pe(v['p']), s2(v['cloni'][0]), s2(v['cloni'][1])), 'Results 3.2')
v = V['b11']; R['b11'] = ('Control of the procedure: a second candidate of the same screen (knockdown of METTL14). Does it repeat in studies after 2019?',
    'Combined p < 0.01 and at least 70% of the experiments in the direction seen in the screen', '16 Nov 2026',
    '%d experiments from %d studies: %d in that direction; median S %s; combined p = %s' % (v['n'], v['studi'], v['neg'], s2(v['S']), pe(v['p'])), 'This table. The candidate was discarded. A weaker rule written on the same day (at least one experiment with one-sided p < 0.05 and none in the opposite direction) was met; with %d experiments this happens by chance in about %d%% of the cases, so the stricter rule decided' % (v['n'], round(100 * (.95 ** v['n'] - .90 ** v['n']))))
v = V['c1']; R['c1'] = ('Do the other nine fusion oncogenes give the same shift when they are silenced?', 'For each fusion: ' + REGOLA % 2, '18 Nov 2026',
    '%d experiments from %d studies: the criterion is met by none of the %d fusions. PAX3::FOXO1: %d of %d experiments from %d studies toward the adult pattern (p = %s), but median S %s'
    % (v['esperimenti'], v['studi'], v['fusioni'], v['pax_neg'], v['pax_n'], v['pax_studi'], '%.0e' % v['pax_p'], s2(v['pax_S'])), 'Results 3.3; Table S2. The large shift is specific to the EWSR1 fusions')
v = V['c2']; R['c2'] = ('Does MYCN, an oncogene that controls splicing factors in neuroblastoma, hold the same splicing state?', REGOLA_M % 2, '29 Nov 2026',
    '%d experiments from 4 studies: %d toward the adult pattern; median S %s' % (v['n'], v['neg'], s2(v['S'])), 'Results 3.3; Table S3')
v = V['c3']; R['c3'] = ('Does MYC?', REGOLA_M % 2, '29 Nov 2026',
    '%d experiments from %d studies: %d toward the adult pattern; median S %s; p = %s' % (v['n'], v['studi'], v['neg'], s2(v['S']), pe(v['p'])), 'Results 3.3; Table S3')
v = V['c4']; R['c4'] = ('Does retinoic acid, which degrades PML::RARA, shift the signature in promyelocytic leukemia cells?', REGOLA_M % 3, '27 Nov 2026',
    '%d experiments from %d studies: %d toward the adult pattern; median S %s; p = %s' % (v['n'], v['studi'], v['neg'], s2(v['S']), pe(v['p'])), 'Note S3. A similar shift is seen in cells without the fusion')
v = V['d1']; R['d1'] = ('Do the MBNL genes increase when the fusion is silenced? (DESeq2)',
    'Written as an expected value, not as a pass threshold: MBNL2 increased with adjusted p < 0.05 in at least 10 of the 14 experiments of Ewing sarcoma and in at least 6 of the 8 of DSRCT', '26 Nov 2026',
    'MBNL2: %d of %d and %d of %d. MBNL1: %d of %d and %d of %d' % (v['ew'][2], v['ew'][0], v['ds'][2], v['ds'][0], v['ew1'][2], v['ew1'][0], v['ds1'][2], v['ds1'][0]), 'Results 3.4')
v = V['d2']; R['d2'] = ('Is MBNL among the master regulators of the response to the fusion? (corto; networks built on patient tumors)',
    'MBNL1 or MBNL2 with a positive combined score, adjusted p < 0.05 and within the top 5% of the splicing regulators in Ewing sarcoma; the same in DSRCT', '26 Nov 2026',
    'MBNL1: rank %d of %d regulators in Ewing sarcoma and %d of %d in DSRCT. MBNL2: rank %d and %d' % (v['ew'][2], v['ew'][3], v['ds'][2], v['ds'][3], v['ew2'], v['ds2']), 'Results 3.4')
v = V['d3']; R['d3'] = ('Does the shift follow the increase of MBNL1? (first 14 experiments, gene counts from another source)',
    'At least 10 experiments from at least 7 studies; negative Spearman rho with one-sided p < 0.05', '18 Nov 2026', '%d experiments from %d studies: rho = %s (p = %s)' % (v['n'], v['studi'], s2(v['rho']), pe(v['p'])), 'Results 3.4')
v = V['d4']; R['d4'] = ('Does MBNL2 respond within 24 hours of the degradation of the fusion protein?', 'Increase of at least 0.3 log2 at 24 hours in both clones', '17 Nov 2026',
    '%s and %s log2' % (s2(v['a']), s2(v['b'])), 'Results 3.4')
v = V['d5']; R['d5'] = ('Does the production of MBNL2 RNA increase 3 to 5 hours after the start of the degradation? (SLAM-seq)',
    'Increase of at least 0.5 log2 at the highest dose; within the top 10% of the genes; Spearman rho with the dose of at least 0.8', '29 Nov 2026',
    '%s log2; percentile %d; rho = %.2f' % (s2(v['var']), v['perc'], v['rho']), 'Results 3.4; Table S3. Missed by one percentile point')
v = V['d6']; R['d6'] = ('Is the calibration applied inside the range in which it was measured?', 'The increase of MBNL1 in the two tumors must fall inside the range in which consecutive slopes of the dose curve agree within a factor of two', '21 Nov 2026',
    'Ewing sarcoma %s and DSRCT %s log2; usable range from %s to %s' % (s2(v['ew']), s2(v['ds']), s2(v['da']), s2(v['a'])), 'Note S1')
v = V['d7']; R['d7'] = ('Does the fraction of the shift explained by MBNL1 depend on the choice of the exons?', 'With a second set of 55 exons the fraction stays within 0.20 of the one from the signature, in both tumors', '21 Nov 2026',
    'Ewing sarcoma %.2f v %.2f; DSRCT %.2f v %.2f' % (v['ew'][0], v['ew'][1], v['ds'][0], v['ds'][1]), 'Note S1')
v = V['e1']; R['e1'] = ('In DSRCT tumors of patients, does splicing follow MBNL1?', 'Spearman rho of -0.30 or less with permutation p < 0.01 across tumors, and of -0.30 or less with p < 0.05 with one value per patient', '18 Nov 2026',
    '%d tumors: rho = %s (p = %s); %d patients: rho = %s' % (v['tumori'], s2(v['rho']), pe(v['p']), v['pazienti'], s2(v['rho_paz'])), 'Results 3.5')
v = V['e2']; R['e2'] = ('In biopsies of patients with Ewing sarcoma, does splicing follow MBNL1?', 'rho of -0.45 or less with permutation p < 0.05, and MBNL1 within the 5% most extreme genes', '21 Nov 2026',
    '%d biopsies of %d patients: rho = %s (p = %s); MBNL1 is gene %d of %s (%.1f%%)' % (v['unita'], v['malati'], s2(v['rho']), pe(v['p']), v['pos'], format(v['geni'], ','), v['quota']), 'Results 3.5')
v = V['e3']; R['e3'] = ('In rhabdomyosarcomas of patients, does splicing follow MBNL1?', 'MBNL1 within the 2% most extreme genes across tumors, and negative correlation within the same patient', '29 Nov 2026',
    'MBNL1 is gene %d of %s (%.2f%%); within the same patient rho = %s' % (v['pos'], format(v['geni'], ','), v['quota'], s2(v['rho_dentro'])), 'Results 3.5')
v = V['e4']; R['e4'] = ('Among all genes, is MBNL1 the one most associated with the signature? Pediatric sarcomas grown in mice',
    'MBNL1 within the 2% most extreme genes with the tumor type held fixed, and within the rhabdomyosarcomas alone', '19 Nov 2026',
    'Gene %d of %s with the tumor type held fixed; gene %d within the rhabdomyosarcomas' % (v['a'][1], format(v['a'][2], ','), v['b'][1]), 'Results 3.5')
v = V['e5']; R['e5'] = ('The same in adult sarcomas (TCGA)', 'Within the 2% with the sarcoma type held fixed, and within the leiomyosarcomas or within the other types', '19 Nov 2026',
    'Gene %d of %s with the sarcoma type held fixed; %.2f%% within the leiomyosarcomas; %.2f%% within the other types' % (v['a'][1], format(v['a'][2], ','), v['b'][3], v['c'][3]),
    'Results 3.5 (the text gives the simple correlation on the gene set of the figure: gene %d of %s)' % (v['figura'][0], format(v['figura'][1], ',')))
v = V['e6']; R['e6'] = ('The same in cancer cell lines', 'Within the 2% with the tissue of origin held fixed', '19 Nov 2026', 'Gene %d of %s' % (v[1], format(v[2], ',')), 'Results 3.5')
v = V['e7']; R['e7'] = ('In DSRCT tumors, is the association stronger for MBNL1 than for genes with the same expression and the same association with normal cells?', 'MBNL1 within the 2% of the comparable genes', '19 Nov 2026',
    '%.1f%% of the %d comparable genes; %.1f%% with the sample composition held fixed' % (v['semplice'][1], v['semplice'][0], v['fermi'][1]), 'Results 3.5')
v = V['e8']; R['e8'] = ('Is MBNL1 the gene most associated with the signature in all tumor types? (TCGA)',
    'MBNL1 within the 0.1% most extreme genes with the tumor type held fixed, and within the 2% inside at least half of the tumor types', '19 Nov 2026',
    '%s tumors: MBNL1 is gene %d of %s (%.2f%%); within the 2%% in %d of %d tumor types' % (format(v['tumori'], ','), v['pos'], format(v['geni'], ','), v['quota'], v['tipi'], v['tipi_tot']),
    'This table. The association is general in sarcomas and cell lines, not in every tumor type')
v = V['e9']; R['e9'] = ('Does the association remain with a standard estimate of stromal and immune cells? (ESTIMATE)', 'Partial rho of -0.40 or less in DSRCT (across tumors and per patient) and in adult sarcomas', '29 Nov 2026',
    'DSRCT %s (per patient %s); adult sarcomas %s' % (s2(v['dsrct']), s2(v['dsrct_paz']), s2(v['sarc'])), 'Results 3.5')
R['e10'] = ('Is the fetal state more marked in Ewing sarcoma than in the other pediatric sarcomas?', 'Signature score higher in Ewing sarcoma: AUROC of at least 0.75 with p < 0.05', '17 Nov 2026',
    'AUROC %.2f' % V['e10'], 'Discussion, fourth limitation: the fetal state is not exclusive to these tumors')
v = V['e11']; R['e11'] = ('In DSRCT tumors, is MBNL1 lower where the fusion is more active? First cohort',
    'Partial rho of -0.30 or less with p < 0.01 (per patient with p < 0.05), with normal cells and proliferation held fixed; below the 2.5th percentile of 2,000 random gene sets; at least 0.20 lower than in the other sarcomas', '19 Nov 2026',
    'rho = %s (p = %s); per patient %s (p = %s); %d of 2,000 random sets as extreme; difference from the other sarcomas %s' % (s2(v['rho']), pe(v['p']), s2(v['rho_paz']), pe(v['p_paz']), round(2000 * v['quota_caso']), s2(v['diff'])), 'Note S2')
v = V['e11b']; R['e11b'] = ('The same with stromal and immune cells estimated by ESTIMATE', 'Partial rho of -0.30 or less with p < 0.01, and per patient with p < 0.05', '29 Nov 2026',
    'rho = %s (p = %s); per patient %s (p = %s)' % (s2(v['rho']), pe(v['p']), s2(v['rho_paz']), pe(v['p_paz'])), 'Table S3')
v = V['e12']; R['e12'] = ('The same in a second cohort of DSRCT tumors', 'Partial rho of -0.30 or less with p < 0.05', '19 Nov 2026', 'rho = %s (p = %s)' % (s2(v['rho']), pe(v['p'])), 'Note S2')
v = V['e13']; R['e13'] = ('The same in 16 further DSRCT tumors of two collections', 'Negative combined rho with one-sided p < 0.05', '19 Nov 2026', 'rho = %s (p = %s)' % (s2(v['rho']), pe(v['p'])), 'Note S2')
v = V['e14']; R['e14'] = ('In Ewing sarcoma tumors, is MBNL lower where the fusion is more active? (seven cohorts)', 'Negative combined partial rho with p < 0.025, negative in at least 5 of the 7 cohorts', '19 Nov 2026',
    '%d tumors: MBNL1 %s (negative in %d of %d cohorts); MBNL2 %s (negative in %d of %d)' % (v['tumori'], s2(v['mbnl1'][0]), v['mbnl1'][1], v['mbnl1'][2], s2(v['mbnl2'][0]), v['mbnl2'][1], v['mbnl2'][2]), 'Discussion, third limitation; Table S3')
v = V['e15']; R['e15'] = ('Cell by cell inside DSRCT tumors: do the cells with the most active fusion have less MBNL1?',
    'At least 6 patients; MBNL1 lower with p < 0.05; median percentile among comparable genes of 20 or less', '19 Nov 2026',
    'Lower in %d of %d patients (p = %s); median percentile %d' % (v['neg'], v['paz'], pe(v['p']), v['perc']), 'Note S2')
v = V['e16']; R['e16'] = ('Cell by cell inside Ewing sarcoma tumors', 'As above', '19 Nov 2026', 'Lower in %d of %d patients; median percentile %d' % (v['neg'], v['paz'], v['perc']), 'Note S2; Table S3')
v = V['e17']; R['e17'] = ('Tumor cells in which the fusion is almost off: do they have more MBNL? First dataset (tumors grown in mice)',
    'Higher in every valid tumor and in at least 75% of the samples; p < 0.025 against random gene sets', '19 Nov 2026',
    '%d samples of %d tumors: MBNL1 higher in %d of %d (p = %s); MBNL2 higher in %d of %d (p = %s)' % (v['validi'][0], v['validi'][1], v['mbnl1'][0], v['mbnl1'][1], pe(v['mbnl1'][3]), v['mbnl2'][0], v['mbnl2'][1], pe(v['mbnl2'][3])), 'Note S2')
R['e18'] = ('The same in the further single-cell datasets, each taken alone', 'Same criterion in each dataset', '19 to 29 Nov 2026', 'Not met or not evaluable in each of the further datasets', 'Note S2 (evidence combined per patient); Table S3')
v = V['e19']; R['e19'] = ('In Ewing sarcoma, is low MBNL2 associated with worse survival? Three cohorts', 'One-sided permutation p < 0.025, and same direction in at least 2 of the 3 cohorts', '18 Nov 2026',
    'Hazard x%.2f for each standard deviation less (p = %s); same direction in %d of %d cohorts' % (v['rischio'], pe(v['p']), v['verso'], v['raccolte']), 'Note S4')
v = V['e20']; R['e20'] = ('The same in a fourth cohort, not used before', 'One-sided p < 0.05', '18 Nov 2026', '%d patients, %d deaths: hazard x%.2f (p = %s)' % (v['n'], v['eventi'], v['rischio'], pe(v['p'])), 'Note S4; Discussion, fifth limitation')
v = V['e21']; R['e21'] = ('Is low MBNL1 associated with worse survival? Three cohorts', 'As for MBNL2', '18 Nov 2026', 'Hazard x%.2f (p = %s)' % (v['rischio'], pe(v['p'])), 'Note S4')

assert set(R) == set(E), (set(R) ^ set(E))
ESITO = {True: 'Met', False: 'Not met', 'parte': 'Met in part', 'descr': 'No criterion (descriptive)'}
S8 = pd.DataFrame([dict(zip(('No.', 'Part', 'Question', 'Criterion written before the measurement', 'Written on', 'Result', 'Outcome', 'Reported in'),
                            (k.upper()[0] + k[1:], PARTE[k[0]], R[k][0], R[k][1], R[k][2], R[k][3], ESITO[E[k]], R[k][4]))) for k in E])
assert (S8.Outcome == 'Met').sum() == C['rispettati'] and (S8.Outcome == 'Not met').sum() == C['non_rispettati']
o = D + 'paper/supplementary_tables.xlsx'
with pd.ExcelWriter(o) as w:
    for nome, t in (('Table S1', S1), ('Table S2', S2), ('Table S3', S3), ('Table S6', S6), ('Table S7', S7), ('Table S8', S8)):
        t.to_excel(w, sheet_name=nome, index=False); ws = w.sheets[nome]
        for i, c in enumerate(t.columns): ws.column_dimensions[chr(65 + i)].width = min(70, max(14, int(t[c].astype(str).str.len().quantile(.9)) + 2))
print('scritto', o[len(D):], '| S1', len(S1), '| S2', len(S2), '| S3', len(S3), '| S6', len(S6), '| S7', len(S7), '| S8', len(S8), '|', C)
S8.to_csv(D + 'paper/supplementary_table_s8.tsv', sep='\t', index=False)
for _, r in S8.iterrows(): print(r['No.'], '|', r['Outcome'], '|', r['Result'])
