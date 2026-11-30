# Block 25 (version 11): the search for all public experiments (29-30/11/2026).
# (a) Ewing sarcoma, fusion silenced: all experiments from 2020 and up to 2019; (b) EWSR1::FLI1 expressed in cells that do not have it;
# (c) the other nine fusions; (d) MBNL and dose on the complete set; (e) the counts of the search (studies found, read, admitted).
# The commands re-read the per-run measurements (all_experiments/*/results, ewing_extension/results, already in the archive) and the study descriptions (all_experiments/*_universe.tsv).
# MEASUREMENTS (only with --from-scratch): reads from Logan and, for runs not in Logan, from the public NCBI copy (sra-tools).
import os, re, json, numpy as np, pandas as pd
from scipy import stats
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: all the public experiments with the fusion silenced or expressed (search of 29-30 November 2026)'
DATI = ('Logan (unitigs) and public NCBI copy of the reads: runs of ewing_extension/groups.csv, all_experiments/ewing/groups.csv, '
        'all_experiments/ewing_before2020/groups.csv, all_experiments/other_fusions/groups.csv; the six runs of study SRP665172, measured from the ENA read '
        'files (ewing_extension/ena6/results; with --from-scratch reads_count_targets.py makes them again; read files in group c25); descriptions of the studies from '
        'GEO and SRA (all_experiments/*_universe.tsv); ARCHS4 v2.6 and tables of the authors for the expression')
MISURE = ['python logan_measure_runs.py 4 ewing_extension', 'python all_experiments_measure.py all_experiments/ewing 4', 'python all_experiments_measure.py all_experiments/ewing_before2020 4', 'python all_experiments_measure.py all_experiments/other_fusions 4', 'python reads_count_targets.py ewing_extension/ena6/targets.json ewing_extension/ena6/list.tsv 4']      # stored measurements made again from the raw files (only with --from-scratch); a measurement read by several blocks is made once per run
COMANDI = ['python ewing_extension_evaluate.py > ewing_extension/result.log', 'python all_experiments_evaluate.py all_experiments/ewing > all_experiments/ewing/result.log', 'python all_experiments_evaluate.py all_experiments/ewing_before2020 > all_experiments/ewing_before2020/result.log',
           'python all_experiments_evaluate.py all_experiments/other_fusions > all_experiments/other_fusions/result.log', 'python all_experiments_other_fusions.py > all_experiments/other_fusions/combined.log',
           'python all_experiments_study_table.py > all_experiments/table.log', 'python all_experiments_tables.py > all_experiments/paper.log']
def numeri():
    N = {}
    E = pd.read_csv(BASE + 'all_experiments/paper_ewing.csv'); d20 = E[E.periodo == 'dal 2020']; d19 = E[E.periodo == 'fino al 2019']
    def neg(t): return int((t['T'] < 0).sum())
    # (a) fusion silenced, Ewing sarcoma
    N['Ewing dal 2020: esperimenti'] = (len(d20), 37, 0); N['Ewing dal 2020: studi'] = (d20.studio.nunique(), 28, 0); N['Ewing dal 2020: linee'] = (d20.linea.nunique(), 12, 0)
    N['Ewing dal 2020: verso il pattern adulto'] = (neg(d20), 36, 0); N['Ewing dal 2020: S mediano'] = (d20.S.median(), -0.43, 2); N['Ewing dal 2020: percento dello spostamento da perdita di MBNL'] = (-100 * d20.S.median(), 43, 0)
    ecc = d20[d20['T'] >= 0]; N['Ewing dal 2020: eccezioni'] = (len(ecc), 1, 0); N['Ewing dal 2020: l\'eccezione ha il trascritto di fusione non ridotto'] = (int((ecc.K >= 0).all()), 1, 0)
    N['Ewing fino al 2019: esperimenti'] = (len(d19), 10, 0); N['Ewing fino al 2019: studi'] = (d19.studio.nunique(), 9, 0); N['Ewing fino al 2019: verso il pattern adulto'] = (neg(d19), 9, 0)
    N['Ewing fino al 2019: S mediano'] = (d19.S.median(), -0.59, 2)
    N['Ewing tutti: esperimenti'] = (len(E), 47, 0); N['Ewing tutti: studi'] = (E.studio.nunique(), 37, 0); N['Ewing tutti: verso il pattern adulto'] = (neg(E), 45, 0); N['Ewing tutti: S mediano'] = (E.S.median(), -0.50, 2)
    a = E[E.linea == 'A673']; o = E[E.linea != 'A673']
    N['Ewing tutti: esperimenti in A673'] = (len(a), 24, 0); N['Ewing tutti: altre linee'] = (o.linea.nunique(), 11, 0); N['Ewing altre linee: esperimenti'] = (len(o), 23, 0)
    N['Ewing altre linee: verso il pattern adulto'] = (neg(o), 22, 0); N['Ewing altre linee: S mediano'] = (o.S.median(), -0.35, 2)
    p = E[E.gruppo == 'i 14 fissati prima']
    N['primi dieci studi: esperimenti'] = (len(p), 14, 0); N['primi dieci studi: studi'] = (p.studio.nunique(), 10, 0); N['primi dieci studi: linee'] = (p.linea.nunique(), 6, 0)
    N['primi dieci studi: verso il pattern adulto'] = (neg(p), 14, 0); N['primi dieci studi: S mediano'] = (p.S.median(), -0.84, 2)
    # (d) dose: experiments with siRNA or shRNA
    rna = E[~E.esperimento.str.contains('degradazione|CRISPR|dCas9|knockout|fusione tolta', case=False)]; r = stats.spearmanr(rna.K, rna.S)
    N['dose: esperimenti con siRNA o shRNA'] = (len(rna), 41, 0); N['dose: trascritto di fusione ridotto'] = (int((rna.K < 0).sum()), 38, 0)
    N['dose: rho fra riduzione e spostamento'] = (r[0], 0.31, 2); N['dose: p a una coda'] = (r[1] / 2, 0.026, 3)
    # (d) MBNL on the complete set
    m = E[E.MBNL2.notna()]; r = stats.spearmanr(m.S, m.MBNL1)
    N['MBNL: esperimenti con l\'espressione'] = (len(m), 44, 0); N['MBNL2 aumenta in'] = (int((m.MBNL2 > 0).sum()), 42, 0); N['MBNL2: mediana log2'] = (m.MBNL2.median(), 1.32, 2)
    N['MBNL1 aumenta in'] = (int((m.MBNL1 > 0).sum()), 34, 0); N['MBNL1: mediana log2'] = (m.MBNL1.median(), 0.40, 2)
    N['S contro variazione di MBNL1: rho'] = (r[0], -0.50, 2); N['S contro variazione di MBNL1: p'] = (r[1], 0.0005, 4)
    k = json.load(open(BASE + 'results/calibration_k.json'))['k']; N['quota spiegata da MBNL1, 44 esperimenti (percento)'] = (100 * (k * m.MBNL1 / m.S).median(), 28, 0)
    # (b) fusion expressed
    X = pd.read_csv(BASE + 'all_experiments/paper_expressed.csv'); L = X[X.leggibile]; c = L[L.bersagli_accesi.notna() & (L.bersagli_accesi != '')]
    N['EWSR1::FLI1 espressa: esperimenti leggibili'] = (len(L), 9, 0); N['EWSR1::FLI1 espressa: studi'] = (L.studio.nunique(), 7, 0); N['EWSR1::FLI1 espressa: S mediano'] = (L.S.median(), 0.01, 2)
    N['EWSR1::FLI1 espressa: con espressione'] = (len(c), 6, 0); N['EWSR1::FLI1 espressa: bersagli noti accesi'] = (int((c.bersagli_accesi == 'sì').sum()), 1, 0)
    # (c) other nine fusions
    A = pd.read_csv(BASE + 'all_experiments/paper_other.csv'); P = pd.read_csv(BASE + 'all_experiments/other_fusions/per_fusion.csv').set_index('fusione')
    N['altre fusioni: esperimenti'] = (len(A), 43, 0); N['altre fusioni: studi'] = (A.studio.nunique(), 35, 0); N['altre fusioni: fusioni'] = (A.fusione.nunique(), 9, 0)
    for fu, n, neg_, med in (('PAX3::FOXO1', 9, 9, -0.21), ('SS18::SSX', 6, 4, -0.27), ('ASPSCR1::TFE3', 6, 5, -0.09), ('FUS::DDIT3', 4, 2, -0.04), ('RUNX1::RUNX1T1', 9, 5, -0.13), ('TMPRSS2::ERG', 4, 1, 0.07)):
        N[fu + ': esperimenti'] = (int(P.loc[fu, 'esperimenti']), n, 0); N[fu + ': verso il pattern adulto'] = (int(P.loc[fu, 'T_negativi']), neg_, 0); N[fu + ': S mediano'] = (P.loc[fu, 'S_mediano'], med, 2)
    N['PAX3::FOXO1 rispetto all\'Ewing: meno della metà'] = (int(P.loc['PAX3::FOXO1', 'S_mediano'] / d20.S.median() < 0.5), 1, 0)
    # alveolar rhabdomyosarcoma (PAX3::FOXO1), stated as a result in the third paragraph of the results
    px = A[A.fusione == 'PAX3::FOXO1']; N['PAX3::FOXO1: studi'] = (px.studio.nunique(), 8, 0)
    li = px.esperimento.str.extract(r'^(R[Hh]\d+)')[0].str.upper(); N['PAX3::FOXO1: linee cellulari'] = (li.nunique(), 3, 0)
    N['PAX3::FOXO1: p di Stouffer per studio (unita\' di 1e-8)'] = (stats.norm.sf(-P.loc['PAX3::FOXO1', 'z_per_studio']) * 1e8, 5, 0)
    N['PAX3::FOXO1 rispetto all\'Ewing: circa la metà (rapporto)'] = (P.loc['PAX3::FOXO1', 'S_mediano'] / d20.S.median(), 0.5, 1)
    fz = pd.read_csv(BASE + 'other_fusions/result.csv'); s = fz[fz.tipo == 'senza_fusione'].S.sort_values().values
    N['PAX3::FOXO1: linee senza fusione, S (1)'] = (s[0], -0.06, 2); N['PAX3::FOXO1: linee senza fusione, S (2)'] = (s[1], -0.01, 2)
    N['PAX3::FOXO1 espressa in fibroblasti: S'] = (fz[fz.confronto == 'HFF + PAX3-FOXO1'].S.iloc[0], 0.25, 2)
    ex = pd.read_csv(BASE + 'all_experiments/other_fusions/expression.csv'); ex = ex[ex.esperimento.str.startswith('PAX3::FOXO1') & (ex.tipo == 'verdetto') & ex.MBNL1.notna()]
    N['PAX3::FOXO1: esperimenti con l\'espressione'] = (len(ex), 2, 0)
    N['PAX3::FOXO1: MBNL, log2 minimo'] = (min(ex.MBNL1.min(), ex.MBNL2.min()), -0.26, 2); N['PAX3::FOXO1: MBNL, log2 massimo'] = (max(ex.MBNL1.max(), ex.MBNL2.max()), 0.30, 2)
    N['altre fusioni, tolta PAX3::FOXO1: fusioni'] = (A.fusione.nunique() - 1, 8, 0)
    s = sorted(A[A.fusione == 'EWSR1::ATF1'].S); N['EWSR1::ATF1: S, primo'] = (s[1], -0.20, 2); N['EWSR1::ATF1: S, secondo'] = (s[0], -0.57, 2)
    s = sorted(A[A.fusione == 'PML::RARA'].S); N['PML::RARA: esperimenti'] = (len(s), 2, 0); N['PML::RARA: S, primo'] = (s[0], -0.79, 2); N['PML::RARA: S, secondo'] = (s[1], -0.15, 2)
    s = A[A.fusione == 'KMT2A::AFF1'].S; N['KMT2A::AFF1: esperimenti di spegnimento'] = (len(s), 1, 0); N['KMT2A::AFF1: S'] = (s.iloc[0], -0.01, 2)
    g = pd.read_csv(BASE + 'leukemia_fusions/result2.csv'); N['KMT2A::AFF1 creata: S'] = (g[g.studio == 'SRP293797'].S.iloc[0], 0.14, 2)
    nes = [fu for fu in P.index if P.loc[fu, 'supera']]; N['altre fusioni che superano la soglia fissata prima'] = (len(nes), 0, 0)
    # DSRCT
    D = pd.read_csv(BASE + 'dsrct/mbnl.csv'); N['DSRCT: esperimenti'] = (len(D), 14, 0); N['DSRCT: studi'] = (D.studio.nunique(), 4, 0)
    Dp = D[D.tipo == 'perdita']; N['Ewing + DSRCT, fusione spenta: esperimenti'] = (len(E) + len(Dp), 55, 0); N['Ewing + DSRCT, fusione spenta: verso il pattern adulto'] = (neg(E) + int((Dp['T'] < 0).sum()), 53, 0)
    # overall count of the experiments with a fusion silenced or expressed (not written in the text: useful to summarize the study in one line)
    N['in tutto: esperimenti con una fusione spenta o espressa'] = (len(E) + len(L) + len(D) + len(A), 113, 0)
    N['in tutto: studi (uno studio contato una volta)'] = (len(set(E.studio) | set(L.studio) | set(D.studio) | set(A.studio)), 82, 0)
    # unreadable and non-public experiments
    e19 = pd.read_csv(BASE + 'all_experiments/ewing_before2020/result.csv'); al = pd.read_csv(BASE + 'all_experiments/other_fusions/result.csv'); f = pd.read_csv(BASE + 'other_fusions/result.csv')
    nl = int((e19[e19.tipo == 'verdetto']['T'].isna()).sum()) + int((~X.leggibile).sum()) + int((al[al.tipo == 'verdetto']['T'].isna()).sum()) + int((f[f.tipo == 'perdita'].S.isna()).sum())
    N['esperimenti con troppo poche letture sulla firma'] = (nl, 6, 0)
    S = pd.read_csv(BASE + 'all_experiments/table_studies.tsv', sep='\t', dtype=str).fillna('')
    N['studi senza letture pubbliche'] = (int((S.etichetta == 'non misurabile').sum()), 2, 0)
    # (e) the search
    N['ricerca: serie GEO o studi SRA'] = (S.chiave.nunique(), 3382, 0); N['ricerca: voci senza decisione'] = (int((S.etichetta == 'DA ETICHETTARE').sum()), 0, 0)
    return N
