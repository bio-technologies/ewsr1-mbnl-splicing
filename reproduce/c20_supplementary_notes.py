# Block 20 (version 9 of the manuscript): supplementary notes S1-S4 and the estimate of deaths from myotonic dystrophy in the introduction.
# S1 calibration and explained fraction; S2 hints in patient tumors (with the per-patient count of the three tumor-cell-only cohorts,
# note_s2_stouffer.py); S3 fusion oncogenes of leukemias; S4 survival. Uses the results of c02, c10, c12, c19 (run them first).
import os, re, json, numpy as np, pandas as pd
from scipy.stats import norm
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: supplementary notes S1-S4 and estimate of deaths from myotonic dystrophy (uses c02, c10, c12, c19)'
DATI = ('ARCHS4 v2.6 (1,246 samples of Ewing sarcoma cells; samples of the leukemias), Logan (experiments of the leukemias: apl/incoming/results; with --from-scratch '
        'apl_measure.py makes them again; unitigs in group c20), GEO GSE172057 (323 patients with promyelocytic leukemia), single-cell matrices GSE200529, '
        'GSE130024, GSE319124 (stored measurements: dsrct_cohorts/q_*.json, curie_pdx/, single_cell_pdx/)')
MISURE = ['python apl_measure.py', 'python logan_events_measure.py']      # stored measurements made again from the raw files (only with --from-scratch); a measurement read by several blocks is made once per run
COMANDI = ['python deaths_estimate_dm.py > paper/estimate_deaths_dm.txt', 'python deaths_estimate_ewing.py > paper/estimate_deaths_ew.txt', 'python note_s2_stouffer.py > results/note_s2.log',
           'python archs4_ewing_lines.py estrai > archs4_lines/estrai.log', 'python archs4_ewing_lines.py ar2 > archs4_lines/ar2.log',
           'python apl_expression.py', 'Rscript apl_deseq.R > apl/deseq_runs.out', 'python apl_evaluate.py coltura > apl/culture.log', 'python apl_evaluate.py pazienti > apl/patients.log']
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def F(f, chiave, n=0): return [float(x) for x in re.findall(NUM, R(f, chiave, n))]
def numeri():
    N = {}
    # introduction: deaths per year from myotonic dystrophy in the United States (estimate)
    m = [int(x) for x in re.findall(r'-> +([0-9]+) morti ogni anno', T('paper/estimate_deaths_dm.txt'))]; N['stima: minimo (centinaia)'] = (round(m[0], -2), 300, 0); N['stima: massimo (centinaia)'] = (round(m[1], -2), 1400, 0)
    r = R('paper/estimate_deaths_dm.txt', 'mortalita annua'); a, b = map(int, re.search(r'\(([0-9]+) morti su ([0-9]+) pazienti', r).groups()); N['coorte: pazienti'] = (b, 367, 0); N['coorte: morto un paziente su cinque'] = (round(b / a), 5, 0)
    e = [int(x) for x in re.findall(r'-> ([0-9]+) morti ogni anno', T('paper/estimate_deaths_ew.txt'))]   # Ewing high, low; DSRCT central, low, high
    N['Ewing e DSRCT: circa cento morti ogni anno ciascuno (stime fra 50 e 200)'] = (len(e) == 5 and all(50 <= x <= 200 for x in e), True, None)
    N['DSRCT: stima centrale (centinaia)'] = (round(e[2], -2), 100, 0); N['Ewing: media delle due stime (centinaia)'] = (round((e[0] + e[1]) / 2, -2), 100, 0)
    # Note S1
    k = json.load(open(BASE + 'results/calibration_k.json'))['k']; N['S1: pendenza'] = (k, -0.59, 2); C = pd.read_csv(BASE + 'results/calibration_fraction.csv'); g = {n: q for n, q in C.groupby('gruppo')}
    N['S1: DSRCT, S mediano'] = (g['DSRCT'].S.median(), -0.40, 2); N['S1: DSRCT, equivale a volte MBNL1'] = (2 ** (g['DSRCT'].S.median() / k), 1.6, 1); N['S1: DSRCT, quota spiegata (%)'] = (100 * g['DSRCT'].quota_spiegata.median(), 85, 0)
    N['S1: Ewing, S mediano'] = (g['Ewing'].S.median(), -0.84, 2); N['S1: Ewing, equivale a volte MBNL1'] = (2 ** (g['Ewing'].S.median() / k), 2.7, 1); N['S1: Ewing, quota spiegata (%)'] = (100 * g['Ewing'].quota_spiegata.median(), 28, 0)
    Rb = pd.read_csv(BASE + 'results/second_panel.csv'); N['S1: secondo insieme, DSRCT (%)'] = (100 * Rb[Rb.gruppo == 'DSRCT'].quota_B.median(), 60, 0); N['S1: secondo insieme, Ewing (%)'] = (100 * Rb[Rb.gruppo == 'Ewing'].quota_B.median(), 27, 0)
    N['S1: secondo insieme, esoni'] = (int(re.search(r'secondo pannello: ([0-9]+) esoni', T('results/second_panel.log')).group(1)), 55, 0)
    # Note S2: DSRCT, three collections of whole tumors (same calculation as block c12)
    v = F('dsrct_tumors/test_v.log', "(1) attivit", 0); pp = (v[3], F('dsrct_cohorts/gr_bulk/test_v3b.log', '(1) attivit')[1], json.load(open(BASE + 'dsrct_tumors/result_v_r16.json'))['unite']['p'])
    w = [np.sqrt(n) for n in (34, 27, 16)]; Z = -np.dot(w, norm.ppf(pp)) / np.sqrt(np.dot(w, w)); N['S2: DSRCT, tre raccolte insieme: p'] = (norm.sf(Z), 0.017, 3)
    r = R('single_nucleus_atlas/v4.log', 'PRIMARIO', 0); N['S2: cellule singole DSRCT: pazienti'] = (int(r.split('pazienti ')[1].split(',')[0]), 10, 0); N['S2: con meno MBNL1 dove la fusione e\' piu\' attiva'] = (int(r.split('negativi ')[1].split(',')[0]), 10, 0)
    r = R('results/note_s2.log', 'TRE RACCOLTE, PER PAZIENTE'); N['S2: Ewing, sole cellule tumorali, tre raccolte per paziente: p'] = (float(re.search(r'p a una coda ([0-9.]+)', r).group(1)), 0.004, 3)
    N['S2: pazienti delle tre raccolte'] = (int(re.search(r'\(([0-9]+) pazienti\)', r).group(1)), 10, 0)
    r = R('archs4_lines/ar2.log', 'fusione NON e stata toccata'); N['S2: linee, campioni senza fusione toccata'] = (int(re.search(r'campioni ([0-9]+)', r).group(1)), 492, 0); N['S2: studi'] = (int(re.search(r'studi ([0-9]+)', r).group(1)), 42, 0)
    b = T('archs4_lines/ar2.log').split('fusione NON e stata toccata')[1]; r = [l for l in b.split(chr(10)) if 'MBNL2:' in l][0]
    N['S2: rho parziale MBNL2'] = (float(re.search(r'parziale \(proliferazione ferma\) ([-+0-9.]+)', r).group(1)), -0.26, 2); N['S2: insiemi a caso con un valore simile su 1.000'] = (round(1000 * float(re.search(r'quota sotto l osservato ([0-9.]+)', r).group(1))), 0, 0)
    # Note S3: leukemias
    A = pd.read_csv(BASE + 'apl/culture.csv'); a2 = A[(A.parte == 'A2') & A.confronto.str.contains('shRNA')]; N['S3: PML::RARA spento con shRNA: S'] = (float(a2.S.iloc[0]), -0.79, 2)
    nb = A[(A.parte == 'A1') & (A.verdetto == 'si') & (A.valido != 'NO')]; N['S3: NB4, esperimenti'] = (len(nb), 8, 0); N['S3: NB4, studi'] = (nb.unita.nunique(), 7, 0); N['S3: NB4, S mediano'] = (nb.S.median(), -0.22, 2)
    hl = A[(A.parte == 'A3-HL60') & (A.verdetto == 'si')]; N['S3: HL-60, esperimenti'] = (len(hl), 6, 0); N['S3: HL-60, studi'] = (hl.unita.nunique(), 5, 0); N['S3: HL-60, S mediano'] = (hl.S.median(), -0.15, 2)
    N['S3: Mann-Whitney HL-60 contro NB4'] = (float(re.search(r'una coda: p ([0-9.]+)', R('apl/culture.log', '== A3, ATRA in HL-60')).group(1)), 0.21, 2)
    a4 = A[(A.parte == 'A4') & (A.verdetto == 'si')].S.tolist(); N['S3: PML::RARA acceso, primo'] = (a4[0], -0.12, 2); N['S3: PML::RARA acceso, secondo'] = (a4[1], -0.42, 2)
    r = R('apl/patients.log', 'pazienti con punteggio ed espressione'); N['S3: pazienti con leucemia promielocitica'] = (int(re.search(r'espressione: ([0-9]+)', r).group(1)), 317, 0)
    N['S3: pazienti, firma contro MBNL1'] = (F('apl/patients.log', '   MBNL1: Spearman')[0], -0.08, 2)
    X = pd.read_csv(BASE + 'paper/figR/specificity_fus.csv'); N['S3: KMT2A::AFF1'] = (X[X.ordine == 10].S.iloc[0], 0.14, 2); e = X[X.ordine == 11].S.tolist(); N['S3: TMPRSS2::ERG, primo'] = (e[0], -0.32, 2); N['S3: TMPRSS2::ERG, secondo'] = (e[1], 0.07, 2)
    # Note S4: survival (survival_median_split.R, block c19)
    r = R('master_regulators/survival.log', 'insieme:'); N['S4: pazienti'] = (int(re.search(r'insieme: ([0-9]+) pazienti', r).group(1)), 171, 0); N['S4: rischio, MBNL2 sopra la mediana'] = (float(re.search(r'rischio x([0-9.]+)', r).group(1)), 0.58, 2)
    N['S4: p (log-rank stratificato)'] = (float(re.search(r'log-rank stratificato p ([0-9.]+)', r).group(1)), 0.025, 3); N['S4: vivi a 5 anni, MBNL2 alta (%)'] = (int(re.search(r'alto ([0-9]+)%', r).group(1)), 72, 0)
    N['S4: vivi a 5 anni, MBNL2 bassa (%)'] = (int(re.search(r'basso ([0-9]+)%', r).group(1)), 56, 0)
    return N
