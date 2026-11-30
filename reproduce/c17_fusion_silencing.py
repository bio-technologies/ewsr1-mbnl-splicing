# Block 17 (version 9 of the manuscript): second and third result. Silencing the fusion returns splicing to the adult pattern (Ewing, DSRCT,
# A673 cells that lost the fusion, expression in healthy cells) and the large shift is specific to EWSR1 fusions (other
# nine fusions, control without fusion, MYCN and MYC). Uses the results of blocks c01, c03, c04 (run them first).
import os, re, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: silencing the fusion returns splicing to the adult pattern; the other fusion oncogenes (uses c01, c03, c04)'
DATI = ('Logan: runs of the Ewing sarcoma and DSRCT experiments (block c01), of the other fusions (other_fusions/, leukemia_fusions/), of MYCN and MYC '
        '(logan/<run>.json); ENA: GSE344416 (A673 cells, CD44-high and CD99-high, first 800 MB of the first file of each run: cd44/psi, fusion_rna/results/CD44_*, '
        'cd44/idq/results; with --from-scratch reads_measure_signature.py and reads_count_targets.py make them again; read files in group c17); ARCHS4 v2.6 (test STA)')
MISURE = ['python reads_measure_signature.py cd44/psi cd44/reads_psi.tsv 4 800000000', 'python reads_count_targets.py cd44/idq/targets.json cd44/list_fus.tsv 4 800000000', 'python reads_count_targets.py fusion_rna/targets.json cd44/list_fus.tsv 4 800000000']      # stored measurements made again from the raw files (only with --from-scratch); a measurement read by several blocks is made once per run
COMANDI = ['python cd44_splicing.py > results/cd44.log', 'python cd44_fusion_rna.py > results/cd44_fus.log', 'python cd44_identity.py > results/cd44_id.log',
           'python state_change_dsrct.py > test_sta.log', 'python leukemia_fusions_confirm.py tutto > leukemia_fusions/confirm2.log', 'python myc_mycn_archive.py valuta > myc_mycn/result.log',
           'python mycn_silencing_confirm.py tutto > myc_mycn/result2.log', 'python figure_data_signature.py > paper/figR5_data.log']
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def F(f, chiave, n=0): return [float(x) for x in re.findall(NUM, R(f, chiave, n))]
def numeri():
    N = {}
    E = pd.DataFrame(json.load(open(BASE + 'ew_result_dedup.json'))['tabella']); D = pd.DataFrame(json.load(open(BASE + 'dsrct/result.json'))['tabella'])
    Dp = D[D.tipo == 'perdita']; Di = D[D.tipo == 'inversa']
    N['Ewing: esperimenti'] = (len(E), 14, 0); N['Ewing: verso l\'adulto (T<0)'] = (int((E['T'] < 0).sum()), 14, 0)
    N['Ewing + DSRCT: verso l\'adulto (22 di 22)'] = (int((E['T'] < 0).sum() + (Dp['T'] < 0).sum()), 22, 0); N['Ewing + DSRCT: esperimenti'] = (len(E) + len(Dp), 22, 0)
    s = json.load(open(BASE + 'ew_result_dedup.json'))['S_mediano']; N['Ewing: S mediano'] = (s, -0.84, 2); N['Ewing: in % dello spostamento della perdita di MBNL'] = (-100 * s, 84, 0)
    P = pd.read_csv(BASE + 'signature_vs_control_exons.csv'); P = P[(P.tumore == 'Ewing') & (P.tipo == 'perdita') & ~P.confronto.str.contains('SRP300739 A673')]
    N['esoni della firma: variazione mediana'] = (P.pannello.median(), 0.094, 3); N['esoni di controllo: variazione mediana'] = (P.controlli.median(), 0.026, 3)
    K = pd.read_csv(BASE + 'results/dose.csv'); K = K[K.K.notna() & K.S.notna()]; N['RNA di fusione ridotto'] = (int((K.K < 0).sum()), 11, 0); N['su esperimenti'] = (len(K), 14, 0)
    N['dose ed effetto: rho'] = (spearmanr(K.K, K.S)[0], 0.47, 2)
    # A673 cells that lost the fusion on their own (GSE344416)
    c = T('results/cd44.log'); cl = [float(x) for x in re.findall(r'clone \d: .*?\| S (-?[0-9.]+)', c)]; N['CD44 alte, clone 1: S'] = (cl[0], -1.36, 2); N['CD44 alte, clone 2: S'] = (cl[1], -1.01, 2)
    f = T('results/cd44_fus.log'); cov = [(float(a), float(b)) for a, b in re.findall(r'clone \d: F nelle CD44 alte .*?\(copertura ([0-9.]+)\), nelle CD99 alte .*?\(copertura ([0-9.]+)\)', f)]
    N['RNA di fusione assente nelle CD44 alte, nei due cloni'] = (all(a == 0 and b > 50 for a, b in cov) and len(cov) == 2, True, None)
    sim = [float(x) for x in re.findall(r'nei due cloni: ([0-9.]+) e ([0-9.]+)', T('results/cd44_id.log'))[0]]; N['stessa persona (varianti), clone 1'] = (sim[0], 0.885, 3); N['clone 2'] = (sim[1], 0.865, 3)
    # DSRCT
    N['DSRCT: spegnimenti'] = (len(Dp), 8, 0); N['DSRCT: verso l\'adulto'] = (int((Dp['T'] < 0).sum()), 8, 0); N['DSRCT: studi'] = (Dp.studio.nunique(), 4, 0)
    N['DSRCT: linee cellulari'] = (Dp.confronto.str.split(',').str[0].str.replace(r'-DSRCT.*', '', regex=True).str.strip().nunique(), 4, 0)   # BER = BER-DSRCT, JN = JN-DSRCT-1
    N['DSRCT: S mediano'] = (Dp.S.median(), -0.40, 2)
    Q = pd.read_csv(BASE + 'results/dsrct_dose.csv'); Q = Q[Q.tipo == 'perdita']; N['DSRCT: RNA di fusione ridotto in tutti'] = (int((Q.K < 0).sum()), 8, 0)
    N['accensioni in cellule mesoteliali'] = (len(Di), 6, 0); N['accensioni verso la forma fetale (T>0)'] = (int((Di['T'] > 0).sum()), 6, 0)
    S = pd.read_csv(BASE + 'state_change_dsrct.csv'); d = S[S.tipo == 'inversa'].divisione.median(); N['accensioni: geni della divisione, mediana'] = (d, 0.10, 2); N['accensioni: divisione ferma (|mediana| < 0,2)'] = (abs(d) < .2, True, None)
    # other fusions (figure 3)
    X = pd.read_csv(BASE + 'paper/figR/specificity_fus.csv'); A = X[X.ordine.between(3, 11)]; g = X.groupby('ordine')
    N['altre fusioni: fusioni'] = (A.ordine.nunique(), 9, 0); N['altre fusioni: esperimenti'] = (len(A), 26, 0); N['altre fusioni: studi'] = (A.studio.nunique(), 19, 0)
    m = g.S.median(); tre = [m[4], m[5], m[6]]; N['tre sarcomi: S mediano piu\' piccolo'] = (min(tre), -0.22, 2); N['tre sarcomi: S mediano piu\' grande'] = (max(tre), -0.21, 2)
    N['tre sarcomi: un quarto dell\'Ewing'] = (np.median(tre) / m[1], 0.25, 2); N['liposarcoma mixoide: S mediano'] = (m[7], -0.04, 2)
    cc = X[X.ordine == 3].S.tolist(); N['sarcoma a cellule chiare: primo'] = (cc[0], -0.20, 2); N['sarcoma a cellule chiare: secondo'] = (cc[1], -0.57, 2); N['cellule chiare: esperimenti'] = (len(cc), 2, 0)
    N['RUNX1::RUNX1T1: S mediano'] = (m[8], -0.13, 2); ct = X[X.ordine == 12].S.tolist(); N['guida CRISPR senza fusione: 1'] = (ct[0], -0.06, 2); N['guida CRISPR senza fusione: 2'] = (ct[1], -0.01, 2)
    # MYCN and MYC
    r = R('myc_mycn/result2.log', 'archivio + nuovi'); N['MYCN spento: esperimenti'] = (int(re.search(r'confronti ([0-9]+)', r).group(1)), 4, 0); N['MYCN spento: S mediano'] = (float(re.search(r'S mediano ([-+0-9.]+)', r).group(1)), 0.06, 2)
    st = set(re.findall(r'(SRP[0-9]+)\s+perdita', T('myc_mycn/result2.log'))) | set(re.findall(r'(SRP[0-9]+)\s+neuroblastoma', T('myc_mycn/result.log'))); N['MYCN spento: studi'] = (len(st), 4, 0)
    r = R('myc_mycn/result.log', '== MYC, perdita'); N['MYC spento: esperimenti'] = (int(re.search(r'([0-9]+) confronti', r).group(1)), 3, 0); N['MYC spento: studi'] = (int(re.search(r'([0-9]+) studi', r).group(1)), 3, 0)
    b = T('myc_mycn/result.log').split('== MYC, perdita')[1].split('==')[0]; r = [l for l in b.split(chr(10)) if 'S mediano' in l][0]
    N['MYC spento: S mediano'] = (float(re.search(r'S mediano ([-+0-9.]+)', r).group(1)), -0.34, 2); mm = [float(x) for x in re.findall(r'MBNL[12] (?:mediana )?([-+0-9.]+)', r)]
    N['MYC spento: MBNL1 e MBNL2 ferme (|mediana| < 0,1)'] = (len(mm) == 2 and max(abs(x) for x in mm) < .1, True, None)
    return N
