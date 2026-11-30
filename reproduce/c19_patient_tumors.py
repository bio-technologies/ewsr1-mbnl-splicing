# Block 19 (version 9 of the manuscript): fifth result (in tumors splicing follows MBNL1: five collections with reads, position of
# MBNL1 among all genes, MBNL2 held fixed, ESTIMATE stroma and immune cells held fixed, numbers of figure 6) and discussion
# (1,001 CCLE lines, 171 patients, 64 patients with reads in St. Jude Cloud). Uses the results of c09 (run it first).
import os, re, pandas as pd
from scipy.stats import spearmanr
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: in patient tumors splicing follows MBNL1; numbers of the discussion (uses c09)'
DATI = ('GEO GSE264741 (57 DSRCT tumors), GSE322664 (Ewing sarcoma biopsies), SRA SRP455459 (rhabdomyosarcomas), GEO GSE318841 (sarcomas grown in mice), '
        'TCGA-SARC (Snaptron tcgav2, TOIL), CCLE (Snaptron SRP186687, recount3, DepMap 24Q4), St. Jude Cloud (sample list and open-access counts), four Ewing '
        'sarcoma cohorts with survival (GEO GSE17679, GSE63155, GSE63156; ICGC BOCA-FR)')
COMANDI = ['python rhabdomyosarcoma_patients.py valuta > rhabdomyosarcoma/result.log', 'python figure_data.py > paper/figR_data.log', 'Rscript estimate_purity.R > screens/estimate_runs.out',
           'python ccle_all_exons.py > archs4_lines/cc.log', 'Rscript survival_median_split.R > master_regulators/survival_runs.out']
MISURE = ['python rhabdomyosarcoma_patients.py misura']
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def F(f, chiave, n=0): return [float(x) for x in re.findall(NUM, R(f, chiave, n))]
def numeri():
    N = {}
    X = pd.read_csv(BASE + 'paper/figR/tumors.csv'); r = {o: spearmanr(q.MBNL1, q.punteggio)[0] for o, q in X.groupby('ordine')}
    N['raccolte con le letture'] = (len(r), 5, 0); N['correlazione piu\' debole'] = (max(r.values()), -0.62, 2); N['correlazione piu\' forte'] = (min(r.values()), -0.88, 2)
    n = X.groupby('ordine').size(); N['figura 6A: tumori DSRCT'] = (n[1], 57, 0); N['figura 6B: biopsie di Ewing'] = (n[2], 13, 0); N['figura 6C: rabdomiosarcomi'] = (n[3], 17, 0)
    N['figura 6D: pazienti con sarcomi nel topo'] = (n[4], 37, 0); N['figura 6E: sarcomi di adulti TCGA'] = (n[5], 224, 0)
    t = pd.read_csv(BASE + 'dsrct_tumors/result.csv', index_col=0); t = t[t.tessuto == 'DSRCT'].dropna(subset=['punteggio', 'MBNL1']); N['figura 6A: pazienti'] = (t.paz.nunique(), 34, 0)
    N['figura 6B: malati'] = (pd.read_csv(BASE + 'results/biopsies.csv').dropna(subset=['punteggio', 'MBNL1']).paz.nunique(), 7, 0)
    rm = pd.read_csv(BASE + 'rhabdomyosarcoma/SRP455459.csv', index_col=0).dropna(subset=['punteggio', 'MBNL1']); N['figura 6C: pazienti'] = (rm.titolo.str.extract(r'Patient (\d+)')[0].nunique(), 9, 0)
    # MBNL1 among all genes (figure 4: shared_program.csv, block c09)
    G = pd.read_csv(BASE + 'paper/figR/genes.csv', index_col=0)
    def pos(c): s = G[c].dropna().sort_values(); return list(s.index).index('MBNL1') + 1, len(s)
    for c, nome, a, b in (('B_topo', 'sarcomi pediatrici', 1, 15193), ('C_TCGA', 'sarcomi di adulti', 1, 12094), ('D_linee', 'linee cellulari', 1, 11480), ('A_DSRCT', 'tumori DSRCT', 14, 15090)):
        p = pos(c); N[f'{nome}: posizione di MBNL1'] = (p[0], a, 0); N[f'{nome}: geni'] = (p[1], b, 0)
    N['linee cellulari'] = (int(re.search(r'D linee: ([0-9]+) linee', T('results/roles.log')).group(1)), 992, 0)
    r = R('dsrct_gene_ranking.log', 'contenuto tumorale e stroma muscolare fermi'); N['DSRCT: posizione a composizione ferma'] = (int(re.search(r'([0-9]+) su ([0-9]+)', r.split('MBNL1')[1]).group(1)), 3, 0)
    Q = pd.read_csv(BASE + 'results/roles.csv').set_index('raccolta'); N['a MBNL2 ferma: correlazione parziale piu\' debole'] = (Q.mont_MBNL1.max(), -0.53, 2); N['piu\' forte'] = (Q.mont_MBNL1.min(), -0.73, 2)
    N['ESTIMATE: tumori DSRCT'] = (F('screens/estimate.log', 'E1 splicing-MBNL1')[2], -0.64, 2); N['ESTIMATE: sarcomi di adulti'] = (F('screens/estimate.log', 'E3 tumori')[1], -0.66, 2)
    # discussion
    N['CCLE: linee'] = (int(re.search(r'linee ([0-9]+)', R('archs4_lines/cc.log', 'linee')).group(1)), 1001, 0)
    for k in ('Neuroblastoma', 'Lung Neuroendocrine Tumor'):
        a, b = map(int, re.search(r'verso "perdita di MBNL" ([0-9]+) su ([0-9]+)', R('archs4_lines/cc.log', k)).groups()); N[f'{k}: esoni di MBNL nel verso della perdita, quota >= 70%'] = (a / b >= .7, True, None)
    N['sopravvivenza: pazienti'] = (int(re.search(r'insieme: ([0-9]+) pazienti', T('master_regulators/survival.log')).group(1)), 171, 0)
    S = pd.read_csv(BASE + 'stjude_cloud/samples.tsv', sep='\t'); N['St. Jude Cloud: pazienti con Ewing alla diagnosi'] = (S[(S.gruppo == 'Ewing') & (S.tipo == 'Diagnosis')].paz.nunique(), 64, 0)
    return N
