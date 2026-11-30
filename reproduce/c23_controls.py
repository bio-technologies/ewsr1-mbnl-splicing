# Block 23 (version 11): new numbers in the text: ranking without the exon of the MBNL1 gene; hazard per cohort in survival.
import os, re
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: gene ranking without the MBNL1 exon; survival per cohort'
DATI = ('The same as blocks c09 (tumors), c19 (survival) and c25 (the six runs of study SRP665172): no new file')
MISURE = ['python reads_measure_signature.py stjude/psi stjude/reads.tsv 4 1000000000', 'python reads_count_targets.py ewing_extension/ena6/targets.json ewing_extension/ena6/list.tsv 4']      # stored measurements made again from the raw files (only with --from-scratch); a measurement read by several blocks is made once per run
COMANDI = ['python ranking_without_mbnl1_exon.py > ranking_without_mbnl1_exon.log', 'Rscript survival_median_split.R', 'python without_mbnl1_exon.py > results/without_exon.log']
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def pos(r, gene='MBNL1'): m = re.search('([0-9]+) su ([0-9]+)', r.split(gene)[1]); return int(m.group(1)), int(m.group(2))
def numeri():
    N = {}; t = T('ranking_without_mbnl1_exon.log'); a = t.split('1. DSRCT')[1].split('2. sarcomi')[0].split('senza l\'esone di MBNL1')[1]
    r = [l for l in a.split(chr(10)) if 'fermi: MBNL1' in l][0]; p = pos(r)
    N['DSRCT senza l\'esone: posizione a composizione ferma'] = (p[0], 4, 0); N['DSRCT senza l\'esone: geni'] = (p[1], 15090, 0)
    b = t.split('2. sarcomi')[1].split('3. sarcomi')[0].split('senza l\'esone di MBNL1')[1]
    r = [l for l in b.split(chr(10)) if 'tipo di tumore fermo' in l][0]; p = pos(r)
    N['topo senza l\'esone: posizione'] = (p[0], 1, 0); N['topo senza l\'esone: geni'] = (p[1], 15193, 0); N['topo senza l\'esone: Spearman'] = (float(re.findall(NUM, r)[0]), -0.79, 2)
    N['sarcomi adulti: l\'esone non era fra quelli misurati'] = (int('3. sarcomi di adulti TCGA | l\'esone di MBNL1 era nell\'insieme fisso: False' in t), 1, 0)
    s = T('master_regulators/survival.log').split('insieme:')[0]; righe = [l for l in s.split(chr(10)) if 'alto contro basso' in l][:4]
    for l, att in zip(righe, (0.40, 0.83, 0.27, 0.79)):
        N['sopravvivenza MBNL2, coorte ' + l[:1] + ': rischio'] = (float(re.search(r'rischio x([0-9.]+)', l).group(1)), att, 2)
    N['sopravvivenza MBNL2: coorti con p < 0,05 da sole'] = (sum(float(re.search(r'p di Wald ([0-9.]+)', l).group(1)) < 0.05 for l in righe), 0, 0)
    # test SE (30/11/2026): all analyses redone with 31 exons, without the one in the MBNL1 gene (Methods paragraph)
    import json, pandas as pd
    X = pd.read_csv(BASE + 'results/without_exon.csv'); J = json.load(open(BASE + 'results/without_exon.json')); e = X[X.tumore == 'Ewing']; d = X[X.tumore == 'DSRCT']
    N['senza esone, Ewing: esperimenti'] = (len(e), 47, 0); N['senza esone, Ewing: verso il pattern adulto'] = (int((e.T_senza < 0).sum()), 44, 0)
    N['con 32 esoni, Ewing: verso il pattern adulto'] = (int((e['T'] < 0).sum()), 45, 0)
    N['senza esone, Ewing: S mediano'] = (e.S_senza.median(), -0.45, 2); N['con 32 esoni, Ewing: S mediano'] = (e.S.median(), -0.50, 2)
    sp = d[d.periodo == 'spenta']; ac = d[d.periodo == 'espressa']
    N['senza esone, DSRCT spento: verso il pattern adulto'] = (int((sp.T_senza < 0).sum()), 8, 0); N['senza esone, DSRCT spento: S mediano'] = (sp.S_senza.median(), -0.40, 2)
    N['con 32 esoni, DSRCT spento: S mediano'] = (sp.S.median(), -0.40, 2)
    N['senza esone, DSRCT acceso: verso il pattern fetale'] = (int((ac.T_senza > 0).sum()), 5, 0); N['con 32 esoni, DSRCT acceso: verso il pattern fetale'] = (int((ac['T'] > 0).sum()), 6, 0)
    N['senza esone: rho fra S e aumento di MBNL1'] = (J['rho_mbnl1_senza'], -0.49, 2)
    N['senza esone: rho dose-punteggio'] = (J['rho_dose_senza'], -0.97, 2); N['senza esone: pendenza della curva'] = (J['k_senza'], -0.61, 2); N['con 32 esoni: pendenza della curva'] = (J['k_con'], -0.59, 2)
    N['senza esone: esperimenti noti con il segno atteso'] = (J['noti_segno_senza'], 19, 0); N['senza esone: esperimenti noti valutabili'] = (J['noti_valutabili_senza'], 21, 0)
    return N
