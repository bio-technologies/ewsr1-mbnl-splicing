# Block 16 (version 9 of the manuscript): Methods, data table and first result (the 32-exon signature
# measures MBNL activity). Each number is taken from the program that produces it; the programs already run by blocks c00, c02, c13
# (panel, gates, dose curve, specificity) are not rerun here: run those blocks first.
import os, re, sys, json, pickle, pandas as pd
from scipy.stats import spearmanr
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: methods, data table and the signature as a measure of MBNL (uses the results of c00, c02, c13)'
DATI = ('SRA SRP089788 (DM1 muscle), SRP019989 (MBNL1+2 silenced), Snaptron srav3h (316,449 samples), GEO GSE221838 (six doses of MBNL1, rMATS tables of the '
        'authors), Logan (10 samples for the validation, logan/<run>.json), rMATS tables redone by us with STAR + rMATS (rmats/*_SE.MATS.JCEC.txt.gz; '
        'rmats_align.sh makes them again on Linux, from the read files of group rmats of the data list; no block runs it)')
COMANDI = ['python signature_genes.py', 'python logan_validate.py > logan_validation.log', 'python rmats_compare.py > rmats/result.log', 'Rscript environment.R > environment_R.txt',
           'python figure_data_signature.py > paper/figR5_data.log']
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def F(f, chiave, n=0): return [float(x) for x in re.findall(NUM, R(f, chiave, n))]
def I(r, dopo): return int(re.search(re.escape(dopo) + r'\s*([0-9]+)', r).group(1))
def numeri():
    N = {}
    # --- construction of the signature (signature_build.py, block c00)
    p = 'signature_panel.log'; r = R(p, 'tibiale'); N['muscolo: pazienti DM1'] = (I(r, 'DM1'), 44, 0); N['muscolo: controlli'] = (I(r, 'sani'), 11, 0)
    N['esoni valutabili (nEsoniTutti)'] = (I(R(p, 'valutabili'), 'valutabili'), 5652, 0); r = R(p, 'cambiano nel DM1'); N['cambiano nel muscolo dei malati'] = (I(r, 'DM1:'), 246, 0)
    N['valutabili nello spegnimento di MBNL'] = (I(r, 'spegnimento:'), 174, 0); r = R(p, 'stesso verso e'); N['stesso verso nello spegnimento'] = (I(r, 'spegnimento:'), 34, 0)
    N['verso opposto'] = (I(r, 'opposto con |dPSI| >= 0,05:'), 4, 0); r = R(p, 'PANNELLO:'); N['esoni della firma'] = (I(r, 'PANNELLO:'), 32, 0); N['esoni di controllo'] = (I(r, 'controllo:'), 32, 0)
    # thresholds written in the methods = thresholds in the program
    src = T('signature_build.py'); m = re.search(r'\(E\.auroc >= (\.[0-9]+)\) \| \(E\.auroc <= (\.[0-9]+)\)\) & \(E\.dDM\.abs\(\) >= (\.[0-9]+)\)', src)
    N['soglia AUROC alta'] = (float(m.group(1)), 0.9, 1); N['soglia AUROC bassa'] = (float(m.group(2)), 0.1, 1); N['soglia di PSI nei malati'] = (float(m.group(3)), 0.10, 2)
    N['soglia di PSI nello spegnimento'] = (float(re.search(r'same\.dKD\.abs\(\)\.values >= (\.[0-9]+)\)', src).group(1)), 0.05, 2)
    G = pd.read_csv(BASE + 'panel_genes.csv'); N['esoni per gene, massimo (al massimo due)'] = (G.gene.value_counts().max() <= 2, True, None)
    # --- measurement: Logan versus Snaptron, rMATS versus Logan
    N['Logan contro Snaptron: Pearson'] = (F('logan_validation.log', 'Pearson')[0], 0.988, 3); N['Logan contro Snaptron: coppie'] = (I(R('logan_validation.log', 'Pearson'), 'confrontabili:'), 172, 0)
    v = [float(x) for x in re.findall(r'Pearson ([-+][0-9.]+)', T('rmats/result.log'))]; N['rMATS: Pearson minimo'] = (min(v), 0.91, 2); N['rMATS: Pearson massimo'] = (max(v), 0.98, 2)
    N['esoni nella tabella della curva a sei dosi'] = (I(R('results/specificity.log', 'valutabili nella tabella'), 'tabella:'), 73013, 0)
    # --- versions (environment.R; Python of the execution)
    A = dict(l.split()[:2] for l in T('environment_R.txt').split(chr(10)) if l.strip())
    N['versione di R'] = (A['R'], '4.6.2', None); N['versione di DESeq2'] = (A['DESeq2'], '1.52.0', None); N['versione di corto'] = (A['corto'], '1.4.0', None)
    N['versione di ESTIMATE'] = (A['estimate'], '1.0.13', None); N['versione di survival'] = (A['survival'], '3.8.12', None)
    N['versione di Python'] = ('%d.%d' % sys.version_info[:2], '3.13', None); N['ARCHS4 versione 2.6 (file usato)'] = ('human_gene_v2.6.h5' in T('archs4_ewing_lines.py') + T('dsrct_mbnl_expression.py') + T('apl_expression.py'), True, None)
    s = T('deseq2_corto_master_regulators.R'); N['corto: bootstrap'] = (int(re.search(r'nbootstraps = ([0-9]+)', s).group(1)), 200, 0); N['corto: p dei singoli archi'] = (float(re.search(r'p = ([0-9e.-]+), nthreads', s).group(1)), 0.01, 2)
    N['mra: bersagli minimi'] = (int(re.search(r'minsize = ([0-9]+)', s).group(1)), 10, 0)
    # --- archive
    M = pd.read_parquet(BASE + 'meta.parquet'); N['campioni Snaptron (circa 316.000)'] = (round(len(M), -3), 316000, 0); N['studi'] = (M.study.nunique(), 8677, 0)
    # --- first result: known experiments (signature_validate.py, block c00) and figure 1A
    r = R('signature_gates.log', 'PORTA 2'); N['esperimenti noti valutabili'] = (I(r, 'valutabili'), 21, 0); N['nel verso atteso'] = (I(r, 'segno atteso'), 19, 0)
    Fg = pd.read_csv(BASE + 'paper/figR/known.csv'); N['figura 1A: esperimenti con perdita di MBNL'] = (len(Fg), 14, 0); N['figura 1A: tutti verso la perdita di MBNL'] = (int((Fg.S > 0).sum()), 14, 0)
    r = R('signature_gates.log', 'PORTA 3'); N['esoni di controllo: esperimenti (piu\' di 120.000)'] = (I(r, ' su ') > 120000, True, None); N['esoni di controllo: esperimenti significativi'] = (I(r, 'q<0,05:'), 0, 0)
    C = pd.read_csv(BASE + 'results/calibration_rmats.csv'); N['curva a dosi: Spearman dose-punteggio'] = (spearmanr(C.dose, C.pannello_rmats)[0], -0.97, 2)
    N['pendenza: S per raddoppio di MBNL1'] = (json.load(open(BASE + 'results/calibration_k.json'))['k'], -0.59, 2)
    s = 'results/specificity.log'; N['esoni della firma: percentile mediano'] = (F(s, 'percentile mediano', 0)[0], 95, 0); N['esoni di controllo: percentile mediano'] = (F(s, 'percentile mediano', 2)[0], 41, 0)
    N['esoni della firma misurati nella curva'] = (I(R(s, 'pannello (32)'), 'pannello (32):'), 29, 0)
    # --- data table
    E = json.load(open(BASE + 'ew_result_dedup.json')); N['tabella dati: studi Ewing (Tabella S4)'] = (E['studi'], 10, 0)
    Dg = pd.read_csv(BASE + 'dsrct/groups.csv'); N['tabella dati: studi DSRCT (Tabella S5)'] = (Dg.studio.nunique(), 4, 0)
    return N
