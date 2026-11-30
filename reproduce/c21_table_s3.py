# Block 21 (version 9 of the manuscript): the numbers written in the text of Table S3 (negative or inconclusive analyses, supplementary tables).
# For each row, the number is taken from the result of the program that produces it. Uses the results of blocks c06, c10, c12, c13, c16,
# c17, c19, c20 (run them first). opentargets_genetics.py reads the Open Targets responses saved in screens/n2_opentargets.json (data version 26.09;
# with FMS_FROM_SCRATCH=1 it queries the service again). lincs_knockdown_screen.py reads the LINCS signatures prepared by lincs_prepare.py (GEO GSE92742; with --from-scratch).
import os, re, json, numpy as np, pandas as pd
from scipy import stats
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: numbers of Table S3 (uses c06, c10, c12, c13, c16, c17, c19, c20)'
DATI = ('as the blocks whose results it takes; in addition ENCODE (RBFOX2 reduced: encode/; Logan unitigs measured by logan_psi4.py, group c21), Open Targets '
        '(responses saved in screens/n2_opentargets.json when the program fetches them), LINCS GSE92742 (dati/lincs/, then lincs_prepare.py), ChIP-Atlas '
        '(screens/chipatlas/), GEO GSE176334 (methylation), GSE280573 (HDAC inhibitors)')
MISURE = ['python lincs_prepare.py', 'python logan_mbnl2_exon_measure.py', 'python logan_psi4.py 4 logan_all_exons/runs_encode.csv']      # LINCS signatures from the GEO files (23 GB decompressed into a temporary folder); stored measurements made again from the raw files
COMANDI = ['python mbnl1_isoforms.py > results/isoforms.log', 'python rbfox2_celf_residual.py > results/rbfox2.log', 'python state_vs_residual.py > results/state_vs_residual.log', 'Rscript mbnl1_network_activity.R > screens/n1_runs.out',
           'python opentargets_genetics.py', 'python lincs_knockdown_screen.py', 'python chipatlas_targets.py', 'python mbnl_promoter_methylation.py > mbnl_promoter_methylation.log', 'python hdac_inhibitors_ew8.py > hdac_inhibitors/result_b.log']
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def F(f, chiave, n=0): return [float(x) for x in re.findall(NUM, R(f, chiave, n))]
def g(r, k, tipo=float): return tipo(re.search(k, r).group(1))
def numeri():
    N = {}
    r = R('results/estimate.log', '   MBNL2:'); N['r0: esperimenti con MBNL2 mossa e MBNL1 ferma'] = (g(r, r'MBNL2: ([0-9]+) confronti', int), 898, 0)
    m1 = F('results/estimate.log', '   MBNL1:')[0]; m2 = F('results/estimate.log', '   MBNL2:')[0]; N['r0: effetto di MBNL2 al massimo un decimo di MBNL1'] = (abs(m2) <= abs(m1) / 10, True, None)
    fu = [float(x) for x in re.findall(r'MBNL1_[0-9]+_[0-9]\s+fuori da A673: valutabili [0-9]+ \| mediana ([-+0-9.]+)', T('results/isoforms.log'))]
    N['r1: esoni di MBNL1 fuori da A673, |mediana| < 0,05'] = (len(fu) == 6 and max(abs(x) for x in fu) < .05, True, None)
    N['r2: RBFOX2, varianza aggiunta'] = (g(R('results/rbfox2.log', '+ RBFOX2 ridotta (ENCODE)    aggiunta'), r'aggiunta ([0-9.]+)'), 0.015, 3)
    r = R('results/imprints.log', 'impronte di'); N['r5: impronte'] = (g(r, r'([0-9]+) impronte', int), 125, 0); N['r5: regolatori'] = (g(r, r'di ([0-9]+) regolatori', int), 72, 0)
    N['r6: transizione mesenchimale contro eccesso, Ewing'] = (g(R('results/state_vs_residual.log', '== Ewing, gene di fusione spento'), r'S1-eccesso ([-+0-9.]+)'), 0.67, 2)
    N['r6: non sopra gli insiemi a caso (quota > 5%)'] = (g(R('results/state_vs_residual.log', '== Ewing, gene di fusione spento'), r'fanno uguale o meglio il ([0-9.]+)%') > 5, True, None)
    Sg = pd.read_csv(BASE + 'results/stag.csv'); Sg = Sg[Sg.tipo == 'STAG2']; N['r12: STAG2, esperimenti'] = (len(Sg), 11, 0)
    N['r12: STAG2, MBNL2 contro programma della fusione'] = (stats.spearmanr(Sg.A, Sg.MBNL2)[0], -0.75, 2)
    ve = T('ewing14/test_ewing.log'); N['r13: tumori di Ewing'] = (sum(int(x) for x in re.findall(r'tumori ([0-9]+) \| geni', ve)), 419, 0); N['r13: raccolte'] = (len(re.findall(r'tumori ([0-9]+) \| geni', ve)), 7, 0)
    N['r13: MBNL1 unito'] = (g(R('ewing14/test_ewing.log', '(1) unito r'), r'unito r ([-+0-9.]+)'), 0.15, 2); N['r13: MBNL2 unito'] = (g(R('ewing14/test_ewing.log', '(1) unito r', 1), r'unito r ([-+0-9.]+)'), 0.07, 2)
    N['r14: DSRCT, raccolta piu\' grande'] = (F('dsrct_tumors/test_v.log', '(1) attivit', 0)[0], -0.45, 2); N['r14: seconda'] = (F('dsrct_cohorts/gr_bulk/test_v3b.log', '(1) attivit')[0], -0.16, 2)
    N['r14: terza'] = (json.load(open(BASE + 'dsrct_tumors/result_v_r16.json'))['unite']['r'], -0.17, 2)
    N['r16: cellule singole DSRCT, pazienti'] = (g(R('single_nucleus_atlas/v4.log', 'PRIMARIO'), r'pazienti ([0-9]+)', int), 10, 0); N['r16: cellule singole Ewing, pazienti'] = (g(R('single_nucleus_atlas/ewing4.log', 'PRIMARIO'), r'pazienti ([0-9]+)', int), 10, 0)
    r = R('master_regulators/survival.log', 'insieme:'); N['r17: pazienti'] = (g(r, r'insieme: ([0-9]+) pazienti', int), 171, 0); N['r17: rischio'] = (g(r, r'rischio x([0-9.]+)'), 0.58, 2); N['r17: p'] = (g(r, r'log-rank stratificato p ([0-9.]+)'), 0.025, 3)
    N['r19: biopsie con trabectedina, pazienti'] = (pd.read_csv(BASE + 'trabectedin_runs.csv', dtype=str).paz.nunique(), 8, 0)
    X = pd.read_csv(BASE + 'paper/figR/specificity_fus.csv'); N['r20: RUNX1::RUNX1T1, S mediano'] = (X[X.ordine == 8].S.median(), -0.13, 2)
    A = pd.read_csv(BASE + 'apl/culture.csv'); nb = A[(A.parte == 'A1') & (A.verdetto == 'si') & (A.valido != 'NO')]; hl = A[(A.parte == 'A3-HL60') & (A.verdetto == 'si')]
    N['r21: NB4, S mediano'] = (nb.S.median(), -0.22, 2); N['r21: NB4, esperimenti'] = (len(nb), 8, 0); N['r21: HL-60, S mediano'] = (hl.S.median(), -0.15, 2); N['r21: HL-60, esperimenti'] = (len(hl), 6, 0)
    N['r21: p'] = (g(R('apl/culture.log', '== A3, ATRA in HL-60'), r'una coda: p ([0-9.]+)'), 0.21, 2)
    r = R('results/chemotherapy.log', 'non trattati'); N['r23: DSRCT non trattati'] = (g(r, r'non trattati ([0-9]+)', int), 5, 0); N['r23: trattati'] = (g(r, r'\| trattati ([0-9]+)', int), 22, 0)
    e = T('screens/estimate.log'); N['r25: firma-MBNL1, DSRCT'] = (F('screens/estimate.log', 'E1 splicing-MBNL1')[2], -0.64, 2); N['r25: tumori DSRCT'] = (g(e, r'tumori ([0-9]+) \| ESTIMATE', int), 57, 0)
    N['r25: firma-MBNL1, sarcomi di adulti'] = (F('screens/estimate.log', 'E3 tumori')[1], -0.66, 2); N['r25: sarcomi di adulti'] = (g(e, r'E3 tumori ([0-9]+)', int), 224, 0)
    v = F('screens/estimate.log', "E2 attivita'"); N['r25: attivita\'-MBNL1 fra i tumori'] = (v[2], -0.38, 2); N['r25: per paziente'] = (v[4], -0.29, 2); N['r25: p per paziente'] = (v[5], 0.051, 3)
    n1 = T('screens/mbnl1_network_activity.log'); a = [float(x) for x in re.findall(r"rete di MBNL1 \([ 0-9]+bersagli\) \| punteggio-attivita' ([-+0-9.]+)", n1)]
    N['r26: rete di MBNL1, DSRCT'] = (a[0], -0.46, 2); N['r26: tumori nel topo'] = (a[1], -0.64, 2); N['r26: sarcomi di adulti'] = (a[2], -0.17, 2)
    r = R('screens/mbnl1_network_activity.log', 'attivita\' rete MBNL1    '); N['r26: sopravvivenza, rischio'] = (g(r, r'insieme x([0-9.]+)'), 0.96, 2); N['r26: p'] = (g(r, r'piu\' rischio\) ([0-9.]+)'), 0.38, 2)
    r = R('screens/opentargets_genetics.log', 'con evidenza genetica ereditaria'); N['r27: geni con evidenza genetica'] = (g(r, r'ereditaria: ([0-9]+)', int), 31, 0)
    N['r27: MBNL1, MBNL2, MBNL3 non associati'] = (all(f'{x} non associato' in T('screens/opentargets_genetics.log').split(' MONDO_0012817 Ewing sarcoma |')[1].split(' MONDO_')[0] for x in ('MBNL1', 'MBNL2', 'MBNL3')), True, None)
    n3 = T('screens/lincs_knockdown.log'); N['r28: geni spenti'] = (g(n3, r'geni spenti valutabili ([0-9]+)', int), 3808, 0); N['r28: linee'] = (g(n3, r'\| linee ([0-9]+)', int), 8, 0)
    N['r28: candidati per MBNL2 (NUDT14, NDUFS6)'] = (g(n3.split('== MBNL2')[1], r'CANDIDATI \(anche giu in >= 12 confronti Ewing su 14\): ([0-9]+)', int), 2, 0); N['r28: fino a 7 per caso'] = (g(n3, r'candidati completi mediana 0, 95 perc\. ([0-9]+)', int), 7, 0)
    c = T('screens/chipatlas.log').split('=== FLI1.10.tsv')[1]; r = [l for l in c.split(chr(10)) if l.strip().startswith('MBNL1 ')][0]
    N['r30: linee di Ewing con un picco vicino a MBNL1'] = (g(r, r'linee con picco ([0-9]+)', int), 6, 0); N['r30: linee'] = (g(r, r'su ([0-9]+)', int), 13, 0)
    N['r30: un gene su otto passa la regola (%)'] = (g(c, r'\(([0-9.]+)%\)'), 12.5, 1)
    N['r31: MYCN acceso verso il fetale'] = (g(R('myc_mycn/result2.log', 'accensioni: T > 0'), r'T > 0 in ([0-9]+)', int), 1, 0); N['r31: MYCN acceso, esperimenti'] = (g(R('myc_mycn/result2.log', 'accensioni: T > 0'), r'su ([0-9]+)', int), 4, 0)
    b = T('myc_mycn/result.log').split('== MYC, accensione')[1].split('==')[0]; m = re.search(r'T<0 in ([0-9]+) su ([0-9]+)', b); N['r31: MYC acceso verso il fetale'] = (int(m.group(2)) - int(m.group(1)), 3, 0); N['r31: MYC acceso, esperimenti'] = (int(m.group(2)), 8, 0)
    r = R('archs4_lines/ar2.log', '== tutti gli studi'); N['r32: tutti gli studi, campioni'] = (g(r, r'campioni ([0-9]+)', int), 1050, 0)
    N['r32: tutti gli studi, rho parziale'] = (g(R('archs4_lines/ar2.log', 'MBNL2: parziale'), r'ferma\) ([-+0-9.]+)'), -0.24, 2); N['r32: soglia scritta prima'] = (-0.30, -0.30, 2)
    r = R('archs4_lines/cc.log', 'Ewing                              linee'); N['r33: esoni che distinguono l\'Ewing'] = (g(r, r'distinguono ([0-9]+)', int), 45, 0); N['r33: di MBNL'] = (g(r, r'di MBNL fra questi ([0-9]+)', int), 14, 0)
    N['r33: rapporto di probabilita\''] = (round(g(r, r'OR ([0-9.]+)')), 14, 0); m = re.search(r'perdita di MBNL" ([0-9]+) su ([0-9]+)', r); N['r33: nel verso della perdita'] = (int(m.group(1)), 11, 0)
    for k, a, b in (('Neuroblastoma', 36, 42), ('Lung Neuroendocrine Tumor', 34, 41)):
        m = re.search(r'perdita di MBNL" ([0-9]+) su ([0-9]+)', R('archs4_lines/cc.log', k)); N[f'r33: {k}'] = (int(m.group(1)), a, 0); N[f'r33: {k}, esoni'] = (int(m.group(2)), b, 0)
    q = pd.DataFrame(json.load(open(BASE + 'single_cell_pdx/q_ewing.json', encoding='utf-8'))).T; q = q[q['n_lo'].notna()]
    for col in ('tenuti', 'n_lo', 'MBNL2', 'z_MBNL2'): q[col] = pd.to_numeric(q[col])
    v = q[(q.tenuti <= -.5) & (q.n_lo >= 50)]; N['r34: campioni validi'] = (len(v), 5, 0); N['r34: MBNL2 piu\' alta'] = (int((v.MBNL2 > 0).sum()), 4, 0)
    N['r34: pazienti'] = (v.tumore.str.extract(r'EW(\d+)_')[0].nunique(), 2, 0); N['r34: p per campione'] = (stats.norm.sf(v.z_MBNL2.sum() / np.sqrt(len(v))), 0.003, 3)
    N['r34: tre raccolte per paziente, p'] = (g(R('results/note_s2.log', 'PER PAZIENTE'), r'p a una coda ([0-9.]+)'), 0.004, 3)
    rm = T('rmats/result.log'); pe = [float(x) for x in re.findall(r'Pearson ([-+0-9.]+)', rm)]; sr = [float(x) for x in re.findall(r'con rMATS: S ([-+0-9.]+)', rm)]; sl = [float(x) for x in re.findall(r'con la nostra misura: S ([-+0-9.]+)', rm)]
    for i, (a, b, c) in enumerate(((0.98, -1.16, -1.05), (0.94, -0.85, -0.67), (0.91, -0.95, -0.78))):
        N[f'r35: esperimento {i + 1}, r'] = (pe[i], a, 2); N[f'r35: esperimento {i + 1}, S con rMATS'] = (sr[i], b, 2); N[f'r35: esperimento {i + 1}, S con Logan'] = (sl[i], c, 2)
    N['r10: linee con la metilazione'] = (g(T('mbnl_promoter_methylation.log'), r'linee comuni: ([0-9]+)', int), 18, 0)
    h = [(float(a), float(b)) for a, b in re.findall(r'(?m)^\s*\S+ [0-9.]+ nM\s+[0-9]+\s+([-+0-9.]+)\s+([-+0-9.]+)', T('hdac_inhibitors/result_b.log'))]   # MBNL2, MBNL1
    N['r11: HDAC, esperimenti'] = (len(h), 4, 0); N['r11: HDAC, MBNL2 circa due volte'] = (round(2 ** np.median([a for a, b in h])), 2, 0); N['r11: MBNL1 giu\' in tutti'] = (all(b < 0 for a, b in h), True, None)
    return N
