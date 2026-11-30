# Block 26 (version 12): the criteria written before the measurements and their outcome (Table S8 of the supplementary tables).
# For each criterion the value is taken from the result of the program that produces it, and the outcome (met or not) is recomputed
# here from the threshold written beforehand. It has no commands of its own: it uses the results of blocks c00, c01, c02, c03, c12, c13, c16-c25 (run them first).
# valori() = the numbers read from the results; esiti() = met / not met / partly / descriptive, per row; numeri() = the checks.
import os, re, json, pandas as pd
from scipy import stats
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: criteria written before the measurements and their outcomes (Table S8; uses the results of the other blocks)'
DATI = ('as the blocks whose results it takes (no new data)')
COMANDI = []
N_ = r'([-+]?[0-9]+(?:[.][0-9]+)?(?:e[-+]?[0-9]+)?)'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def g(testo, modello):
    m = re.search(modello.replace('#', N_), testo); assert m, (modello, testo[:200])
    return [float(x) if re.search(r'[.e]', x) else int(x) for x in m.groups()]

def valori():
    V = {}
    # ---- A. the measure
    V['a1'] = dict(zip(('val', 'tot', 'studi', 'segno', 'sig'), g(R('signature_gates.log', 'PORTA 2'), r'valutabili # di # in # studi \| segno atteso # .*col segno atteso # ')))
    V['a2'] = dict(zip(('sig', 'conf', 'noti'), g(R('signature_gates.log', 'PORTA 3'), r'q<0,05: # su #; noti significativi: #')))
    V['a3'] = dict(zip(('conf', 'segno', 'rho'), g(R('signature_gates.log', 'PORTA 4'), r'PORTA 4: # confronti.*stesso segno #%; Spearman #')))
    V['a4'] = dict(zip(('coppie', 'r'), g(T('logan_validation.log'), r'confrontabili: # \| Pearson #')))
    t = T('rmats/result.log')
    V['a5'] = dict(r=[float(x) for x in re.findall(r'Pearson ([-+0-9.]+) \(atteso', t)], segno=[(int(a), int(b)) for a, b in re.findall(r'stesso segno ([0-9]+) su ([0-9]+)', t)],
                   S=[float(a) for a, b, c in re.findall(r'con rMATS: S ([-+0-9.]+), T ([-+0-9.]+), p ([0-9.]+)', t)], p=[float(c) for a, b, c in re.findall(r'con rMATS: S ([-+0-9.]+), T ([-+0-9.]+), p ([0-9.]+)', t)])
    a, b = g(R('results/calibration.log', 'dose - pannello:'), r'pannello: # .*MBNL1: # '); V['a6'] = dict(rho=a, rho_mbnl1=b, rho_rmats=g(R('results/calibration_rmats.log', 'dose - pannello (rMATS)'), r'\): # ')[0])
    t = T('results/specificity.log'); V['a7'] = dict(perc=[float(x) for x in re.findall(r'percentile mediano di \|dPSI\|: ([0-9.]+)', t)], esoni=g(t, r'valutabili nella tabella: #')[0])
    se = 'results/without_exon.log'; e = g(R(se, '  tutti: 47'), r"senza l'esone: leggibili #, T < 0 in # \(#%\), S mediano #")
    d = g(R(se, '  spegnimenti: 8'), r"senza l'esone T < 0 in #, S mediano #"); c = g(R(se, "senza l'esone rho"), r"senza l'esone rho # \(p #\)")
    k = g(R(se, 'rho dose-punteggio'), r'senza: rho #, pendenza # \(#%\)'); n = g(R(se, "senza l'esone: valutabili"), r'valutabili #, segno atteso in #')
    j = json.load(open(BASE + 'results/without_exon.json')); SE = pd.read_csv(BASE + 'results/without_exon.csv')
    ew_S = float(SE[SE.tumore == 'Ewing'].S_senza.median()); ds_S = float(SE[(SE.tumore == 'DSRCT') & (SE.periodo == 'spenta')].S_senza.median())
    assert abs(ew_S - e[3]) < .001 and abs(ds_S - d[1]) < .001      # same values as the log, with all digits
    V['a8'] = dict(ew_n=e[0], ew_neg=e[1], ew_S=ew_S, ds_neg=d[0], ds_S=ds_S, acc=g(R(se, '  accensioni: 6'), r"senza l'esone T > 0 in #")[0], rho=c[0], p=c[1], rho_dose=k[0], pendenza=k[1], var=k[2],
                   noti=n[1], noti_val=n[0], q_ew=j['q_ewing14_senza'], q_ds=j['q_dsrct_senza'])
    # ---- B. the fusion silenced or expressed
    j = json.load(open(BASE + 'ew_result_dedup.json')); V['b1'] = dict(n=j['confronti'], studi=j['studi'], neg=sum(1 for x in j['tabella'] if x['T'] < 0), S=j['S_mediano'], z=j['z_studi'], p=float(stats.norm.cdf(j['z_studi'])))
    V['b2'] = dict(zip(('val', 'tot', 'studi', 'neg', 'su', 'S', 'z', 'p'), g(R('ewing_extension/result.log', 'VERDETTO:'), r'validi # su # \| studi # \| T < 0 in # su # .*S mediano # \| z per studio # \(p a una coda #\)')))
    riga = r'esperimenti # \| studi # \| linee # \| T < 0 in # \| S mediano # \| z per studio # \| p #'; nomi = ('n', 'studi', 'linee', 'neg', 'S', 'z', 'p')
    V['b3'] = dict(validi=dict(zip(nomi, g(R('all_experiments/paper.log', 'tutti, validi:'), riga))), tutti=dict(zip(nomi, g(R('all_experiments/paper.log', 'tutti gli esperimenti pubblici:'), riga))),
                   dal2020=dict(zip(nomi, g(R('all_experiments/paper.log', 'dal 2020, tutti i leggibili:'), riga))), fino2019=dict(zip(nomi, g(R('all_experiments/paper.log', 'fino al 2019, tutti i leggibili:'), riga))))
    V['b4'] = dict(zip(('n', 'studi', 'neg', 'S', 'z', 'p'), g(R('dsrct/confirm.log', 'PERDITA:'), r'valutabili # da # studi \| negativi # \| S mediano # \| z per studio # \(p #\)')))
    V['b5'] = dict(zip(('n', 'pos', 'z', 'p'), g(R('dsrct/confirm.log', 'INVERSA:'), r'confronti # \| positivi # \| z per studio # \(p a una coda nel verso positivo #\)')))
    a = g(R('all_experiments/paper.log', 'esperimenti 11 | studi 9'), r'esperimenti # \| studi # \| leggibili # di # studi \| T > 0 in # \| S mediano #'); b = g(R('all_experiments/paper.log', 'leggibili con espressione'), r'con espressione # \| bersagli noti accesi .* in # \|')
    V['b6'] = dict(leggibili=a[2], studi=a[3], pos=a[4], S=a[5], con_espr=b[0], accesi=b[1])
    a = g(R('results/dose.log', 'confronti con S e fusione'), r'controlli: # \| K < 0 in #'); b = g(R('results/dose.log', 'CRITERIO:'), r'K contro S # \(attesa >= \+0,46; p a due code #\) \| K contro variazione di MBNL2 # ')
    d = pd.read_csv(BASE + 'results/dose.csv').dropna(subset=['S']); r2 = float(stats.spearmanr(d.K, d.MBNL2)[0]); assert len(d) == a[0] and abs(r2 - b[2]) < .001      # exact value: the log has 3 decimals
    V['b7'] = dict(n=a[0], kneg=a[1], rho=b[0], p=b[1] / 2, rho_mbnl2=r2)
    E = pd.read_csv(BASE + 'all_experiments/paper_ewing.csv'); rna = E[~E.esperimento.str.contains('degradazione|CRISPR|dCas9|knockout|fusione tolta', case=False)]; r = stats.spearmanr(rna.K, rna.S)
    V['b8'] = dict(n=len(rna), kneg=int((rna.K < 0).sum()), rho=float(r[0]), p=float(r[1]) / 2)
    a = g(R('results/dsrct_dose.log', "VALIDITA'"), r'controlli # su #, K < 0 in #'); D = pd.read_csv(BASE + 'results/dsrct_dose.csv'); D = D[D.tipo == 'perdita']; rho = float(stats.spearmanr(D.K, D.S)[0])
    assert abs(rho - g(R('results/dsrct_dose.log', 'CRITERIO'), r'K contro S # ')[0]) < .001; V['b9'] = dict(n=a[1], kneg=a[2], rho=rho, rho_mbnl1=g(R('results/dsrct_dose.log', 'CRITERIO'), r'K contro MBNL1 # ')[0])
    a = g(R('results/cd44.log', 'CD44 alte contro CD99 alte, tutte'), r'T # \(p a una coda #\) \| S # '); V['b10'] = dict(T=a[0], p=a[1], S=a[2], cloni=[g(R('results/cd44.log', '  clone %d:' % i), r'\| S # ')[0] for i in (1, 2)])
    # the other candidate of the same screen (METTL14 knockdown), put to the same test on studies after 2019
    j = json.load(open(BASE + 'm14_result.json')); t = [x for x in j['tabella'] if x['T'] == x['T']]
    V['b11'] = dict(n=len(t), studi=len(set(x['studio'] for x in t)), neg=sum(1 for x in t if x['T'] < 0), S=float(pd.Series([x['S'] for x in t]).median()), z=j['z_combinato'], p=float(stats.norm.cdf(j['z_combinato'])), solida=j['solida'], debole=j['confermata'])
    # ---- C. specificity
    P = pd.read_csv(BASE + 'all_experiments/other_fusions/per_fusion.csv'); vale = (P.esperimenti >= 3) & (P.studi >= 2) & (P.T_negativi / P.esperimenti >= .7) & (P.S_mediano <= -.25) & (P.p < .01); x = P[P.fusione == 'PAX3::FOXO1'].iloc[0]
    V['c1'] = dict(fusioni=len(P), valgono=int(vale.sum()), esperimenti=int(P.esperimenti.sum()), studi=int(P.studi.sum()), pax_n=int(x.esperimenti), pax_studi=int(x.studi), pax_neg=int(x.T_negativi), pax_S=float(x.S_mediano), pax_p=float(stats.norm.cdf(x.z_per_studio)))
    V['c2'] = dict(zip(('n', 'neg', 'S', 'z', 'p'), g(R('myc_mycn/result2.log', 'MYCN spento nel neuroblastoma'), r'confronti # \| T<0 in # \| S mediano # \| z per studio # \(p #\)')))
    t = T('myc_mycn/result.log'); a = g(t, r'== MYC, perdita: # confronti, # studi'); b = g(t.split('== MYC, perdita')[1], r'T<0 in # su # \| S mediano # \| z per studio # \(p a una coda verso il basso #\)')
    V['c3'] = dict(n=a[0], studi=a[1], neg=b[0], S=b[2], z=b[3], p=b[4])
    V['c4'] = dict(zip(('n', 'studi', 'neg', 'S', 'z', 'p'), g(R('apl/culture.log', '== A1, ATRA in NB4'), r'confronti # da # studi \| T<0 in # .*S mediano # \(atteso.*z per studio #, p # ')))
    A = pd.read_csv(BASE + 'apl/culture.csv'); A = A[(A.parte == 'A1') & (A.verdetto == 'si') & (A.valido != 'NO')]; assert len(A) == V['c4']['n'] and abs(A.S.median() - V['c4']['S']) < .001
    V['c4']['S'] = float(A.S.median())
    # ---- D. the MBNL genes
    mod = r'confronti # \| verso atteso # \| verso atteso con padj<0.05: # '
    V['d1'] = dict(ew=g(R('master_regulators/result.log', 'MBNL2  Ewing spento'), mod), ds=g(R('master_regulators/result.log', 'MBNL2  DSRCT spento'), mod), ew1=g(R('master_regulators/result.log', 'MBNL1  Ewing spento'), mod), ds1=g(R('master_regulators/result.log', 'MBNL1  DSRCT spento'), mod))
    pos = re.findall(r'MBNL1   z unito\s+([-+0-9.]+)\s+padj ([-+0-9.e]+)\s+posizione ([0-9]+) su ([0-9]+)', T('master_regulators/result.log')); pos2 = re.findall(r'MBNL2   z unito\s+([-+0-9.]+)\s+padj ([-+0-9.e]+)\s+posizione ([0-9]+) su ([0-9]+)', T('master_regulators/result.log'))
    V['d2'] = dict(ew=(float(pos[0][0]), float(pos[0][1]), int(pos[0][2]), int(pos[0][3])), ds=(float(pos[1][0]), float(pos[1][1]), int(pos[1][2]), int(pos[1][3])), ew2=int(pos2[0][2]), ds2=int(pos2[1][2]))
    j = json.load(open(BASE + 'ewing14/result.json')); V['d3'] = dict(n=j['confronti'], studi=j['studi'], rho=j['spearman']['MBNL1']['rho'], p=j['spearman']['MBNL1']['p_una_coda'])
    j = json.load(open(BASE + 'degron/result.json')); V['d4'] = dict(a=j['A2.2 24h lavaggio0']['MBNL2_150'], b=j['B3.1 24h lavaggio0']['MBNL2_150'])
    V['d5'] = dict(zip(('var', 'rho', 'perc'), g(R('results/slam.log', '  MBNL2: letture'), r'150:# \| Spearman dose # \| percentile a 150 nM #')))
    V['d6'] = dict(zip(('ew', 'ds', 'da', 'a'), g(R('results/saturation.log', '(spostamento di MBNL1:'), r'Ewing mediano # log2, DSRCT #; intervallo utilizzabile da # a #')))
    mod = r'quota con i 32 esoni # \| quota con i 55 # '; V['d7'] = dict(ds=g(R('results/second_panel.log', '  DSRCT: S pannello'), mod), ew=g(R('results/second_panel.log', '  Ewing: S pannello'), mod))
    # ---- E. the patient tumors
    t = T('dsrct_tumors/evaluate.log'); a = g(t, r'Spearman #, p di permutazione a una coda # -> PASSA'); b = g(t, r'Un valore per paziente \(#\): Spearman #, p a una coda #')
    V['e1'] = dict(rho=a[0], p=a[1], pazienti=b[0], rho_paz=b[1], p_paz=b[2], tumori=g(t, r'con espressione: # \| pazienti')[0])
    a = g(R('results/biopsies.log', 'punteggio contro MBNL1:'), r'Spearman #, p di permutazione a una coda # \| posizione .*: # su # \(#%\)'); b = g(R('results/biopsies.log', ' malati), '), r'^# unita. \(# malati\)')
    V['e2'] = dict(rho=a[0], p=a[1], pos=a[2], geni=a[3], quota=a[4], unita=b[0], malati=b[1])
    mod = r'MBNL1 #, posizione # su # \(#%\)'; a = g(R('rhabdomyosarcoma/result.log', '(a): MBNL1'), mod); V['e3'] = dict(rho=a[0], pos=a[1], geni=a[2], quota=a[3], rho_dentro=g(R('rhabdomyosarcoma/result.log', '(b): MBNL1'), mod)[0])
    V['e4'] = dict(a=g(R('stjude/genes.log', '(a) tutti i pazienti, tipo di tumore fermo'), mod), b=g(R('stjude/genes.log', '(b) solo rabdomiosarcomi'), mod))
    V['e5'] = dict(a=g(R('tcga_sarcoma/result.log', '(a) tipo di sarcoma fermo'), mod), b=g(R('tcga_sarcoma/result.log', '(b) solo leiomiosarcomi'), mod), c=g(R('tcga_sarcoma/result.log', '(c) non leiomiosarcomi'), mod))
    G = pd.read_csv(BASE + 'paper/figR/genes.csv', index_col=0)['C_TCGA'].dropna().sort_values(); V['e5']['figura'] = (list(G.index).index('MBNL1') + 1, len(G))   # the rank written in the text
    V['e6'] = g(R('tcga_ccle_gene_ranking.log', 'tessuto di origine fermo'), mod)
    V['e7'] = dict(semplice=g(R('dsrct_gene_ranking.log', '   semplice: MBNL1'), r'tra i # geni paragonabili: #%'), fermi=g(R('dsrct_gene_ranking.log', 'cellule normali, proliferazione e misuratore di cellule tumorali fermi: MBNL1'), r'tra i # geni paragonabili: #%'))
    a = g(R('tcga_all.log', 'tutti i tumori, tipo di tumore fermo'), r'\(#\): MBNL1 #, posizione # su # \(#%\)'); b = g(R('tcga_all.log', 'tipi con MBNL1 nel 2%'), r': # su # ')
    V['e8'] = dict(tumori=a[0], rho=a[1], pos=a[2], geni=a[3], quota=a[4], tipi=b[0], tipi_tot=b[1])
    a = g(R('screens/estimate.log', 'E1 splicing-MBNL1'), r'ESTIMATE fermi # \(p perm. #\) \| per paziente \(#\) # '); b = g(R('screens/estimate.log', 'E3 tumori'), r'immunitario fermi # ')
    V['e9'] = dict(dsrct=a[0], dsrct_paz=a[3], sarc=b[0])
    V['e10'] = g(R('results/pdx_tumors.log', 'CRITERIO: Ewing'), r'AUROC # ')[0]
    f = 'dsrct_tumors/test_v.log'; a = g(R(f, '(1) attivit'), r'parziale tra i tumori #, p a una coda # \| per paziente \(#\) #, p # ')
    V['e11'] = dict(rho=a[0], p=a[1], rho_paz=a[3], p_paz=a[4], quota_caso=g(R(f, '(2) insiemi a caso appaiati'), r'osservato: # ')[0], diff=g(R(f, '(3) DSRCT'), r'differenza # ')[0])
    V['e11b'] = dict(zip(('rho', 'p', 'pazienti', 'rho_paz', 'p_paz'), g(R('screens/estimate.log', 'E2 attivita'), r'proliferazione fermi # \(p perm. #\) \| per paziente \(#\) # \(p #\)')))
    V['e12'] = dict(zip(('rho', 'p'), g(R('dsrct_cohorts/gr_bulk/test_v3b.log', '(1) attivit'), r': #, p a una coda # ')))
    j = json.load(open(BASE + 'dsrct_tumors/result_v_r16.json'))['unite']; V['e13'] = dict(rho=j['r'], p=j['p'])
    mod = r'unito r #, .*negative # raccolte su # '; ve = T('ewing14/test_ewing.log')
    V['e14'] = dict(mbnl1=g(R('ewing14/test_ewing.log', '(1) unito r', 0), mod), mbnl2=g(R('ewing14/test_ewing.log', '(1) unito r', 1), mod), tumori=sum(int(x) for x in re.findall(r'tumori ([0-9]+) \| geni', ve)))
    mod = r'MBNL1: pazienti #, log2 medio #, negativi #, t a una coda p #, percentile mediano # '
    V['e15'] = dict(zip(('paz', 'media', 'neg', 'p', 'perc'), g(R('single_nucleus_atlas/v4.log', 'PRIMARIO'), mod))); V['e16'] = dict(zip(('paz', 'media', 'neg', 'p', 'perc'), g(R('single_nucleus_atlas/ewing4.log', 'PRIMARIO'), mod)))
    mod = r'positivi # su # .*z combinato contro geni a caso #, p # -> '; r1 = R('dsrct_cohorts/q_result.log', '  MBNL1: media'); r2 = R('dsrct_cohorts/q_result.log', '  MBNL2: media')
    V['e17'] = dict(mbnl1=g(r1, mod), mbnl2=g(r2, mod), sostenuta=('-> SOSTENUTA' in r1, '-> SOSTENUTA' in r2), validi=g(R('dsrct_cohorts/q_result.log', '  validi ('), r'\): # campioni di # tumori'))
    V['e18'] = dict(pazienti_dsrct='non sostenuta' in R('dsrct_cohorts/q_gr_result.log', '  MBNL2: media'), nuclei='NON VALUTABILE' in T('single_nucleus_atlas/q_result.log'))
    f = 'survival/result.log'; a = g(R(f, 'MBNL2                        A:'), r'insieme: x# \[#; #\]'); b = g(R(f, 'MBNL2: p di permutazione'), r'permutazione # .*verso atteso # su # ')
    V['e19'] = dict(rischio=a[0], da=a[1], a=a[2], p=b[0], verso=b[1], raccolte=b[2])
    V['e20'] = dict(zip(('rischio', 'p', 'n', 'eventi'), g(R('survival/result_icgc.log', 'MBNL2, per ogni DS in MENO'), r'rischio x# \[.*\]\s+p a una coda #\s+\(n #, eventi #\)')))
    V['e21'] = dict(p=g(R(f, 'MBNL1: p di permutazione'), r'permutazione # ')[0], rischio=g(R(f, 'MBNL1                        A:'), r'insieme: x# ')[0])
    return V

def esiti(V=None):
    # outcome of each row, recomputed from the threshold written beforehand: True = met, False = not met, 'parte' = partly, 'descr' = no criterion
    V = V or valori(); E = {}; v = V['a1']
    E['a1'] = v['val'] >= 8 and v['studi'] >= 6 and v['segno'] / v['val'] >= .70 and v['sig'] / v['val'] >= .50
    v = V['a2']; E['a2'] = v['sig'] / v['conf'] < .01 and v['noti'] <= 1
    v = V['a3']; E['a3'] = v['segno'] >= 90 and v['rho'] >= .5
    E['a4'] = V['a4']['r'] >= .8
    v = V['a5']; E['a5'] = len(v['r']) == 3 and all(x >= .90 for x in v['r']) and all(a / b >= .90 for a, b in v['segno']) and all(x <= -.25 for x in v['S']) and all(x < .05 for x in v['p'])
    v = V['a6']; E['a6'] = v['rho'] <= -.70 and v['rho_mbnl1'] >= .70
    v = V['a7']['perc']; E['a7'] = v[0] >= 85 and v[1] >= 75 and 25 <= v[2] <= 75
    v = V['a8']; E['a8'] = (v['ew_neg'] / v['ew_n'] >= .80 and v['ew_S'] <= -.25 and v['ds_neg'] == 8 and v['ds_S'] <= -.25 and v['acc'] >= 5 and v['rho'] <= -.30 and v['p'] < .01
                            and v['rho_dose'] <= -.70 and abs(v['var']) <= 20 and abs(v['q_ew'] - .28) <= .10 and abs(v['q_ds'] - .85) <= .20 and v['noti'] >= 17)
    def regola(n, studi, neg, S, p, min_studi=3, quota=.70): return n >= 3 and studi >= min_studi and neg / n >= quota and S <= -.25 and p < .01
    v = V['b1']; E['b1'] = regola(v['n'], v['studi'], v['neg'], v['S'], v['p'])
    v = V['b2']; E['b2'] = v['val'] >= 6 and v['studi'] >= 4 and v['neg'] / v['su'] >= .80 and v['S'] <= -.25 and v['p'] < .01
    v = V['b3']['validi']; E['b3'] = v['neg'] / v['n'] >= .80 and v['S'] <= -.25 and v['p'] < .01
    v = V['b4']; E['b4'] = regola(v['n'], v['studi'], v['neg'], v['S'], v['p'])
    v = V['b5']; E['b5'] = v['pos'] >= 4 and v['p'] < .05
    E['b6'] = 'descr'
    v = V['b7']; E['b7'] = v['kneg'] >= 10 and (v['rho'] >= .46 or v['rho_mbnl2'] <= -.46)
    v = V['b8']; E['b8'] = v['rho'] >= .25 and v['p'] <= .05
    v = V['b9']; E['b9'] = v['kneg'] >= 6 and (v['rho'] >= .64 or v['rho_mbnl1'] <= -.64)
    v = V['b10']; E['b10'] = v['S'] <= -.25 and v['T'] < 0 and v['p'] < .05 and all(x < 0 for x in v['cloni'])
    v = V['b11']; E['b11'] = v['p'] < .01 and v['neg'] / v['n'] >= .70; assert E['b11'] == v['solida']
    E['c1'] = V['c1']['valgono'] >= 1
    v = V['c2']; E['c2'] = v['n'] >= 3 and v['neg'] / v['n'] >= .70 and v['S'] <= -.25 and v['p'] < .01
    v = V['c3']; E['c3'] = regola(v['n'], v['studi'], v['neg'], v['S'], v['p'], min_studi=2)
    v = V['c4']; E['c4'] = regola(v['n'], v['studi'], v['neg'], v['S'], v['p'])
    v = V['d1']; E['d1'] = v['ew'][2] >= 10 and v['ds'][2] >= 6
    v = V['d2']; E['d2'] = all(z > 0 and padj < .05 and pos / tot <= .05 for z, padj, pos, tot in (v['ew'], v['ds']))
    v = V['d3']; E['d3'] = v['n'] >= 10 and v['studi'] >= 7 and v['rho'] < 0 and v['p'] < .05
    v = V['d4']; E['d4'] = v['a'] >= .3 and v['b'] >= .3
    v = V['d5']; E['d5'] = v['var'] >= .5 and v['perc'] >= 90 and v['rho'] >= .8
    v = V['d6']; E['d6'] = v['da'] <= v['ew'] <= v['a'] and v['da'] <= v['ds'] <= v['a']
    v = V['d7']; a = abs(v['ew'][0] - v['ew'][1]) <= .20; b = abs(v['ds'][0] - v['ds'][1]) <= .20; E['d7'] = True if a and b else ('parte' if a or b else False)
    v = V['e1']; E['e1'] = v['rho'] <= -.30 and v['p'] < .01 and v['rho_paz'] <= -.30 and v['p_paz'] < .05
    v = V['e2']; E['e2'] = v['rho'] <= -.45 and v['p'] < .05 and v['quota'] <= 5
    v = V['e3']; E['e3'] = v['quota'] <= 2 and v['rho_dentro'] < 0
    v = V['e4']; E['e4'] = v['a'][3] <= 2 and v['b'][3] <= 2
    v = V['e5']; E['e5'] = v['a'][3] <= 2 and (v['b'][3] <= 2 or v['c'][3] <= 2)
    E['e6'] = V['e6'][3] <= 2
    v = V['e7']; E['e7'] = v['semplice'][1] <= 2 and v['fermi'][1] <= 2
    v = V['e8']; E['e8'] = v['quota'] <= .1 and v['tipi'] / v['tipi_tot'] >= .5
    v = V['e9']; E['e9'] = v['dsrct'] <= -.40 and v['dsrct_paz'] <= -.40 and v['sarc'] <= -.40
    E['e10'] = V['e10'] >= .75
    v = V['e11']; E['e11'] = v['rho'] <= -.30 and v['p'] < .01 and v['rho_paz'] <= -.30 and v['p_paz'] < .05 and v['quota_caso'] < .025 and v['diff'] <= -.20
    v = V['e11b']; E['e11b'] = v['rho'] <= -.30 and v['p'] < .01 and v['rho_paz'] <= -.30 and v['p_paz'] < .05
    v = V['e12']; E['e12'] = v['rho'] <= -.30 and v['p'] < .05
    v = V['e13']; E['e13'] = v['rho'] < 0 and v['p'] < .05
    v = V['e14']; E['e14'] = any(x[0] < 0 and x[1] >= 5 for x in (v['mbnl1'], v['mbnl2']))
    for k in ('e15', 'e16'): v = V[k]; E[k] = v['paz'] >= 6 and v['media'] < 0 and v['p'] < .05 and v['perc'] <= 20
    v = V['e17']; E['e17'] = any(s and x[0] / x[1] >= .75 and x[3] < .025 for s, x in zip(v['sostenuta'], (v['mbnl1'], v['mbnl2'])))
    E['e18'] = not (V['e18']['pazienti_dsrct'] and V['e18']['nuclei'])
    v = V['e19']; E['e19'] = v['p'] < .025 and v['verso'] >= 2
    E['e20'] = V['e20']['p'] < .05
    E['e21'] = V['e21']['p'] < .025
    ordine = lambda k: (k[0], int(''.join(c for c in k[1:] if c.isdigit())), k[-1] == 'b')
    return {k: E[k] for k in sorted(E, key=ordine)}

def conti(E=None):
    E = E or esiti(); return dict(righe=len(E), con_criterio=sum(1 for x in E.values() if x != 'descr'), rispettati=sum(1 for x in E.values() if x is True),
                                  non_rispettati=sum(1 for x in E.values() if x is False), in_parte=sum(1 for x in E.values() if x == 'parte'), descrittivi=sum(1 for x in E.values() if x == 'descr'))

def numeri():
    V = valori(); E = esiti(V); C = conti(E); N = {}
    # the counts written in the Methods (Rules of the analysis) and at the top of Table S8
    N['righe della tabella'] = (C['righe'], 52, 0); N['criteri nella tabella'] = (C['con_criterio'], 51, 0); N['criteri rispettati'] = (C['rispettati'], 32, 0); N['criteri non rispettati'] = (C['non_rispettati'], 18, 0)
    N['criteri rispettati in parte'] = (C['in_parte'], 1, 0); N['righe descrittive'] = (C['descrittivi'], 1, 0)
    atteso = dict(a1=True, a2=True, a3=True, a4=True, a5=True, a6=True, a7=True, a8=True, b1=True, b2=True, b3=True, b4=True, b5=True, b6='descr', b7=True, b8=True, b9=False, b10=True, b11=False,
                  c1=False, c2=False, c3=False, c4=False, d1=True, d2=True, d3=True, d4=True, d5=False, d6=True, d7='parte',
                  e1=True, e2=True, e3=True, e4=True, e5=True, e6=True, e7=True, e8=False, e9=True, e10=False, e11=True, e11b=False, e12=False, e13=False, e14=False, e15=False, e16=False, e17=True, e18=False, e19=True, e20=False, e21=False)
    for k in atteso: N['esito ' + k] = (E[k], atteso[k], None)
    # the numbers written in the results column
    v = V['a1']; N['a1: esperimenti noti misurabili'] = (v['val'], 21, 0); N['a1: su'] = (v['tot'], 26, 0); N['a1: studi'] = (v['studi'], 13, 0); N['a1: verso atteso'] = (v['segno'], 19, 0); N['a1: significativi'] = (v['sig'], 15, 0)
    v = V['a2']; N['a2: significativi'] = (v['sig'], 0, 0); N['a2: confronti'] = (v['conf'], 120442, 0)
    v = V['a3']; N['a3: confronti'] = (v['conf'], 4161, 0); N['a3: stesso verso (%)'] = (v['segno'], 100, 0); N['a3: Spearman'] = (v['rho'], 0.71, 2)
    v = V['a4']; N['a4: coppie'] = (v['coppie'], 172, 0); N['a4: Pearson'] = (v['r'], 0.988, 3)
    v = V['a5']; N['a5: Pearson'] = (' '.join('%.2f' % x for x in v['r']), '0.98 0.94 0.91', None); N['a5: stesso verso'] = (' '.join('%d/%d' % x for x in v['segno']), '21/22 23/24 20/21', None); N['a5: S'] = (' '.join('%.2f' % x for x in v['S']), '-1.16 -0.85 -0.95', None)
    v = V['a6']; N['a6: dose-punteggio'] = (v['rho'], -0.96, 2); N['a6: dose-MBNL1'] = (v['rho_mbnl1'], 0.96, 2); N['a6: con le tabelle degli autori'] = (v['rho_rmats'], -0.97, 2)
    v = V['a7']; N['a7: percentili'] = (' '.join('%.0f' % x for x in v['perc']), '95 88 41', None); N['a7: esoni'] = (v['esoni'], 73013, 0)
    v = V['a8']; N['a8: Ewing'] = (v['ew_neg'], 44, 0); N['a8: su'] = (v['ew_n'], 47, 0); N['a8: S Ewing'] = (v['ew_S'], -0.45, 2); N['a8: DSRCT'] = (v['ds_neg'], 8, 0); N['a8: S DSRCT'] = (v['ds_S'], -0.40, 2)
    N['a8: espressa'] = (v['acc'], 5, 0); N['a8: rho'] = (v['rho'], -0.49, 2); N['a8: variazione della pendenza (%)'] = (v['var'], 2.9, 1); N['a8: noti'] = (v['noti'], 19, 0)
    v = V['b1']; N['b1: esperimenti'] = (v['n'], 14, 0); N['b1: studi'] = (v['studi'], 10, 0); N['b1: verso adulto'] = (v['neg'], 14, 0); N['b1: S'] = (v['S'], -0.84, 2); N['b1: p (x 1e24)'] = (v['p'] * 1e24, 1.5, 1)
    v = V['b2']; N['b2: validi'] = (v['val'], 7, 0); N['b2: studi'] = (v['studi'], 7, 0); N['b2: verso adulto'] = (v['neg'], 7, 0); N['b2: S'] = (v['S'], -0.28, 2); N['b2: p (x 1e7)'] = (v['p'] * 1e7, 1.1, 1)
    v = V['b3']['validi']; N['b3: validi'] = (v['n'], 42, 0); N['b3: studi'] = (v['studi'], 36, 0); N['b3: verso adulto'] = (v['neg'], 41, 0); N['b3: S'] = (v['S'], -0.49, 2); N['b3: p (x 1e47)'] = (v['p'] * 1e47, 7.9, 1)
    v = V['b3']['tutti']; N['b3: tutti'] = (v['n'], 47, 0); N['b3: tutti, verso adulto'] = (v['neg'], 45, 0); N['b3: tutti, S'] = (v['S'], -0.50, 2)
    v = V['b4']; N['b4: esperimenti'] = (v['n'], 8, 0); N['b4: studi'] = (v['studi'], 4, 0); N['b4: verso adulto'] = (v['neg'], 8, 0); N['b4: S'] = (v['S'], -0.40, 2); N['b4: p (x 1e9)'] = (v['p'] * 1e9, 8.1, 1)
    v = V['b5']; N['b5: esperimenti'] = (v['n'], 6, 0); N['b5: verso fetale'] = (v['pos'], 6, 0); N['b5: p'] = (v['p'], 0.003, 3)
    v = V['b6']; N['b6: leggibili'] = (v['leggibili'], 9, 0); N['b6: studi'] = (v['studi'], 7, 0); N['b6: S'] = (v['S'], 0.01, 2); N['b6: bersagli accesi'] = (v['accesi'], 1, 0); N['b6: con espressione'] = (v['con_espr'], 6, 0)
    v = V['b7']; N['b7: esperimenti'] = (v['n'], 14, 0); N['b7: trascritto ridotto'] = (v['kneg'], 11, 0); N['b7: rho'] = (v['rho'], 0.47, 2); N['b7: p'] = (v['p'], 0.044, 3); N['b7: rho con MBNL2'] = (v['rho_mbnl2'], -0.02, 2)
    v = V['b8']; N['b8: esperimenti'] = (v['n'], 41, 0); N['b8: trascritto ridotto'] = (v['kneg'], 38, 0); N['b8: rho'] = (v['rho'], 0.31, 2); N['b8: p'] = (v['p'], 0.026, 3)
    v = V['b9']; N['b9: trascritto ridotto'] = (v['kneg'], 8, 0); N['b9: su'] = (v['n'], 8, 0); N['b9: rho'] = (v['rho'], -0.60, 2); N['b9: rho con MBNL1'] = (v['rho_mbnl1'], 0.21, 2)
    v = V['b10']; N['b10: S'] = (v['S'], -0.96, 2); N['b10: p'] = (v['p'], 0.0002, 4); N['b10: cloni'] = (' '.join('%.2f' % x for x in v['cloni']), '-1.36 -1.01', None)
    v = V['b11']; N['b11: esperimenti'] = (v['n'], 10, 0); N['b11: studi'] = (v['studi'], 9, 0); N['b11: verso adulto'] = (v['neg'], 4, 0); N['b11: S'] = (v['S'], 0.03, 2); N['b11: p'] = (v['p'], 0.59, 2); N['b11: regola debole rispettata'] = (v['debole'], True, None)
    N['b11: regola debole, probabilita per caso con dieci esperimenti'] = (.95 ** v['n'] - .90 ** v['n'], 0.25, 2)      # at least one at p < 0.05 in the expected direction and none in the opposite direction
    v = V['c1']; N['c1: fusioni'] = (v['fusioni'], 9, 0); N['c1: rispettano la regola'] = (v['valgono'], 0, 0); N['c1: esperimenti'] = (v['esperimenti'], 43, 0); N['c1: studi'] = (v['studi'], 35, 0)
    N['c1: PAX3::FOXO1'] = (v['pax_neg'], 9, 0); N['c1: su'] = (v['pax_n'], 9, 0); N['c1: studi PAX3::FOXO1'] = (v['pax_studi'], 8, 0); N['c1: S'] = (v['pax_S'], -0.21, 2); N['c1: p (x 1e8)'] = (v['pax_p'] * 1e8, 5, 0)
    v = V['c2']; N['c2: esperimenti'] = (v['n'], 4, 0); N['c2: verso adulto'] = (v['neg'], 1, 0); N['c2: S'] = (v['S'], 0.06, 2)
    v = V['c3']; N['c3: esperimenti'] = (v['n'], 3, 0); N['c3: verso adulto'] = (v['neg'], 3, 0); N['c3: S'] = (v['S'], -0.34, 2); N['c3: p'] = (v['p'], 0.0102, 4)
    v = V['c4']; N['c4: esperimenti'] = (v['n'], 8, 0); N['c4: studi'] = (v['studi'], 7, 0); N['c4: verso adulto'] = (v['neg'], 7, 0); N['c4: S'] = (v['S'], -0.22, 2); N['c4: p'] = (v['p'], 0.008, 3)
    v = V['d1']; N['d1: Ewing'] = (v['ew'][2], 12, 0); N['d1: su'] = (v['ew'][0], 14, 0); N['d1: DSRCT'] = (v['ds'][2], 7, 0); N['d1: su (DSRCT)'] = (v['ds'][0], 8, 0); N['d1: MBNL1 Ewing'] = (v['ew1'][2], 6, 0); N['d1: MBNL1 DSRCT'] = (v['ds1'][2], 5, 0)
    v = V['d2']; N['d2: Ewing, posizione'] = (v['ew'][2], 4, 0); N['d2: su'] = (v['ew'][3], 414, 0); N['d2: DSRCT, posizione'] = (v['ds'][2], 1, 0); N['d2: su (DSRCT)'] = (v['ds'][3], 422, 0); N['d2: MBNL2 Ewing'] = (v['ew2'], 26, 0); N['d2: MBNL2 DSRCT'] = (v['ds2'], 2, 0)
    v = V['d3']; N['d3: rho'] = (v['rho'], -0.52, 2); N['d3: p'] = (v['p'], 0.029, 3)
    v = V['d4']; N['d4: clone 1'] = (v['a'], 2.21, 2); N['d4: clone 2'] = (v['b'], 1.49, 2)
    v = V['d5']; N['d5: aumento'] = (v['var'], 0.76, 2); N['d5: percentile'] = (v['perc'], 89, 0); N['d5: rho con la dose'] = (v['rho'], 0.94, 2)
    v = V['d6']; N['d6: Ewing'] = (v['ew'], 0.37, 2); N['d6: DSRCT'] = (v['ds'], 0.54, 2); N['d6: da'] = (v['da'], 0.22, 2); N['d6: a'] = (v['a'], 2.32, 2)
    v = V['d7']; N['d7: Ewing'] = (' '.join('%.2f' % x for x in v['ew']), '0.28 0.27', None); N['d7: DSRCT'] = (' '.join('%.2f' % x for x in v['ds']), '0.85 0.60', None)
    v = V['e1']; N['e1: rho'] = (v['rho'], -0.74, 2); N['e1: per paziente'] = (v['rho_paz'], -0.73, 2); N['e1: pazienti'] = (v['pazienti'], 34, 0); N['e1: tumori'] = (v['tumori'], 57, 0); N['e1: p'] = (v['p'], 0.00005, 5)
    v = V['e2']; N['e2: rho'] = (v['rho'], -0.62, 2); N['e2: p'] = (v['p'], 0.014, 3); N['e2: posizione'] = (v['pos'], 288, 0); N['e2: geni'] = (v['geni'], 9946, 0); N['e2: quota (%)'] = (v['quota'], 2.9, 1); N['e2: biopsie'] = (v['unita'], 13, 0); N['e2: malati'] = (v['malati'], 7, 0)
    v = V['e3']; N['e3: posizione'] = (v['pos'], 431, 0); N['e3: geni'] = (v['geni'], 23386, 0); N['e3: quota (%)'] = (v['quota'], 1.84, 2); N['e3: dentro il paziente'] = (v['rho_dentro'], -0.48, 2)
    v = V['e4']; N['e4: posizione'] = (v['a'][1], 1, 0); N['e4: geni'] = (v['a'][2], 15193, 0); N['e4: nei rabdomiosarcomi'] = (v['b'][1], 1, 0)
    v = V['e5']; N['e5: posizione'] = (v['a'][1], 1, 0); N['e5: geni'] = (v['a'][2], 18125, 0); N['e5: leiomiosarcomi (%)'] = (v['b'][3], 0.77, 2); N['e5: altri (%)'] = (v['c'][3], 0.24, 2); N['e5: posizione nel testo'] = (v['figura'][0], 1, 0); N['e5: geni nel testo'] = (v['figura'][1], 12094, 0)
    v = V['e6']; N['e6: posizione'] = (v[1], 1, 0); N['e6: geni'] = (v[2], 11480, 0)
    v = V['e7']; N['e7: geni paragonabili'] = (v['semplice'][0], 483, 0); N['e7: quota (%)'] = (v['semplice'][1], 1.4, 1); N['e7: a composizione ferma (%)'] = (v['fermi'][1], 0.4, 1)
    v = V['e8']; N['e8: posizione'] = (v['pos'], 40, 0); N['e8: geni'] = (v['geni'], 18171, 0); N['e8: quota (%)'] = (v['quota'], 0.22, 2); N['e8: tipi'] = (v['tipi'], 6, 0); N['e8: su'] = (v['tipi_tot'], 24, 0); N['e8: tumori'] = (v['tumori'], 7582, 0)
    v = V['e9']; N['e9: DSRCT'] = (v['dsrct'], -0.64, 2); N['e9: per paziente'] = (v['dsrct_paz'], -0.63, 2); N['e9: sarcomi di adulti'] = (v['sarc'], -0.66, 2)
    N['e10: AUROC'] = (V['e10'], 0.24, 2)
    v = V['e11']; N['e11: rho'] = (v['rho'], -0.45, 2); N['e11: per paziente'] = (v['rho_paz'], -0.37, 2); N['e11: insiemi a caso'] = (v['quota_caso'], 0, 0); N['e11: differenza'] = (v['diff'], -0.23, 2)
    v = V['e11b']; N['e11b: rho'] = (v['rho'], -0.38, 2); N['e11b: p'] = (v['p'], 0.0018, 4); N['e11b: per paziente'] = (v['rho_paz'], -0.29, 2); N['e11b: p per paziente'] = (v['p_paz'], 0.051, 3)
    v = V['e12']; N['e12: rho'] = (v['rho'], -0.16, 2); N['e12: p'] = (v['p'], 0.21, 2)
    v = V['e13']; N['e13: rho'] = (v['rho'], -0.17, 2); N['e13: p'] = (v['p'], 0.31, 2)
    v = V['e14']; N['e14: MBNL1'] = (v['mbnl1'][0], 0.15, 2); N['e14: MBNL2'] = (v['mbnl2'][0], 0.07, 2); N['e14: tumori'] = (v['tumori'], 419, 0); N['e14: raccolte'] = (v['mbnl1'][2], 7, 0)
    v = V['e15']; N['e15: pazienti'] = (v['paz'], 10, 0); N['e15: negativi'] = (v['neg'], 10, 0); N['e15: percentile'] = (v['perc'], 25, 0)
    v = V['e16']; N['e16: pazienti'] = (v['paz'], 10, 0); N['e16: negativi'] = (v['neg'], 5, 0); N['e16: percentile'] = (v['perc'], 45, 0)
    v = V['e17']; N['e17: campioni'] = (v['validi'][0], 6, 0); N['e17: tumori'] = (v['validi'][1], 3, 0); N['e17: p MBNL1'] = (v['mbnl1'][3], 0.0012, 4); N['e17: p MBNL2'] = (v['mbnl2'][3], 0.0009, 4)
    v = V['e19']; N['e19: rischio'] = (v['rischio'], 1.46, 2); N['e19: p'] = (v['p'], 0.0038, 4); N['e19: raccolte nel verso atteso'] = (v['verso'], 2, 0)
    v = V['e20']; N['e20: rischio'] = (v['rischio'], 1.07, 2); N['e20: p'] = (v['p'], 0.38, 2); N['e20: pazienti'] = (v['n'], 54, 0); N['e20: decessi'] = (v['eventi'], 26, 0)
    v = V['e21']; N['e21: rischio'] = (v['rischio'], 0.97, 2); N['e21: p'] = (v['p'], 0.57, 2)
    return N

if __name__ == '__main__':
    V = valori(); E = esiti(V); print(conti(E))
    for k, v in E.items(): print(k, v, V[k] if k in V else '')
