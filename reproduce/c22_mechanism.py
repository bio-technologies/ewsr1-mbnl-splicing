# Block 22 (version 10 of the manuscript): the numbers added in version 10.
# (a) the two Ewing sarcoma studies not included in the ten (GSE263504: TC71 and EW8; GSE293629: RD-ES and CHLA-10): signature shift and MBNL;
# (b) timing and doses of the MBNL2 response (GSE291060 at 24 hours; newly made RNA, GSE291133); (c) H3K27ac at the start of MBNL2 (GSE144651);
# (d) binding of the fusion to DNA near the MBNL genes (GSE61944, GSE176400); (e) the new rows of Table S3 (search for an intermediate factor).
# The commands re-read the public files already downloaded in dati/ (list in reproduce/data.tsv, groups c22 and geo); mbnl2_promoter_binding_lines.py reads remotely the
# bigWig files of GSE176400 and saves one file per line in chip/promoter_binding_<line>.pkl (reused if present); remap_binding.py downloads from the UCSC API the responses
# of ReMap 2022 missing in screens/remap/ (43 files, 481 MB) and rewrites screens/remap.log. MEASUREMENTS (only with --from-scratch): reads from Logan.
import os, re, json, numpy as np, pandas as pd
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: two more studies, timing and dose of the MBNL2 response, DNA binding, further rows of Table S3'
DATI = ('Logan (48 runs: SRP576045 and SRP500373), GEO GSE293629 and GSE263504 (counts of the authors), GSE291060 (counts), GSE291133 (T>C reads), GSE144651 '
        '(12 bigWig), GSE61944 (5 bigWig), GSE176400 (bigWig read remotely), GSE224003 (peaks), GSE291134 (16 bigWig and consensus peaks), GSE293630 (IKZF2 '
        'peaks), GSE320129 (TPM), ARCHS4 v2.6, ReMap 2022 (UCSC API, responses in screens/remap/), LINCS (screens/lincs_knockdown_MBNL2.csv, block c21), names '
        'of the CollecTRI transcription factors (screens/tf_collectri.txt)')
MISURE = ['python logan_measure_runs.py 4 study2025', 'python logan_measure_runs.py 4 study2024']
COMANDI = ['python study2025_expression.py > study2025/expression.log', 'Rscript recent_studies_deseq2.R study2025 > study2025/deseq_runs.out', 'python study2025_evaluate.py > study2025/result.log',
           'python study2024_expression.py > study2024/expression.log', 'Rscript recent_studies_deseq2.R study2024 > study2024/deseq_runs.out', 'python study2024_evaluate.py > study2024/result.log',
           'python degron_dose_24h.py > results/degron_dose_24h.log', 'python slamseq_nascent_rna.py > results/slam.log', 'python lsd1_nurd_promoters.py > results/hdac.log', 'python fusion_binding_site_types.py > results/sites.log',
           'python mbnl2_promoter_binding_lines.py > results/promoter_binding.log', 'python remap_binding.py > screens/remap_runs.out', 'python mbnl2_promoter_binders.py > results/promoter_binders.log', 'python pax7_ikzf2_evaluate.py > pax7_ikzf2/result.log',
           'python coexpression_network_prepare.py > screens/coexpression_prep.log', 'Rscript coexpression_network_lines.R > screens/coexpression.log', 'python coexpression_network_evaluate.py > screens/coexpression_result.log', 'python cutrun_fusion_dose.py > results/cutrun.log']
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def F(f, chiave, n=0): return [float(x) for x in re.findall(NUM, R(f, chiave, n))]
def g(r, k, tipo=float): return tipo(re.search(k, r).group(1))
def numeri():
    N = {}
    # (a) the two studies not included in the ten: four experiments (study2024_evaluate.py merges the two studies into study2024/combined.csv)
    I = pd.read_csv(BASE + 'study2024/combined.csv').set_index('linea')
    N['fuori dai dieci: esperimenti'] = (len(I), 4, 0); N['fuori dai dieci: studi'] = (I.studio.nunique(), 2, 0)
    for lin, s in PAPER_S.items(): N[f'fuori dai dieci: S, {lin}'] = (I.loc[lin, 'S'], s, 2)
    N['fuori dai dieci: S mediano'] = (float(I.S.median()), PAPER_SMED, 2); N['fuori dai dieci: trascritto di fusione ridotto'] = (int((I.K < 0).sum()), PAPER_RIDOTTO, 0)
    N['fuori dai dieci: linee non comprese fra le sei (EW8, RD-ES)'] = (sorted(set(I.index) - {'TC71', 'CHLA-10'}) == ['EW8', 'RD-ES'], True, None)
    N['fuori dai dieci: verso la forma adulta (T < 0)'] = (int((I['T'] < 0).sum()), PAPER_NEG, 0)
    N['fuori dai dieci: validi (RNA di fusione ridotto e un bersaglio noto dimezzato)'] = (int(I.valido.sum()), PAPER_VALIDI, 0)
    for lin, v in PAPER_MBNL2.items(): N[f'fuori dai dieci: MBNL2 (DESeq2), {lin}'] = (I.loc[lin, 'MBNL2_deseq'], v, 2)
    for lin, v in PAPER_MBNL1.items(): N[f'fuori dai dieci: MBNL1 (DESeq2), {lin}'] = (I.loc[lin, 'MBNL1_deseq'], v, 2)
    N['fuori dai dieci: MBNL2 (DESeq2), minimo dei quattro'] = (float(I.MBNL2_deseq.min()), min(PAPER_MBNL2.values()), 2); N['fuori dai dieci: MBNL2 (DESeq2), massimo'] = (float(I.MBNL2_deseq.max()), max(PAPER_MBNL2.values()), 2)
    su = I.MBNL1_deseq[I.MBNL1_deseq > 0]; N['fuori dai dieci: MBNL1 (DESeq2), minimo dei tre che aumentano'] = (float(su.min()), 0.45, 2); N['fuori dai dieci: MBNL1 (DESeq2), massimo'] = (float(su.max()), 0.75, 2)
    D = pd.concat([pd.read_csv(BASE + f'{c}/deseq.tsv', sep='\t') for c in ('study2025', 'study2024')]); D = D[D.linea.isin(I.index)]
    N['fuori dai dieci: MBNL2 con padj < 0,05'] = (int((D[D.gene == 'MBNL2'].padj < .05).sum()), 4, 0)
    N['fuori dai dieci: MBNL1 aumenta (log2FC > 0 e padj < 0,05)'] = (int(((D[D.gene == 'MBNL1'].padj < .05) & (D[D.gene == 'MBNL1'].log2FC > 0)).sum()), PAPER_MBNL1_SU, 0)
    e = json.load(open(BASE + 'ew_result_dedup.json')); c14 = pd.DataFrame(e['tabella'])
    m = c14.loc[c14.S.abs().idxmin()]; N['fra i 14: lo spostamento piu\' piccolo e\' di CHLA10'] = ('CHLA10' in str(m.to_dict()), True, None); N['fra i 14: S di CHLA10'] = (float(m.S), -0.12, 2)
    N['corse di GSE293629 gia\' presenti in SRP300739'] = (g(R('study2025/result.log', 'doppioni'), r': ([0-9]+) corse', int), 12, 0)
    # (b) doses at 24 hours and newly made RNA
    P = {l.split()[0]: [float(x) for x in l.split()[1:]] for l in T('results/degron_dose_24h.log').split('per confronto, MBNL2')[1].split(chr(10))[2:] if l.strip()}
    N['dose di meta\' risposta, MBNL2, minimo (nM)'] = (min(P['MBNL2'][-2:]), 2.4, 1); N['dose di meta\' risposta, MBNL2, massimo'] = (max(P['MBNL2'][-2:]), 6.2, 1)
    b = P['NR0B1'][-2:] + P['NKX2-2'][-2:]; N['dose di meta\' risposta, NR0B1 e NKX2-2, minimo'] = (min(b), 2.5, 1); N['dose di meta\' risposta, NR0B1 e NKX2-2, massimo'] = (max(b), 4.8, 1)
    r = R('results/slam.log', '  MBNL2: letture'); N['RNA appena prodotto: posizione di MBNL2 fra i geni (percentile)'] = (g(r, r'percentile a 150 nM ([0-9]+)', int), 89, 0)
    N['RNA appena prodotto: MBNL2 contro la dose (rho)'] = (g(r, r'Spearman dose ([-+0-9.]+)'), 0.94, 2)
    N['RNA appena prodotto: geni misurabili'] = (g(T('results/slam.log'), r'alla dose 0\): ([0-9]+)', int), 11759, 0)
    N['RNA appena prodotto: bersagli della fusione in calo (validita\')'] = ('-> PASSA' in R('results/slam.log', "VALIDITA'"), True, None)
    # (c) H3K27ac at the start of MBNL2, A673 cells
    r = [l for l in T('results/hdac.log').split('  MBNL2          LSD1')[1].split(chr(10)) if 'H3K27ac accesa' in l][0]
    N['H3K27ac all\'inizio di MBNL2: fusione spenta (log2)'] = (g(r, r'aumento ([-+0-9.]+)'), 0.50, 2); N['H3K27ac: fra i promotori con l\'aumento piu\' forte (%)'] = (g(r, r'nel ([0-9]+)% piu', int), 9, 0)
    N['H3K27ac: fusione reintrodotta (log2)'] = (g(r, r'ritorno ([-+0-9.]+)'), -0.46, 2); N['H3K27ac: promotori misurati'] = (g(T('results/hdac.log'), r'promotori \(A\): ([0-9]+)', int), 6688, 0)
    v = F('results/hdac.log', 'mediane', 0); N['S3 H3K27ac: geni repressi dalla fusione'] = (v[0], 0.57, 2); N['S3 H3K27ac: geni che non cambiano'] = (v[1], -0.03, 2)
    v = F('results/hdac.log', 'mediane', 1); N['S3 LSD1: geni repressi dalla fusione'] = (v[0], 0.36, 2); N['S3 LSD1: geni che non cambiano'] = (v[1], -0.09, 2)
    v = F('results/hdac.log', 'geni spenti dalla fusione 2 su'); N['S3 NuRD con FLI1: geni repressi (%)'] = (v[0], 0.8, 1); N['S3 NuRD con FLI1: geni che non cambiano (%)'] = (v[1], 0.8, 1)
    # (d) binding of the fusion to DNA
    r = R('results/promoter_binding.log', 'linee con attacco sopra soglia'); N['inizio di MBNL2: linee con il legame sopra soglia'] = (g(r, r': ([0-9]+) su', int), 1, 0); N['inizio di MBNL2: linee'] = (g(r, r'su ([0-9]+) \|', int), 18, 0)
    N['S3 inizio di MBNL2: controllo positivo su NR0B1 (rho)'] = (g(R('results/promoter_binding.log', 'CONTROLLO POSITIVO'), r'calo di NR0B1 ([-+0-9.]+)'), 0.20, 2)
    r = R('results/sites.log', 'severo chr3:151969600'); N['dentro MBNL1: il sito legato e\' una ripetizione GGAA'] = ('| ripetuto' in r, True, None)
    N['dentro MBNL1: il segnale scende con la fusione spenta (meno di un decimo)'] = (g(r, r'shFLI1 ([0-9.]+)') < g(r, r'shGFP ([0-9.]+)') / 10, True, None)
    N['S3 siti: MBNL2 senza picchi forti dipendenti dalla fusione'] = ('severo' not in T('results/sites.log').split('\nMBNL2 chr13')[1].split('CONFRONTO')[0], True, None)
    N['S3 siti: sito ETS singolo, geni repressi dalla fusione (%)'] = (F('results/sites.log', 'spenti dalla fusione (mediana')[0], 23.5, 1); N['S3 siti: geni che non cambiano (%)'] = (F('results/sites.log', 'non cambiano (|')[0], 31.6, 1)
    # (e) new rows of Table S3: search for an intermediate factor
    t = T('results/promoter_binders.log'); N['S3 ReMap: proteine all\'inizio di MBNL2 attivate dalla fusione'] = (g(t, r'al promotore di MBNL2 ([0-9]+) \(quota', int), 4, 0)
    r = R('results/promoter_binders.log', 'promotori di controllo, tutti'); N['S3 ReMap: promotori di controllo, mediana'] = (g(r, r'mediana ([0-9]+)', int), 2, 0); N['S3 ReMap: 95 percentile'] = (g(r, r'95 percentile ([0-9]+)', int), 5, 0)
    N['S3 ReMap: nessuna verificabile con uno spegnimento'] = ('FORTE' not in t.split('CANDIDATI')[1], True, None)
    r = R('pax7_ikzf2/result.log', '  IKZF2: confronti validi'); N['S3 IKZF2: spegnimenti validi'] = (g(r, r'validi ([0-9]+)', int), 0, 0); N['S3 IKZF2: esperimenti'] = (g(r, r'non validi ([0-9]+)', int), 3, 0)
    N['S3 PAX7 (A549): MBNL2'] = (g(R('pax7_ikzf2/result.log', '  PAX7: confronti validi'), r'MBNL2 nei validi ([-+0-9.]+)'), 0.34, 2)
    N['S3 IKZF2 in EW-1: nessun picco all\'inizio di MBNL2 e di MBNL1'] = (all('entro 1 kb False' in R('pax7_ikzf2/result.log', f'  {x} (chr')for x in ('MBNL2', 'MBNL1')), True, None)
    t = T('screens/coexpression_result.log'); N['S3 rete in coltura: fattori legati a MBNL2'] = (g(t, r'fattori con MBNL2 fra i bersagli ([0-9]+)', int), 7, 0); N['S3 rete in coltura: fattori legati a MBNL1'] = (g(t, r'fattori con MBNL1 fra i bersagli ([0-9]+)', int), 9, 0)
    N['S3 rete in coltura: nessuno con verso negativo'] = (g(t, r'MBNL2 fra i bersagli [0-9]+, con verso negativo ([0-9]+)', int) + g(t, r'MBNL1 fra i bersagli [0-9]+, con verso negativo ([0-9]+)', int), 0, 0)
    p = T('screens/coexpression_prep.log') if os.path.exists(BASE + 'screens/coexpression_prep.log') else ''
    if p: N['S3 rete in coltura: campioni'] = (g(p, r'campioni ([0-9]+)', int), 492, 0); N['S3 rete in coltura: studi'] = (g(p, r'studi ([0-9]+)', int), 42, 0)
    N['S3 dosi: fattori di trascrizione che scendono'] = (g(R('results/degron_dose_24h.log', 'fattori di trascrizione che scendono'), r'cloni: ([0-9]+)', int), 35, 0)
    r = R('results/degron_dose_24h.log', '(2) candidati'); N['S3 dosi: scendono prima di MBNL2'] = (g(r, r'cloni\): ([0-9]+)', int), 1, 0); N['S3 dosi: a caso, mediana'] = (g(r, r'mediana ([0-9]+)', int), 1, 0); N['S3 dosi: a caso, 95 percentile'] = (g(r, r'95 percentile ([0-9]+)', int), 9, 0)
    c = T('results/cutrun.log').split("(0) VALIDITA'")[1]; fr = [float(l.split()[8]) for l in c.split(chr(10)) if l.startswith('chrX')]
    N['S3 legame alle dosi: siti vicino a NR0B1 che perdono il segnale'] = (sum(x <= .25 for x in fr), 0, 0); N['S3 legame alle dosi: segnale rimasto, minimo (%)'] = (round(100 * min(fr)), 49, 0)
    v = [int(x) for x in re.findall(r'\(([0-9]+)%\)', R('results/cutrun.log', 'geni accesi con un sito che si stacca entro 50 kb'))]; N['S3 legame alle dosi: geni attivati con un sito che si stacca (%)'] = (v[0], 7, 0); N['S3 legame alle dosi: geni che non cambiano (%)'] = (v[1], 7, 0)
    return N
# values written in the paper for the four experiments of the two studies not included in the ten (text and Table S2)
PAPER_S = {'EW8': -0.70, 'TC71': -0.49, 'RD-ES': -0.30, 'CHLA-10': -0.04}
PAPER_SMED = -0.40; PAPER_RIDOTTO = 4
PAPER_NEG = 4; PAPER_VALIDI = 4; PAPER_MBNL1_SU = 3
PAPER_MBNL2 = {'CHLA-10': 0.77, 'RD-ES': 2.69}          # endpoints of the interval written in the text (the other two lie in between)
PAPER_MBNL1 = {'RD-ES': 0.45, 'EW8': 0.75, 'CHLA-10': -0.10}
