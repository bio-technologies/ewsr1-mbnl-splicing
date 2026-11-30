import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# MBNL1 and MBNL2 compared: are they paralogs? how similar are they? in which tissues are they expressed? and in the cells of the paper?
# Sources (responses saved in mbnl12/, re-downloaded only if missing):
#   Ensembl REST, "paralogues" homologs of the human gene MBNL1                  -> mbnl12/ensembl_paraloghi_MBNL1.json
#   UniProt, canonical proteins Q9NR56 (MBNL1) and Q5VZF2 (MBNL2), sequence and domains -> mbnl12/uniprot_<codice>.fasta and .json
#   GTEx version 8, median TPM per tissue                                          -> mbnl12/gtex_genes.json, mbnl12/gtex_mediane.json
#   controls (fusion active) of the 14 Ewing experiments and of the 8 DSRCT ones   -> ewing14/result_comparisons.csv, dsrct/mbnl.csv
# usage: python mbnl1_mbnl2_comparison.py > mbnl12/result.log
import sys, json, subprocess, numpy as np, pandas as pd
from scipy.stats import spearmanr
from Bio import Align
from Bio.Align import substitution_matrices
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + 'mbnl12/'; _os.makedirs(D, exist_ok=True)
FONTI = {
 'ensembl_paraloghi_MBNL1.json': 'https://rest.ensembl.org/homology/symbol/human/MBNL1?type=paralogues;sequence=none;content-type=application/json',
 'uniprot_Q9NR56.fasta': 'https://rest.uniprot.org/uniprotkb/Q9NR56.fasta', 'uniprot_Q5VZF2.fasta': 'https://rest.uniprot.org/uniprotkb/Q5VZF2.fasta',
 'uniprot_Q9NR56.json': 'https://rest.uniprot.org/uniprotkb/Q9NR56.json', 'uniprot_Q5VZF2.json': 'https://rest.uniprot.org/uniprotkb/Q5VZF2.json',
 'gtex_genes.json': 'https://gtexportal.org/api/v2/reference/gene?geneId=MBNL1&geneId=MBNL2&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38&page=0&itemsPerPage=250',
 'gtex_mediane.json': 'https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000152601.17&gencodeId=ENSG00000139793.18&datasetId=gtex_v8&page=0&itemsPerPage=250',
 'ensembl_versione.json': 'https://rest.ensembl.org/info/data/?content-type=application/json',
}
for f, u in FONTI.items():
    if not _os.path.exists(D + f): subprocess.run(['curl', '-s', '-m', '90', '-A', 'generic-research-client', u, '-o', D + f], check=True)

print('1. PARALOGHI E SOMIGLIANZA DI SEQUENZA')
print('  versioni: Ensembl', json.load(open(D + 'ensembl_versione.json'))['releases'][0], '| UniProt, versione della sequenza:',
      ', '.join('%s %d (dal %s)' % (k, json.load(open(D + 'uniprot_%s.json' % k))['entryAudit']['sequenceVersion'],
                                    json.load(open(D + 'uniprot_%s.json' % k))['entryAudit']['lastSequenceUpdateDate']) for k in ('Q9NR56', 'Q5VZF2')))
NOME ={'ENSG00000139793': 'MBNL2', 'ENSG00000076770': 'MBNL3', 'ENSG00000152601': 'MBNL1'}
for h in json.load(open(D + 'ensembl_paraloghi_MBNL1.json'))['data'][0]['homologies']:
    t = h['target']['id']
    print('  Ensembl: paralogo di MBNL1 %s (%s) | duplicazione a livello di %s | aminoacidi identici: %.1f%% di MBNL1, %.1f%% dell\'altro | proteine %s e %s'
          % (NOME.get(t, t), t, h['taxonomy_level'], h['source']['perc_id'], h['target']['perc_id'], h['source']['protein_id'], h['target']['protein_id']))

def seq(f): return ''.join(l.strip() for l in open(D + f) if not l.startswith('>'))
a, b = seq('uniprot_Q9NR56.fasta'), seq('uniprot_Q5VZF2.fasta')
al = Align.PairwiseAligner(); al.mode = 'global'; al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -10; al.extend_gap_score = -0.5
A = al.align(a, b)[0]; col = []                                   # alignment columns: (position in MBNL1, position in MBNL2), -1 = gap
ia = ib = 0
for (s1, e1), (s2, e2) in zip(*A.aligned):
    while ia < s1: col.append((ia, -1)); ia += 1
    while ib < s2: col.append((-1, ib)); ib += 1
    for k in range(e1 - s1): col.append((s1 + k, s2 + k))
    ia, ib = e1, e2
while ia < len(a): col.append((ia, -1)); ia += 1
while ib < len(b): col.append((-1, ib)); ib += 1
ug = sum(1 for i, j in col if i >= 0 and j >= 0 and a[i] == b[j]); app = sum(1 for i, j in col if i >= 0 and j >= 0)
print('  UniProt, allineamento globale (BLOSUM62, apertura -10, estensione -0,5): MBNL1 %d aminoacidi, MBNL2 %d' % (len(a), len(b)))
print('  identici %d | su posizioni allineate %d: %.1f%% | su tutte le colonne %d: %.1f%% | sulla proteina più corta: %.1f%%'
      % (ug, app, 100 * ug / app, len(col), 100 * ug / len(col), 100 * ug / min(len(a), len(b))))
zf = {k: [(f['location']['start']['value'], f['location']['end']['value'], f.get('description', '')) for f in json.load(open(D + 'uniprot_%s.json' % k))['features'] if f['type'] == 'Zinc finger']
      for k in ('Q9NR56', 'Q5VZF2')}
print('  dita di zinco annotate (UniProt): MBNL1', [(x, y) for x, y, _ in zf['Q9NR56']], '| MBNL2', [(x, y) for x, y, _ in zf['Q5VZF2']])
tot_u = tot_n = 0
for x, y, d in zf['Q9NR56']:
    cc = [(i, j) for i, j in col if x - 1 <= i <= y - 1]; u = sum(1 for i, j in cc if j >= 0 and a[i] == b[j]); tot_u += u; tot_n += len(cc)
    print('   %s (MBNL1 %d-%d): identici %d su %d' % (d, x, y, u, len(cc)))
print('  dentro le quattro dita di zinco: identici %d su %d = %.1f%%' % (tot_u, tot_n, 100 * tot_u / tot_n))
fuori = [(i, j) for i, j in col if i >= 0 and not any(x - 1 <= i <= y - 1 for x, y, _ in zf['Q9NR56'])]
uf = sum(1 for i, j in fuori if j >= 0 and a[i] == b[j]); print('  fuori dalle dita di zinco (posizioni di MBNL1): identici %d su %d = %.1f%%' % (uf, len(fuori), 100 * uf / len(fuori)))

print('\n2. TESSUTI UMANI (GTEx versione 8, mediana dei TPM)')
g = pd.DataFrame(json.load(open(D + 'gtex_mediane.json'))['data']).pivot(index='tissueSiteDetailId', columns='geneSymbol', values='median')
g['rapporto'] = g.MBNL1 / g.MBNL2
print('  tessuti:', len(g), '| MBNL1: mediana fra i tessuti %.0f TPM, minimo %.0f (%s), massimo %.0f (%s) | tessuti sopra 10 TPM: %d'
      % (g.MBNL1.median(), g.MBNL1.min(), g.MBNL1.idxmin(), g.MBNL1.max(), g.MBNL1.idxmax(), (g.MBNL1 > 10).sum()))
print('               | MBNL2: mediana fra i tessuti %.0f TPM, minimo %.0f (%s), massimo %.0f (%s) | tessuti sopra 10 TPM: %d'
      % (g.MBNL2.median(), g.MBNL2.min(), g.MBNL2.idxmin(), g.MBNL2.max(), g.MBNL2.idxmax(), (g.MBNL2 > 10).sum()))
print('  rapporto MBNL1/MBNL2: mediana %.1f | tessuti in cui MBNL1 supera MBNL2: %d su %d | Spearman fra i due geni, tra tessuti: %.2f'
      % (g.rapporto.median(), (g.rapporto > 1).sum(), len(g), spearmanr(g.MBNL1, g.MBNL2)[0]))
cerv = g[g.index.str.startswith('Brain_')]; altri = g[~g.index.str.startswith('Brain_') & ~g.index.str.startswith('Cells_')]
print('  cervello (%d regioni): MBNL1 mediana %.0f, MBNL2 mediana %.0f, rapporto mediano %.1f | regioni con MBNL2 sopra MBNL1: %d'
      % (len(cerv), cerv.MBNL1.median(), cerv.MBNL2.median(), cerv.rapporto.median(), (cerv.rapporto < 1).sum()))
print('  sistema nervoso centrale: le %d regioni sono %d del cervello più il midollo spinale | mediane esatte: MBNL1 %.1f, MBNL2 %.1f TPM'
      % (len(cerv), (~cerv.index.str.contains('Spinal_cord')).sum(), cerv.MBNL1.median(), cerv.MBNL2.median()))
print('  tessuti a 10 TPM o meno: MBNL1', ', '.join(g.index[g.MBNL1 <= 10]) or 'nessuno', '| MBNL2', ', '.join(g.index[g.MBNL2 <= 10]) or 'nessuno')
print('  altri tessuti, esclusi sistema nervoso centrale e le 2 colture di cellule: %d | MBNL1 sopra MBNL2 in %d | MBNL2 sopra MBNL1 in %d'
      % (len(altri), (altri.rapporto > 1).sum(), (altri.rapporto < 1).sum()))
print('  altri tessuti (%d): MBNL1 mediana %.0f, MBNL2 mediana %.0f, rapporto mediano %.1f | tessuti con MBNL2 sopra MBNL1: %s'
      % (len(altri), altri.MBNL1.median(), altri.MBNL2.median(), altri.rapporto.median(), ', '.join(altri.index[altri.rapporto < 1]) or 'nessuno'))
for t in ('Muscle_Skeletal', 'Heart_Left_Ventricle', 'Brain_Cortex', 'Brain_Cerebellum', 'Whole_Blood', 'Liver', 'Cells_Cultured_fibroblasts'):
    print('   %-28s MBNL1 %6.1f  MBNL2 %6.1f  rapporto %4.1f' % (t, g.MBNL1[t], g.MBNL2[t], g.rapporto[t]))
print('  i 5 tessuti con il rapporto più alto:', ', '.join('%s %.1f' % (t, v) for t, v in g.rapporto.sort_values(ascending=False).head(5).items()))
print('  i 5 tessuti con il rapporto più basso:', ', '.join('%s %.1f' % (t, v) for t, v in g.rapporto.sort_values().head(5).items()))
print('  posto per MBNL1 fra i %d tessuti: muscolo scheletrico %d° | per MBNL2: corteccia cerebrale %d°'
      % (len(g), int(g.MBNL1.rank(ascending=False)['Muscle_Skeletal']), int(g.MBNL2.rank(ascending=False)['Brain_Cortex'])))
g.round(3).to_csv(D + 'gtex_tessuti.csv')

print('\n3. NELLE CELLULE DEL PAPER (fusione attiva: controlli degli esperimenti; conteggi per milione, mediana fra esperimenti)')
e = pd.read_csv(RADICE + 'ewing14/result_comparisons.csv'); d = pd.read_csv(RADICE + 'dsrct/mbnl.csv'); d = d[d.tipo == 'perdita']
for nome, t in (('sarcoma di Ewing', e), ('DSRCT', d)):
    r = t.cpm_MBNL1 / t.cpm_MBNL2
    print('  %s (%d esperimenti): MBNL1 %.0f, MBNL2 %.0f | rapporto MBNL1/MBNL2: mediana %.1f (da %.1f a %.1f) | MBNL1 sopra MBNL2 in %d su %d'
          % (nome, len(t), t.cpm_MBNL1.median(), t.cpm_MBNL2.median(), r.median(), r.min(), r.max(), (r > 1).sum(), len(t)))

print('\n4. NUMERI ESATTI (per il controllo di ripetibilità, reproduce/c24_mbnl1_mbnl2.py)')
hh = {NOME.get(h['target']['id'], h['target']['id']): h for h in json.load(open(D + 'ensembl_paraloghi_MBNL1.json'))['data'][0]['homologies']}
num = {
 'ensembl_versione': json.load(open(D + 'ensembl_versione.json'))['releases'][0],
 'ensembl_identici_di_MBNL1': hh['MBNL2']['source']['perc_id'], 'ensembl_identici_di_MBNL2': hh['MBNL2']['target']['perc_id'],
 'lunghezza_MBNL1': len(a), 'lunghezza_MBNL2': len(b), 'identici': ug, 'allineate': app, 'identici_su_allineate': 100 * ug / app,
 'dita_identici': tot_u, 'dita_posizioni': tot_n, 'dita_percento': 100 * tot_u / tot_n, 'fuori_percento': 100 * uf / len(fuori),
 'tessuti': len(g), 'MBNL1_sopra_10': int((g.MBNL1 > 10).sum()), 'MBNL2_sopra_10': int((g.MBNL2 > 10).sum()),
 'snc_siti': len(cerv), 'snc_MBNL2_sopra': int((cerv.rapporto < 1).sum()), 'snc_mediana_MBNL1': cerv.MBNL1.median(), 'snc_mediana_MBNL2': cerv.MBNL2.median(),
 'altri_tessuti': len(altri), 'altri_MBNL1_sopra': int((altri.rapporto > 1).sum()),
 'muscolo_MBNL1': g.MBNL1['Muscle_Skeletal'], 'muscolo_MBNL2': g.MBNL2['Muscle_Skeletal'],
}
for nome, t in (('ewing', e), ('dsrct', d)):
    num[nome + '_esperimenti'] = len(t); num[nome + '_MBNL1'] = t.cpm_MBNL1.median(); num[nome + '_MBNL2'] = t.cpm_MBNL2.median()
    num[nome + '_MBNL1_sopra'] = int((t.cpm_MBNL1 > t.cpm_MBNL2).sum())
for k, v in num.items(): print('  %s = %s' % (k, ('%.4f' % v) if isinstance(v, float) else v))
