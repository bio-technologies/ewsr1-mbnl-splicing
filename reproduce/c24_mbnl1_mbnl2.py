# Block 24 (version 11): MBNL1 and MBNL2 compared (paralogs, sequence similarity, tissues, cells of the study).
import os, re
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: MBNL1 and MBNL2 compared (Introduction, Results 3.4, Note S5)'
DATI = ('Public responses saved in mbnl12/ (fetched again only if missing): Ensembl REST release 116 (paralogs of MBNL1); UniProt Q9NR56 and Q5VZF2 (canonical '
        'sequences and domains); GTEx version 8 (median TPM per tissue). Cells of the study: ewing14/result_comparisons.csv and dsrct/mbnl.csv (blocks c01 and '
        'c05)')
COMANDI = ['python mbnl1_mbnl2_comparison.py > mbnl12/result.log']
def numeri():
    t = open(BASE + 'mbnl12/result.log', encoding='utf-8').read().split('4. NUMERI ESATTI')[1]
    v = {m.group(1): float(m.group(2)) for m in re.finditer(r'^\s+(\w+) = ([-0-9.]+)\s*$', t, re.M)}
    N = {}
    N['Ensembl, versione'] = (v['ensembl_versione'], 116, 0)
    N['Ensembl: aminoacidi identici, % di MBNL1'] = (v['ensembl_identici_di_MBNL1'], 66.8, 1)
    N['Ensembl: aminoacidi identici, % di MBNL2'] = (v['ensembl_identici_di_MBNL2'], 65.2, 1)
    N['"circa due terzi": la misura Ensembl sta fra 60 e 72 %'] = (int(60 < v['ensembl_identici_di_MBNL2'] <= v['ensembl_identici_di_MBNL1'] < 72), 1, 0)
    N['UniProt: lunghezza di MBNL1'] = (v['lunghezza_MBNL1'], 388, 0); N['UniProt: lunghezza di MBNL2'] = (v['lunghezza_MBNL2'], 373, 0)
    N['allineamento: aminoacidi identici'] = (v['identici'], 252, 0); N['allineamento: posizioni allineate'] = (v['allineate'], 355, 0)
    N['allineamento: identici su allineate, %'] = (v['identici_su_allineate'], 71, 0)
    N['dita di zinco: identici'] = (v['dita_identici'], 102, 0); N['dita di zinco: posizioni'] = (v['dita_posizioni'], 112, 0)
    N['dita di zinco: %'] = (v['dita_percento'], 91, 0); N['fuori dalle dita di zinco: %'] = (v['fuori_percento'], 54, 0)
    N['GTEx: tessuti'] = (v['tessuti'], 54, 0); N['GTEx: MBNL1 sopra 10 TPM'] = (v['MBNL1_sopra_10'], 53, 0); N['GTEx: MBNL2 sopra 10 TPM'] = (v['MBNL2_sopra_10'], 52, 0)
    N['sistema nervoso centrale: siti'] = (v['snc_siti'], 13, 0); N['sistema nervoso centrale: siti con MBNL2 sopra MBNL1'] = (v['snc_MBNL2_sopra'], 13, 0)
    N['sistema nervoso centrale: mediana MBNL2, TPM'] = (v['snc_mediana_MBNL2'], 33, 0); N['sistema nervoso centrale: mediana MBNL1, TPM'] = (v['snc_mediana_MBNL1'], 14, 0)
    N['altri tessuti'] = (v['altri_tessuti'], 39, 0); N['altri tessuti con MBNL1 sopra MBNL2'] = (v['altri_MBNL1_sopra'], 30, 0)
    N['"nella maggior parte degli altri tessuti": più della metà'] = (int(v['altri_MBNL1_sopra'] > v['altri_tessuti'] / 2), 1, 0)
    N['muscolo scheletrico: MBNL1, TPM'] = (v['muscolo_MBNL1'], 75, 0); N['muscolo scheletrico: MBNL2, TPM'] = (v['muscolo_MBNL2'], 28, 0)
    N['Ewing: esperimenti'] = (v['ewing_esperimenti'], 14, 0); N['Ewing: MBNL1, conteggi per milione'] = (v['ewing_MBNL1'], 111, 0)
    N['Ewing: MBNL2, conteggi per milione'] = (v['ewing_MBNL2'], 16, 0); N['Ewing: esperimenti con MBNL1 sopra MBNL2'] = (v['ewing_MBNL1_sopra'], 14, 0)
    N['DSRCT: esperimenti'] = (v['dsrct_esperimenti'], 8, 0); N['DSRCT: MBNL1, conteggi per milione'] = (v['dsrct_MBNL1'], 99, 0)
    N['DSRCT: MBNL2, conteggi per milione'] = (v['dsrct_MBNL2'], 32, 0); N['DSRCT: esperimenti con MBNL1 sopra MBNL2'] = (v['dsrct_MBNL1_sopra'], 7, 0)
    return N
