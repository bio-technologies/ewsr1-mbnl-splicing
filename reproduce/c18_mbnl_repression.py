# Block 18 (version 9 of the manuscript): fourth result. EWSR1 fusions repress the MBNL genes: DESeq2 in the 28 experiments in culture,
# atlas of 16 Ewing lines, degradable fusion protein (24 hours), co-expression networks (corto) and master regulator analysis,
# fraction of the shift explained by the amount of MBNL1, link with MBNL1 in the other fusions. Uses the results of c02, c04, c05.
import os, re, numpy as np, pandas as pd
from scipy.stats import spearmanr
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: EWSR1 fusions repress the MBNL genes (uses c02, c04, c05)'
DATI = ('ARCHS4 v2.6 (counts of the 28 experiments in culture); GEO GSE176190 (atlas of 16 cell lines), GSE291060 (degradable fusion); ICGC BOCA-FR (57 Ewing '
        'sarcoma tumors, counts) and GEO GSE264741 (57 DSRCT tumors, counts of the authors) for the networks')
COMANDI = ['Rscript deseq2_corto_master_regulators.R > master_regulators/runs.out']        # writes master_regulators/result.log and master_regulators/mra_*.tsv; the networks are in master_regulators/rete_*.rds (if missing they are rebuilt, seed 1)
NUM = '[-+]?[0-9]+[.][0-9]+'
def T(f): return open(BASE + f, encoding='utf-8', errors='replace').read()
def R(f, chiave, n=0): return [l for l in T(f).split(chr(10)) if chiave in l][n]
def F(f, chiave, n=0): return [float(x) for x in re.findall(NUM, R(f, chiave, n))]
def gs1(gene, gruppo):
    r = R('master_regulators/result.log', f'{gene}  {gruppo}:'); g = lambda k: re.search(k + r'\s*([-+0-9.]+)', r).group(1)
    return int(g('confronti')), int(g('verso atteso')), int(g('padj<0.05:')), float(g('log2FC mediano'))
def gs2(gruppo, gene):
    b = T('master_regulators/result.log').split(gruppo)[1]; r = [l for l in b.split(chr(10)) if l.strip().startswith(gene + ' ')][0]; m = re.search(r'posizione ([0-9]+) su ([0-9]+)', r)
    return int(m.group(1)), int(m.group(2))
def numeri():
    N = {}
    n, v, p, l = gs1('MBNL2', 'Ewing spento'); N['DESeq2, Ewing: esperimenti'] = (n, 14, 0); N['MBNL2 su in'] = (v, 14, 0); N['MBNL2 su con padj<0,05'] = (p, 12, 0); N['MBNL2 Log2FC mediano'] = (l, 1.35, 2)
    n, v, p, l = gs1('MBNL2', 'DSRCT spento'); N['DESeq2, DSRCT: esperimenti'] = (n, 8, 0); N['DSRCT: MBNL2 su in'] = (v, 8, 0); N['DSRCT: MBNL2 su con padj<0,05'] = (p, 7, 0); N['DSRCT: MBNL2 Log2FC mediano'] = (l, 1.07, 2)
    n, v, p, l = gs1('MBNL2', 'DSRCT acceso'); N['accensioni: esperimenti'] = (n, 6, 0); N['accensioni: MBNL2 giu\' in'] = (v, 6, 0); N['accensioni: MBNL2 Log2FC mediano'] = (l, -1.32, 2)
    N['Ewing: MBNL1 Log2FC mediano'] = (gs1('MBNL1', 'Ewing spento')[3], 0.54, 2); N['DSRCT: MBNL1 Log2FC mediano'] = (gs1('MBNL1', 'DSRCT spento')[3], 0.68, 2)
    r = R('escla/result.log', 'MBNL2: sale in'); N['atlante: MBNL2 su in'] = (int(re.search(r'sale in ([0-9]+)', r).group(1)), 15, 0); N['atlante: linee'] = (int(re.search(r'su ([0-9]+)', r).group(1)), 16, 0)
    N['atlante: MBNL1 su in'] = (int(re.search(r'sale in ([0-9]+)', R('escla/result.log', 'MBNL1: sale in')).group(1)), 3, 0)
    d = {k: float(x) for k, x in re.findall(r"^(A2\.2|B3\.1) 24h lavaggio0 \{'MBNL2_150': ([-0-9.]+)", T('degron/result.log'), re.M)}
    N['24 ore: MBNL2, volte (clone A2.2, circa cinque)'] = (2 ** d['A2.2'], 5, 0); N['24 ore: MBNL2, volte (clone B3.1, circa tre)'] = (2 ** d['B3.1'], 3, 0)
    # networks (corto) and master regulators
    col = lambda f: len(pd.read_csv(BASE + f, sep='\t', index_col=0, nrows=1).columns)       # tumors on which the networks are built
    N['reti: tumori di Ewing'] = (col('master_regulators/icgc_counts.tsv.gz'), 57, 0); N['reti: tumori DSRCT'] = (col('master_regulators/dsrct_tum_counts.tsv.gz'), 57, 0)
    a = gs2('DSRCT, fusione spento', 'MBNL1'); b = gs2('DSRCT, fusione spento', 'MBNL2'); N['DSRCT spento: posizione di MBNL1'] = (a[0], 1, 0); N['DSRCT spento: posizione di MBNL2'] = (b[0], 2, 0); N['DSRCT: regolatori'] = (a[1], 422, 0)
    a = gs2('Ewing, fusione spento', 'MBNL1'); N['Ewing spento: posizione di MBNL1'] = (a[0], 4, 0); N['Ewing: regolatori'] = (a[1], 414, 0); N['piu\' di 400 regolatori'] = (min(a[1], 422) > 400, True, None)
    a = gs2('DSRCT, fusione acceso', 'MBNL1'); b = gs2('DSRCT, fusione acceso', 'MBNL2'); N['accesa: MBNL1 e MBNL2 le due piu\' represse'] = (sorted([a[0], b[0]]) == [a[1] - 1, a[1]], True, None)
    # fraction explained by the amount of MBNL1 (calibration_explained_fraction.py, calibration_second_panel.py: block c02)
    r = R('results/second_panel.log', '  DSRCT: S pannello'); N['DSRCT: quota spiegata, 32 esoni (%)'] = (100 * float(re.search(r'quota con i 32 esoni ([0-9.]+)', r).group(1)), 85, 0)
    N['DSRCT: quota spiegata, secondo insieme (%)'] = (100 * float(re.search(r'quota con i 55 ([0-9.]+)', r).group(1)), 60, 0)
    r = R('results/second_panel.log', '  Ewing: S pannello'); N['Ewing: quota spiegata, 32 esoni (%)'] = (100 * float(re.search(r'quota con i 32 esoni ([0-9.]+)', r).group(1)), 28, 0)
    N['Ewing: quota spiegata, secondo insieme (%)'] = (100 * float(re.search(r'quota con i 55 ([0-9.]+)', r).group(1)), 27, 0)
    N['secondo insieme: esoni'] = (int(re.search(r'secondo pannello: ([0-9]+) esoni', T('results/second_panel.log')).group(1)), 55, 0)
    M = pd.read_csv(BASE + 'other_fusions/mbnl.csv').dropna(subset=['S', 'MBNL1', 'MBNL2', 'div']); N['altre fusioni: S contro MBNL1, rho'] = (spearmanr(M.S, M.MBNL1)[0], -0.75, 2); N['altre fusioni: esperimenti'] = (len(M), 19, 0)
    return N
