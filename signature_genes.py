import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Gene name of each of the 32 panel exons (panel table in the supplementary tables; check "at most two
# exons per gene" of block reproduce/c16). The gene is that of the UCSC RefSeq Select transcript (hg38, logan_snp/ncbiRefSeqSelect.txt.gz)
# that contains the exon, on the same strand. Rebuilds panel_genes.csv (previously built on 21/11/2026 with an unsaved command).
# usage: python signature_genes.py
import gzip, pandas as pd
PAN = pd.read_csv(RADICE + 'signature_panel.csv')
C = ['bin', 'name', 'chrom', 'strand', 'txStart', 'txEnd', 'cdsStart', 'cdsEnd', 'exonCount', 'exonStarts', 'exonEnds', 'score', 'name2']
R = pd.read_csv(RADICE + 'logan_snp/ncbiRefSeqSelect.txt.gz', sep='\t', header=None, usecols=range(13), names=C)
out = []
for x in PAN.itertuples():
    t = R[(R.chrom == x.chr) & (R.strand == x.strand) & (R.txStart < x.c) & (R.txEnd > x.b)]
    g = sorted(set(t.name2))
    out.append((g[0] if len(g) == 1 else ('?' if not g else '/'.join(g)), x.chr, x.b, x.c, x.segno))
T = pd.DataFrame(out, columns=['gene', 'chr', 'b', 'c', 'segno'])
T.to_csv(RADICE + 'panel_genes.csv', index=False)
print(T.gene.value_counts().max(), 'esoni al massimo per gene |', (T.gene == '?').sum(), 'senza gene |', T.gene.str.contains('/').sum(), 'con piu\' geni')
