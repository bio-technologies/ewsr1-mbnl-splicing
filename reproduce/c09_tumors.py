# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'In tumors the signature follows MBNL1: DSRCT patient tumors, sarcomas grown in mice, TCGA and cell lines, Ewing sarcoma biopsies; survival in the TCGA sarcomas'
MISURE = ['python logan_psi.py SRR28789137 SRR28789138 SRR28789139 SRR28789140 SRR28789141 SRR28789142 SRR28789143 SRR28789144 SRR28789145 SRR28789146 SRR28789147 '
 'SRR28789148 SRR28789149 SRR28789150 SRR28789151 SRR28789152 SRR28789153 SRR28789154 SRR28789155 SRR28789156 SRR28789157 SRR28789158 SRR28789159 SRR28789160 '
 'SRR28789161 SRR28789162 SRR28789163 SRR28789164 SRR28789165 SRR28789166 SRR28789167 SRR28789168 SRR28789169 SRR28789170 SRR28789171 SRR28789172 SRR28789173 '
 'SRR28789174 SRR28789175 SRR28789176 SRR28789177 SRR28789178 SRR28789179 SRR28789180 SRR28789181 SRR28789182 SRR28789183 SRR28789184 SRR28789185 SRR28789186 '
 'SRR28789187 SRR28789188 SRR28789189 SRR28789190 SRR28789191 SRR28789192 SRR28789193 SRR28789194 SRR28789195 SRR28789196 SRR28789197 SRR28789198 SRR28789199 '
 'SRR28789200 SRR28789201 SRR28789202 SRR28789203 SRR28789204 SRR28789205 SRR28789206 SRR28789207 SRR28789208 SRR28789209 SRR28789210 SRR28789211 SRR28789212 '
 'SRR28789213 SRR28789214 SRR28789215 SRR28789216 SRR28789217 SRR28789218 SRR28789219 SRR28789220 SRR28789221 SRR28789222 SRR28789223 SRR28789224 SRR28789225 '
 'SRR28789226 SRR28789227 SRR28789228 SRR28789229 SRR28789230 SRR28789231 SRR28789232 SRR28789233 SRR28789234 SRR28789235 SRR28789236 SRR28789237 SRR28789238 '
 'SRR28789239 SRR28789240 SRR28789241 SRR28789242 SRR28789243 SRR28789244 SRR28789245 SRR28789246 SRR28789247 SRR28789248 SRR28789249 SRR28789250 SRR28789251 '
 'SRR28789252 SRR28789253 SRR28789254 SRR28789255 SRR28789256 SRR28789257 SRR28789258 SRR28789259 SRR28789260',
 'python logan_events_measure.py',
 'python reads_count_targets.py pdx_tumors/targets.json pdx_tumors/list.tsv 4',
 'python reads_measure_signature.py stjude/psi stjude/reads.tsv 4 1000000000',
 'python reads_measure_signature.py trabectedin_biopsies trabectedin_biopsies/reads.tsv 4 1000000000000']
COMANDI = ['python tcga_sarcoma_prepare.py',
 'python dsrct_tumors_evaluate.py > dsrct_tumors/evaluate.log',
 'python dsrct_gene_ranking.py > dsrct_gene_ranking.log',
 'python ranking_without_mbnl1_exon.py > ranking_without_mbnl1_exon.log',
 'python pdx_gene_ranking.py > stjude/genes.log',
 'python pdx_tumors_evaluate.py > results/pdx_tumors.log',
 'python tcga_ccle_gene_ranking.py > tcga_ccle_gene_ranking.log',
 'python shared_program_tumors.py > test_ins.log',
 'python ewing_biopsies.py piene > results/biopsies.log',
 'python mbnl1_vs_mbnl2_roles.py > results/roles.log',
 'Rscript tcga_sarcoma_survival.R > tcga_sarcoma/result.log']
DATI = ('DSRCT patient tumors, GEO GSE264741: gene counts of the authors (dsrct_tumors/matrix.txt.gz) and the signature in 124 runs measured from the Logan '
        'unitigs (logan/; unitigs in group c09). Sarcomas grown in mice, GEO GSE318841: gene counts (archive GSE318841_RAW.tar, read by the preparation '
        'pdx_counts) and stored measurements made from the ENA reads (stjude/psi/, pdx_tumors/results/; with --from-scratch reads_measure_signature.py and '
        'reads_count_targets.py make them again; read files in group c09). TCGA: junctions from Snaptron tcgav2 (jx_tcga/, samples_tcga.tsv, group snaptron), '
        'expression from UCSC Xena (group espr), clinical table of the sarcomas from the Broad Firehose (group tcga). Cell lines: stored scores '
        '(ccle_scores.csv) and DepMap 24Q4 expression (group espr). Ewing sarcoma biopsies, GEO GSE322664: gene counts of the authors (trab/) and stored '
        'measurements made from the ENA reads (trabectedin_biopsies/; made again in the same way). Gene sets from Enrichr (insiemi/, group annot)')
def numeri(): return {}
