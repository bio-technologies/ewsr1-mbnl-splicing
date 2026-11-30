import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test CRD, second form (rule in the work log, 29/11/2026): sites = authors' FLI1 consensus peaks (GSE291134);
# signal = mean of the bigWig over the site; dose 0 = replicates 5 and 6 (same run as the dose samples). usage: python cutrun_fusion_dose.py -> results/cutrun.log, results/cutrun_sites.csv
import re, sys, glob, struct, numpy as np, pandas as pd, pybigtools
from scipy import stats
from concurrent.futures import ThreadPoolExecutor
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
B = DATI + 'geo/gse291134/'
CHR = [f'chr{i}' for i in range(1, 23)] + ['chrX']
DOSI = [0.0, 1.5, 5.0, 15.0, 50.0, 150.0]; LD = np.log10([0.5, 1.5, 5.0, 15.0, 50.0, 150.0])
if not _os.path.isfile(B + 'picchi/consensus_peaks_FLI1.bigBed'):      # the file with the sites is inside the archive of the authors: it is extracted as it is
    import tarfile; tarfile.open(B + 'GSE291134_consensus_peaks.tar.gz').extract('consensus_peaks_FLI1.bigBed', B + 'picchi', filter='data')
bb = pybigtools.open(B + 'picchi/consensus_peaks_FLI1.bigBed')
S = pd.DataFrame([(c, r[0], r[1]) for c in CHR if c in bb.chroms() for r in bb.records(c)], columns=['c', 's', 'e'])
S['centro'] = (S.s + S.e) // 2; print('siti di consenso FLI1 (cromosomi 1-22 e X):', len(S))
rg = np.random.default_rng(0); L = bb.chroms()
BG = []
while len(BG) < 3000:
    c = rg.choice(CHR); a = int(rg.integers(1_000_000, L[c] - 1_000_000)); s = S[S.c == c]
    if ((s.s - 5000 <= a + 500) & (s.e + 5000 >= a)).any(): continue
    BG.append((c, a, a + 500))
FILES = {}
for f in sorted(glob.glob(B + 'bw/*.bigWig')):
    m = re.search(r'A2\.2_([\d.]+)nM_FLI1_rep(\d)', f); FILES[(float(m[1]), int(m[2]))] = f
def misura(k):
    b = pybigtools.open(FILES[k]); v = np.array([b.values(r.c, int(r.s), int(r.e), bins=1, summary='mean', fillna=0)[0] for r in S.itertuples()])
    g = np.array([b.values(c, a, z, bins=1, summary='mean', fillna=0)[0] for c, a, z in BG]); return k, v, g
with ThreadPoolExecutor(8) as ex: RES = dict((k, (v, g)) for k, v, g in ex.map(misura, list(FILES)))
print('\nsegnale per campione: mediana sui siti | media sul fondo (3.000 finestre lontane dai siti)')
for k in sorted(RES): print(f'   {k[0]:>5g} nM rep{k[1]}: siti {np.median(RES[k][0]):.4f} | fondo {np.mean(RES[k][1]):.5f}')
def media(d, reps=None): return np.mean([RES[k][0] for k in RES if k[0] == d and (reps is None or k[1] in reps)], axis=0)
S['seg0'] = media(0.0, {5, 6}); S['seg0_rep1_4'] = media(0.0, {1, 2, 3, 4})
for d in DOSI[1:]: S[f'seg{d:g}'] = media(d)
for d in DOSI[1:]: S[f'fr{d:g}'] = S[f'seg{d:g}'] / S.seg0
S['stacca'] = S.fr150 <= 0.25
piena = 1 - (S.fr50 + S.fr150) / 2
F = np.column_stack([np.zeros(len(S))] + [((1 - S[f'fr{d:g}']) / piena.replace(0, np.nan)).values for d in DOSI[1:]])
dm = np.full(len(S), np.nan)
for i in range(len(S)):
    f = F[i]; j = np.flatnonzero(f >= 0.5)
    if len(j) == 0 or not np.isfinite(f).all(): continue
    j = j[0]; a, b_ = f[j - 1], f[j]; dm[i] = 10 ** (LD[j - 1] + (0.5 - a) / (b_ - a) * (LD[j] - LD[j - 1])) if b_ > a else 10 ** LD[j]
S['dm'] = dm
print(f'\nsiti che si staccano (frazione a 150 nM <= 0,25): {int(S.stacca.sum())} su {len(S)} ({S.stacca.mean():.0%}) | frazione rimasta a 150 nM: mediana {S.fr150.median():.2f}')
print('   dose di meta\' distacco dei siti che si staccano: quartili', np.round(np.nanpercentile(S.dm[S.stacca], [25, 50, 75]), 2), 'nM')
print(f'   accordo fra le repliche 1-4 e 5-6 a 0 nM (Spearman sui siti): {stats.spearmanr(S.seg0, S.seg0_rep1_4)[0]:+.2f}')
# genes and RNA response at 24 hours in clone A2.2 (as in test DOSE24)
C = ['bin', 'name', 'chrom', 'strand', 'txStart', 'txEnd', 'cdsStart', 'cdsEnd', 'exonCount', 'exonStarts', 'exonEnds', 'score', 'name2']
R = pd.read_csv(RADICE + 'logan_snp/ncbiRefSeqSelect.txt.gz', sep='\t', header=None, usecols=range(13), names=C)
R = R[R.name.str.startswith('NM_') & R.chrom.isin(CHR)].drop_duplicates('name2').set_index('name2'); R['tss'] = np.where(R.strand == '+', R.txStart, R.txEnd)
X = pd.read_csv(RADICE + 'degron/GSE291060_salmon.merged.gene_counts.tsv.gz', sep='\t')
h = pd.read_csv(DATI + 'geo/hgnc.tsv', sep='\t', dtype=str, usecols=['symbol', 'ensembl_gene_id']).dropna().set_index('ensembl_gene_id').symbol; h = h[~h.index.duplicated()]
X = X.set_index(X.columns[0]); X.index = [h.get(i.split('.')[0], None) for i in X.index]; X = X[X.index.notna()].select_dtypes('number'); X = X.groupby(level=0).sum()
Lg = np.log2(X / X.sum() * 1e6 + 1); rx = re.compile(r'^A2\.2_24h_([\d.]+)nM_dTAG_rep(\d)$')
cols = {c: float(m[1]) for c in Lg.columns if (m := rx.match(c))}
M = Lg[list(cols)].T.assign(dose=list(cols.values())).groupby('dose').mean().T; E = M.sub(M[0.0], axis=0)
espr = Lg[list(cols)].mean(axis=1) >= np.log2(6); pi = ((E[50.0] + E[150.0]) / 2)[espr]
ACC, REP, FER = set(pi.index[pi <= -1]), set(pi.index[pi >= 1]), set(pi.index[pi.abs() < 0.2])
print(f'\ngeni (A2.2, 24 ore): accesi dalla fusione {len(ACC)}, spenti {len(REP)}, che non cambiano {len(FER)}')
def nel_gene(g, w):
    r = R.loc[g]; a = min(r.txStart, r.txEnd) - w; b_ = max(r.txStart, r.txEnd) + w; return S[(S.c == r.chrom) & (S.centro >= a) & (S.centro <= b_)]
def vicino_tss(g, w): r = R.loc[g]; return S[(S.c == r.chrom) & ((S.centro - r.tss).abs() <= w)]
print('\n(0) VALIDITA\'')
nr = vicino_tss('NR0B1', 5000); print(nr[['c', 's', 'e', 'seg0', 'fr1.5', 'fr5', 'fr15', 'fr50', 'fr150', 'stacca', 'dm']].round(3).to_string(index=False))
def quota(geni, f): v = [f(g) for g in geni if g in R.index]; return sum(v), len(v)
a1, n1 = quota(ACC, lambda g: vicino_tss(g, 50000).stacca.any()); a0, n0 = quota(FER, lambda g: vicino_tss(g, 50000).stacca.any())
o, p = stats.fisher_exact([[a1, n1 - a1], [a0, n0 - a0]], alternative='greater'); val = bool(nr.stacca.any()) and p < 0.01
print(f'  geni accesi con un sito che si stacca entro 50 kb: {a1} su {n1} ({a1/n1:.0%}) | che non cambiano {a0} su {n0} ({a0/n0:.0%}) | OR {o:.2f}, p {p:.2g} ->', 'PASSA' if val else 'NON PASSA')
src = open(RADICE + 'motifs_archive.py', encoding='utf-8').read(); mt = re.search(r'class TwoBit:.*?(?=\ntb=)', src, re.S); exec(mt.group(0)); tb = TwoBit(DATI + 'genomi/hg38.2bit')
RIP = re.compile('(?:GGAA){4,}|(?:TTCC){4,}'); ETS = re.compile('CCGGAA[GA]|[CT]TTCCGG')
def classe(r): sq = tb.get(r.c, int(r.s) - 300, int(r.e) + 300).upper(); return 'ripetuto' if RIP.search(sq) else ('singolo' if ETS.search(sq) else 'altro')
for g, tss in (('MBNL2', 97222332), ('MBNL1', 152268928)):
    x = nel_gene(g, 100000).copy(); x['distanza_kb'] = (x.centro - tss) / 1000; x['classe'] = [classe(r) for r in x.itertuples()]
    print(f'\n(1) {g}: siti nel gene +/- 100 kb: {len(x)} (si staccano {int(x.stacca.sum())})')
    if len(x): print(x[['c', 's', 'e', 'distanza_kb', 'classe', 'seg0', 'seg0_rep1_4', 'fr1.5', 'fr5', 'fr15', 'fr50', 'fr150', 'stacca', 'dm']].round(3).to_string(index=False))
    if g == 'MBNL2': print(f'(2) almeno un sito che si stacca con meta\' distacco fra 3,1 e 12,3 nM (RNA di MBNL2 6,15 nM): {bool(((x.stacca) & (x.dm >= 3.075) & (x.dm <= 12.3)).any())}')
b1, m1 = quota(REP, lambda g: nel_gene(g, 100000).stacca.any()); b0, m0 = quota(FER, lambda g: nel_gene(g, 100000).stacca.any())
o3, p3 = stats.fisher_exact([[b1, m1 - b1], [b0, m0 - b0]], alternative='greater')
print(f'\n(3) geni spenti dalla fusione con un sito che si stacca nel gene +/- 100 kb: {b1} su {m1} ({b1/m1:.0%}) | che non cambiano {b0} su {m0} ({b0/m0:.0%}) | OR {o3:.2f}, p {p3:.2g} ->',
      'i geni spenti hanno questi siti piu\' spesso' if (o3 >= 1.5 and p3 < 0.01) else 'i geni spenti NON hanno questi siti piu\' spesso: un sito vicino a MBNL2 e\' il fondo normale')
c1, k1 = quota(ACC, lambda g: nel_gene(g, 100000).stacca.any()); print(f'    per confronto, geni accesi con un sito che si stacca nel gene +/- 100 kb: {c1} su {k1} ({c1/k1:.0%})')
S.round(5).to_csv(RADICE + 'results/cutrun_sites.csv', index=False)
