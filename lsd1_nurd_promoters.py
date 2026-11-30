import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test HDAC (rule in the work log, 29/11/2026): does the fusion bring gene-silencing proteins to the promoters of the MBNL genes?
# (A) A673, GSE144651: LSD1 and H3K27ac with fusion active (iLuc), silenced (iEF), restored (714); hg19.
# (B) SK-N-MC, GSE224003: peaks of FLI1 and of the NuRD subunits (CHD4, HDAC2, MTA2, RBBP4); hg38.
# usage: python lsd1_nurd_promoters.py  -> results/hdac.log, results/hdac_promoters.csv
import sys, gzip, glob, warnings, numpy as np, pandas as pd, pybigtools
from scipy import stats
warnings.filterwarnings('ignore'); sys.stdout.reconfigure(encoding='utf-8')
MEZZO = 2500
C = ['bin', 'name', 'chrom', 'strand', 'txStart', 'txEnd', 'cdsStart', 'cdsEnd', 'exonCount', 'exonStarts', 'exonEnds', 'score', 'name2']
S = pd.read_csv(RADICE + 'logan_snp/ncbiRefSeqSelect.txt.gz', sep='\t', header=None, usecols=range(13), names=C)
S = S[S.name.str.startswith('NM_') & ~S.chrom.str.contains('_')].copy()
S['acc'] = S.name.str.split('.').str[0]; S['tss38'] = np.where(S.strand == '+', S.txStart, S.txEnd)
S = S.drop_duplicates('name2')
R = pd.read_csv(gzip.open(RADICE + 'chip/ann/refGene_hg19.txt.gz', 'rt'), sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 12], names=['acc', 'chr19', 'str19', 'a', 'e', 'g19'])
R = R[~R.chr19.str.contains('_')].drop_duplicates('acc'); R['tss19'] = np.where(R.str19 == '+', R.a, R.e)
G = S.merge(R[['acc', 'chr19', 'tss19']], on='acc', how='left')
F = pd.read_csv(RADICE + 'ewing14/signature_ewing_all_genes.tsv', sep='\t', index_col=0)
G['med'] = G.name2.map(F['med'])
EXTRA = {'MBNL2': ('chr13', 97874586), 'MBNL1': ('chr3', 151986717), 'MBNL1_a_monte': ('chr3', 151961420)}
for g in ['MBNL1', 'MBNL2']:
    r = G[G.name2 == g].iloc[0]; print(g, r['name'], 'hg38', r.chrom, r.tss38, '| hg19', r.chr19, r.tss19)
G = G[G.med.notna() | G.name2.isin(['MBNL1', 'MBNL2'])].copy()
P = G[G.chr19.notna()][['name2', 'chr19', 'tss19', 'med']].rename(columns={'name2': 'gene'}).copy()
P = pd.concat([P[P.gene != 'MBNL1'], pd.DataFrame([dict(gene=k, chr19=c, tss19=t, med=np.nan) for k, (c, t) in EXTRA.items() if k != 'MBNL2'])], ignore_index=True)
P.loc[P.gene == 'MBNL2', 'tss19'] = 97874586
print('promotori (A):', len(P), '| geni spenti dalla fusione', int((P.med >= 1).sum()), '| che non cambiano', int((P.med.abs() < 0.2).sum()))

# (A) mean signal in the promoter (50-base windows, uncovered = 0), mean of the two replicates, divided by the median of the sample
D = DATI + 'bigwig/gse144651/'
FILE = {('LSD1', 'accesa'): ['GSM4292894_A673-iLuc-LSD1.bw', 'GSM4292895_A673_iLuc_LSD1_r2_S4.bw'],
        ('LSD1', 'spenta'): ['GSM4292902_A673-iEF-LSD1.bw', 'GSM4292903_A673_iEF_LSD1_r2_S8.bw'],
        ('LSD1', 'rimessa'): ['GSM4292910_A673-714-LSD1.bw', 'GSM4292911_A673_714_LSD1_r2_S13.bw'],
        ('K27ac', 'accesa'): ['GSM4292892_A673-iLuc-H3K27ac.bw', 'GSM4292893_A673_iLuc_H3K27ac_r2_S3.bw'],
        ('K27ac', 'spenta'): ['GSM4292900_A673-iEF-H3K27ac.bw', 'GSM4292901_A673_iEF_H3K27ac_r2_S7.bw'],
        ('K27ac', 'rimessa'): ['GSM4292908_A673-714-H3K27ac.bw', 'GSM4292909_A673_714_H3K27ac_r2_S12.bw']}
for (mk, cond), ff in FILE.items():
    reps = []
    for f in ff:
        b = pybigtools.open(D + f); ch = b.chroms(); v = np.zeros(len(P))
        for i, r in enumerate(P.itertuples()):
            if r.chr19 not in ch: continue
            a, z = int(r.tss19) - MEZZO, int(r.tss19) + MEZZO
            v[i] = np.mean(b.values(r.chr19, a, z, bins=(z - a) // 50, summary='mean', fillna=0))
        med = np.median(v[v > 0]); reps.append(v / med)
    P[f'{mk}_{cond}'] = np.mean(reps, 0)
    print('letto', mk, cond, '| correlazione fra repliche', round(float(stats.spearmanr(reps[0], reps[1])[0]), 2), flush=True)
lg = lambda x, y: np.log2((x + 0.1) / (y + 0.1))
for mk in ['LSD1', 'K27ac']:
    P[f'{mk}_d'] = lg(P[f'{mk}_spenta'], P[f'{mk}_accesa']); P[f'{mk}_r'] = lg(P[f'{mk}_rimessa'], P[f'{mk}_spenta'])
sp, nc = P.med >= 1, P.med.abs() < 0.2
print('\nVALIDITA (A): H3K27ac a fusione spenta (log2 spenta/accesa) ai promotori dei geni spenti dalla fusione contro quelli che non cambiano')
u = stats.mannwhitneyu(P.K27ac_d[sp], P.K27ac_d[nc], alternative='greater')
print(f'  mediane {P.K27ac_d[sp].median():+.3f} contro {P.K27ac_d[nc].median():+.3f} (n {int(sp.sum())} e {int(nc.sum())}) | p {u.pvalue:.2g} ->', 'VALIDA' if u.pvalue < 0.01 else 'NON VALIDA')
print('MECCANISMO GENERALE (A): LSD1 a fusione spenta, geni spenti dalla fusione contro quelli che non cambiano')
u2 = stats.mannwhitneyu(P.LSD1_d[sp], P.LSD1_d[nc], alternative='less')
print(f'  mediane {P.LSD1_d[sp].median():+.3f} contro {P.LSD1_d[nc].median():+.3f} | p {u2.pvalue:.2g} ->', 'SI VEDE' if u2.pvalue < 0.01 else 'NON SI VEDE')
print('  (descrittivo) geni accesi dalla fusione (mediana <= -1):', f"LSD1 {P.LSD1_d[P.med <= -1].median():+.3f}, H3K27ac {P.K27ac_d[P.med <= -1].median():+.3f}")
ref = P[P.med.notna()]
print('\nLETTURA (A) per i promotori di MBNL (percentili fra i promotori dei geni della firma)')
for g in ['MBNL2', 'MBNL1', 'MBNL1_a_monte']:
    r = P[P.gene == g].iloc[0]
    pl = 100 * (ref.LSD1_d <= r.LSD1_d).mean(); pk = 100 * (ref.K27ac_d >= r.K27ac_d).mean()
    ind = pl <= 20 and r.LSD1_r >= 0.32 and pk <= 20
    print(f'  {g:14s} LSD1 accesa {r.LSD1_accesa:.2f} spenta {r.LSD1_spenta:.2f} rimessa {r.LSD1_rimessa:.2f} | calo {r.LSD1_d:+.2f} (nel {pl:.0f}% piu\' basso), ritorno {r.LSD1_r:+.2f}')
    print(f'  {"":14s} H3K27ac accesa {r.K27ac_accesa:.2f} spenta {r.K27ac_spenta:.2f} rimessa {r.K27ac_rimessa:.2f} | aumento {r.K27ac_d:+.2f} (nel {pk:.0f}% piu\' alto), ritorno {r.K27ac_r:+.2f} ->', 'INDIZIO LSD1' if ind else 'nessun indizio')
P.to_csv(RADICE + 'results/hdac_promoters.csv', index=False)

# (B) SK-N-MC, peaks of the authors, hg38 (chromosome names without "chr")
B = DATI + 'geo/gse224003/'
PK = {}
for nome, pat in [('FLI1', '*Fli*'), ('CHD4', '*CHD4*'), ('HDAC2', '*HDAC2*'), ('MTA2', '*MTA2*'), ('RBBP4', '*RBBP4*'), ('H3K27ac', '*H3K27ac*')]:
    x = pd.read_csv(glob.glob(B + pat)[0], sep='\t', header=None, usecols=[0, 1, 2], names=['c', 's', 'e']); x['c'] = 'chr' + x.c.astype(str)
    PK[nome] = {c: (g.s.values, g.e.values) for c, g in x.groupby('c')}
def tocca(nome, c, t):
    if c not in PK[nome]: return False
    s, e = PK[nome][c]; return bool(((s <= t + MEZZO) & (e >= t - MEZZO)).any())
Q = G[['name2', 'chrom', 'tss38', 'med']].copy()
for nome in PK:
    Q[nome] = [tocca(nome, r.chrom, r.tss38) for r in Q.itertuples()]
Q['nurd'] = Q[['CHD4', 'HDAC2', 'MTA2', 'RBBP4']].sum(1); Q['comb'] = Q.FLI1 & (Q.nurd >= 2)
print('\n(B) SK-N-MC: promotori con FLI1 e almeno 2 sottounita\' del NuRD')
s2, n2 = Q.med >= 1, Q.med.abs() < 0.2
a, b_ = int(Q.comb[s2].sum()), int(s2.sum()); c_, d = int(Q.comb[n2].sum()), int(n2.sum())
orr, pv = stats.fisher_exact([[a, b_ - a], [c_, d - c_]], alternative='greater')
print(f'  geni spenti dalla fusione {a} su {b_} ({a/b_:.1%}) | che non cambiano {c_} su {d} ({c_/d:.1%}) | OR {orr:.2f}, p {pv:.2g}')
print(f"  con il solo FLI1: spenti {Q.FLI1[s2].mean():.1%}, che non cambiano {Q.FLI1[n2].mean():.1%}, accesi {Q.FLI1[Q.med <= -1].mean():.1%}")
print(f"  con almeno 2 sottounita' NuRD: spenti {(Q.nurd[s2] >= 2).mean():.1%}, che non cambiano {(Q.nurd[n2] >= 2).mean():.1%}")
for g in ['MBNL2', 'MBNL1']:
    r = Q[Q.name2 == g].iloc[0]
    print(f"  {g}: hg38 {r.chrom}:{r.tss38} | FLI1 {r.FLI1} | NuRD {', '.join(k for k in ['CHD4', 'HDAC2', 'MTA2', 'RBBP4'] if r[k]) or 'nessuna'} | H3K27ac {r.H3K27ac} ->",
          'INDIZIO NuRD' if (r.comb and pv < 0.01) else 'nessun indizio')
