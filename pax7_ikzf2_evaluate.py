import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test PI (rule in the work log, 29/11/2026): does silencing PAX7 or IKZF2 raise MBNL2? Groups in pax7_ikzf2/groups.csv (from descriptions only).
# ARCHS4 v2.6 counts; for GSE320129 the authors' TPM table. In addition: IKZF2 peaks in Ewing EW-1 cells (GSE293630).
# usage: python pax7_ikzf2_evaluate.py  -> pax7_ikzf2/result.log, pax7_ikzf2/result.csv
import sys, gzip, numpy as np, pandas as pd, h5py
sys.stdout.reconfigure(encoding='utf-8')
G = pd.read_csv(RADICE + 'pax7_ikzf2/groups.csv')
H5 = DATI + 'archs4/human_gene_v2.6.h5'
with h5py.File(H5, 'r') as f:
    gsm = np.array([x.decode() for x in f['meta/samples/geo_accession'][:]]); sym = np.array([x.decode() for x in f['meta/genes/symbol'][:]])
    serve = sorted({s for col in ['ridotto', 'controllo'] for v in G[G.fonte == 'archs4'][col] for s in v.split(';')})
    ix = {g: i for i, g in enumerate(gsm)}; cols = sorted(ix[s] for s in serve)
    X = f['data/expression'][:, cols]
CNT = pd.DataFrame(X, columns=[gsm[i] for i in cols]); CNT['sym'] = sym; CNT = CNT.groupby('sym').sum()
T = pd.read_csv(gzip.open(DATI + 'geo/pax7_ikzf2/GSE320129_salmon.merged.gene_tpm.tsv.gz', 'rt'), sep='\t').drop(columns='gene_id').groupby('gene_name').sum()
mappa = {'GSM9535255': 'TONC1_CRISPRi_NegCtrl', 'GSM9535256': 'TONC2_CRISPRi_NegCtrl', 'GSM9535257': 'TONC3_CRISPRi_NegCtrl', 'GSM9535258': 'TONC4_CRISPRi_NegCtrl',
         'GSM9535267': 'TOPX1_CRISPRi_PAX7', 'GSM9535268': 'TOPX2_CRISPRi_PAX7', 'GSM9535269': 'TOPX3_CRISPRi_PAX7', 'GSM9535270': 'TOPX4_CRISPRi_PAX7'}
print('colonne TPM:', [c for c in T.columns if 'NegCtrl' in c or 'PAX7' in c])
righe = []
for r in G.itertuples():
    a, b = r.ridotto.split(';'), r.controllo.split(';')
    if r.fonte == 'archs4':
        sa, sb = CNT[a].sum(1), CNT[b].sum(1); ca, cb = sa / sa.sum() * 1e6, sb / sb.sum() * 1e6; lib = f'{int(CNT[a].sum().min()/1e6)}-{int(CNT[b].sum().max()/1e6)} milioni'
    else:
        ca, cb = T[[mappa[s] for s in a]].mean(1), T[[mappa[s] for s in b]].mean(1); lib = 'TPM degli autori'
    d = lambda g: float(np.log2((ca.get(g, 0) + 1) / (cb.get(g, 0) + 1)))
    righe.append(dict(gene=r.gene, tipo=r.tipo, studio=r.studio, cellule=r.cellule, n=f'{len(a)} contro {len(b)}', lib=lib,
                      gene_ctrl=float(cb.get(r.gene, 0)), gene_lfc=d(r.gene), MBNL2_ctrl=float(cb.get('MBNL2', 0)), MBNL2=d('MBNL2'),
                      MBNL1_ctrl=float(cb.get('MBNL1', 0)), MBNL1=d('MBNL1')))
R = pd.DataFrame(righe); R['valido'] = np.where(R.tipo.str.contains('riduzione'), R.gene_lfc <= -1, R.gene_lfc >= 1)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 20)
print(R.round(2).to_string(index=False)); R.round(4).to_csv(RADICE + 'pax7_ikzf2/result.csv', index=False)
print('\nLETTURA (solo riduzioni con il criterio, una per studio e tipo di cellula)')
for g in ['IKZF2', 'PAX7']:
    v = R[(R.gene == g) & (R.tipo == 'riduzione') & R.valido]
    nv = R[(R.gene == g) & (R.tipo == 'riduzione') & ~R.valido]
    su = v[v.MBNL2 >= 0.8]; giu = v[v.MBNL2 <= -0.8]
    if len(v) == 0: verd = 'nessun confronto valido'
    elif len(su) >= 2 and len(giu) == 0: verd = 'CONFERMATO COME INTERMEDIARIO POSSIBILE'
    elif len(su) == 1 and len(giu) == 0: verd = 'INDIZIO'
    elif v.MBNL2.median() < 0.3: verd = 'NON LO E\' IN QUESTE CELLULE'
    else: verd = 'non deciso'
    print(f'  {g}: confronti validi {len(v)} (non validi {len(nv)}) | MBNL2 nei validi {", ".join(f"{x:+.2f}" for x in v.MBNL2)} | MBNL1 {", ".join(f"{x:+.2f}" for x in v.MBNL1)} -> {verd}')

# IKZF2 in Ewing EW-1 cells: authors' peaks; the genome is recognized by how many peaks fall near gene starts
P = pd.read_csv(gzip.open(DATI + 'geo/pax7_ikzf2/GSM8887403_D523C10_D523C20_narrow_peaks.narrowPeak.gz', 'rt'), sep='\t', header=None, usecols=[0, 1, 2], names=['c', 's', 'e'])
C = ['bin', 'name', 'chrom', 'strand', 'txStart', 'txEnd', 'cdsStart', 'cdsEnd', 'exonCount', 'exonStarts', 'exonEnds', 'score', 'name2']
S38 = pd.read_csv(RADICE + 'logan_snp/ncbiRefSeqSelect.txt.gz', sep='\t', header=None, usecols=range(13), names=C)
S38 = S38[S38.name.str.startswith('NM_')].drop_duplicates('name2'); S38['tss'] = np.where(S38.strand == '+', S38.txStart, S38.txEnd)
R19 = pd.read_csv(gzip.open(RADICE + 'chip/ann/refGene_hg19.txt.gz', 'rt'), sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 12], names=['acc', 'chrom', 'strand', 'a', 'e', 'name2'])
R19['acc'] = R19.acc; S38['acc'] = S38.name.str.split('.').str[0]
S19 = S38[['acc', 'name2']].merge(R19[['acc', 'chrom', 'strand', 'a', 'e']], on='acc'); S19['tss'] = np.where(S19.strand == '+', S19.a, S19.e)
def vicini(Sx):
    out = {}
    for c, g in P.groupby('c'):
        t = np.sort(Sx.tss[Sx.chrom == c].values)
        if len(t) == 0: continue
        m = (g.s.values + g.e.values) // 2; i = np.searchsorted(t, m); d = np.minimum(np.abs(m - t[np.clip(i - 1, 0, len(t) - 1)]), np.abs(m - t[np.clip(i, 0, len(t) - 1)]))
        out[c] = (d <= 1000).sum()
    return sum(out.values())
v38, v19 = vicini(S38), vicini(S19)
gen = 'hg38' if v38 >= v19 else 'hg19'; Sx = S38 if gen == 'hg38' else S19
print(f'\nIKZF2 in EW-1 (GSE293630): {len(P)} picchi | entro 1 kb da un inizio di gene: hg38 {v38}, hg19 {v19} -> genoma {gen}')
def ha(c, t): x = P[P.c == c]; return bool(((x.s <= t + 1000) & (x.e >= t - 1000)).any())
F = pd.read_csv(RADICE + 'ewing14/signature_ewing_all_genes.tsv', sep='\t', index_col=0)
Sx = Sx.copy(); Sx['med'] = Sx.name2.map(F['med']); Sx['picco'] = [ha(r.chrom, r.tss) for r in Sx.itertuples()]
for g in ['MBNL2', 'MBNL1']:
    r = Sx[Sx.name2 == g].iloc[0]; print(f'  {g} ({r.chrom}:{r.tss}): picco di IKZF2 entro 1 kb {r.picco}')
e = Sx[Sx.med.notna()]
print(f"  promotori con picco: tutti i geni della firma {e.picco.mean():.1%} | spenti dalla fusione {e.picco[e.med >= 1].mean():.1%} | che non cambiano {e.picco[e.med.abs() < 0.2].mean():.1%} | accesi {e.picco[e.med <= -1].mean():.1%}")
