import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test SLAM (rule in the work log, 29/11/2026): newly produced RNA (T>C reads) between 3 and ~5 hours after the start of fusion degradation (GSE291133, A673 clone A2.2).
# Transcripts -> genes with GENCODE v44 (gencode.v44.metadata.HGNC). usage: python slamseq_nascent_rna.py -> results/slam.log, results/slam.csv
import sys, gzip, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 220)
T = pd.read_csv(DATI + 'geo/gse291133/GSE291133_tcReadCount.tsv.gz', sep='\t', index_col=0)
m = pd.read_csv(DATI + 'ann/gencode.v44.metadata.HGNC.gz', sep='\t', header=None, names=['tx', 'gene', 'hgnc'])
t2g = dict(zip(m.tx.str.split('.').str[0], m.gene))
gid = T.index.str.split('.').str[0].map(t2g)
print(f'trascritti {len(T)} | con un gene {gid.notna().sum()} ({gid.notna().mean():.1%}) | letture T>C per campione (milioni):', [round(x / 1e6, 2) for x in T.sum()])
G = T[gid.notna()].groupby(gid[gid.notna()].values).sum()
DOSI = [0, 1.5, 5, 15, 50, 150]; col = {d: [f'A2.2_{d:g}nM_rep1', f'A2.2_{d:g}nM_rep2'] for d in DOSI}
L = np.log2(G / G.sum() * 1e6 + 1)
M = pd.DataFrame({d: L[col[d]].mean(axis=1) for d in DOSI}); D = M.sub(M[0], axis=0)
mis = G[col[0]].sum(axis=1) >= 10; print(f'geni misurabili (almeno 10 letture T>C alla dose 0): {mis.sum()}')
acc = [g for g in json.load(open(RADICE + 'ewing14/signature_ewing.json'))['accesi'] if g in D.index and mis.get(g, False)]
v1 = D.loc[acc, 150].median(); v2 = D.loc['NR0B1', 150] if 'NR0B1' in D.index else np.nan
ok = v1 <= -0.5 and v2 <= -1
print(f'\nVALIDITA\': bersagli accesi dalla fusione misurabili {len(acc)}, mediana a 150 nM {v1:+.2f} (atteso <= -0,5) | NR0B1 {v2:+.2f} (atteso <= -1) ->', 'PASSA' if ok else 'NON PASSA')
for ds in DOSI[1:]: print(f'   bersagli accesi, mediana a {ds:g} nM: {D.loc[acc, ds].median():+.2f}')
def riga(g):
    if g not in D.index: return f'{g}: non c\'e\''
    r = stats.spearmanr(DOSI, M.loc[g].values)[0]; n0 = int(G.loc[g, col[0]].sum()); pc = (D.loc[mis, 150] < D.loc[g, 150]).mean() * 100 if mis.get(g, False) else np.nan
    return f'{g}: letture T>C alla dose 0 {n0} | variazione ' + ' '.join(f'{d:g}:{D.loc[g, d]:+.2f}' for d in DOSI[1:]) + f' | Spearman dose {r:+.2f} | percentile a 150 nM {pc:.0f}'
print('\nMBNL2 e confronti:')
for g in ['MBNL2', 'MBNL1', 'MBNL3', 'NR0B1', 'NKX2-2', 'CCND1', 'LOX', 'IGFBP3', 'PAX7', 'IKZF2', 'EZH2', 'MYBL2', 'BCL11B', 'TOX2', 'FEZF1']: print('  ' + riga(g))
if 'MBNL2' in D.index and mis.get('MBNL2', False):
    a = D.loc['MBNL2', 150] >= 0.5; b = (D.loc[mis, 150] < D.loc['MBNL2', 150]).mean() >= 0.9; c = stats.spearmanr(DOSI, M.loc['MBNL2'].values)[0] >= 0.8
    print(f'\nLETTURA (solo se la validita\' passa): (a) MBNL2 a 150 nM >= +0,5: {a} | (b) nel 10% piu\' alto: {b} | (c) Spearman con la dose >= +0,8: {c} ->',
          ('RISPOSTA RAPIDA' if (a and b and c) else 'NESSUNA RISPOSTA RAPIDA') if ok else 'non si legge')
else: print('\nMBNL2 non misurabile (meno di 10 letture T>C alla dose 0): la prova non si puo\' leggere')
out = D.copy(); out.columns = [f'd{c:g}' for c in out.columns]; out['letture_dose0'] = G[col[0]].sum(axis=1); out['misurabile'] = mis
out.round(4).to_csv(RADICE + 'results/slam.csv')
