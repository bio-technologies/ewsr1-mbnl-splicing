import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test I, replication and splicing (rule in the work log, 19/11/2026): GSE280573, EW8 with romidepsin/panobinostat. usage: python -X utf8 hdac_inhibitors_ew8.py > hdac_inhibitors/result_b.log
import sys, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
import logan_psi as L1
D = RADICE + ''; P = L1.P
C = pd.read_csv(D + 'hdac_inhibitors/GSE280573_counts.txt.gz', sep='\t', index_col=0); H = pd.read_csv(DATI + 'geo/hgnc.tsv', sep='\t', dtype=str, low_memory=False); e2s = dict(zip(H.ensembl_gene_id, H.symbol))
C.index = [e2s.get(str(x).split('.')[0], x) for x in C.index]; cpm = C / C.sum() * 1e6
GR = {'Romidepsin 2.5 nM': 'EW8.2nM.Romi', 'Romidepsin 5 nM': 'EW8.5nM.Romi', 'Panobinostat 5 nM': 'EW8.5nM.Pano', 'Panobinostat 10 nM': 'EW8.10nM.Pano'}; ctl = ['EW8.1', 'EW8.2', 'EW8.3']
E = pd.read_csv(D + 'hdac_inhibitors/ena280573.tsv', sep='\t'); runs = sorted(E.run_accession)
with ThreadPoolExecutor(4) as ex: R1 = dict(zip(runs, ex.map(L1.quantifica, runs)))
print('corse', len(runs), 'con errore:', [r for r in runs if 'errore' in R1[r]])
def somma(rr):
    i = np.zeros(len(P)); s = np.zeros(len(P))
    for r in rr:
        for n in range(len(P)): i[n] += R1[r][str(n)][0]; s[n] += R1[r][str(n)][1]
    return i, s
ci, cs = somma(E.run_accession[E.sample_title.str.contains('DMSO')]); out = []
for nome, pre in GR.items():
    tr = [c for c in C.columns if c.startswith(pre + '.')]; lg = lambda g: float(np.log2((cpm.loc[g, tr].mean() + 1) / (cpm.loc[g, ctl].mean() + 1)))
    ti, ts = somma(E.run_accession[E.sample_title.str.contains(nome.replace(' nM', ''), regex=False)]); ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum())
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * P.segno.values[ok]; T = o.mean() / (o.std(ddof=1) / np.sqrt(n)); r = np.abs(P.dKD.values[ok]) * P.segno.values[ok]; S = (d * r).sum() / (r ** 2).sum()
    out.append(dict(confronto=nome, nt=len(tr), MBNL2=lg('MBNL2'), MBNL1=lg('MBNL1'), NR0B1=lg('NR0B1'), NKX2_2=lg('NKX2-2'), divisione=np.mean([lg(x) for x in ['MKI67', 'CCNB1', 'PLK1', 'CDC20', 'AURKA']]), cpm_MBNL2_ctl=cpm.loc['MBNL2', ctl].mean(), eventi=n, T=T, S=S))
O = pd.DataFrame(out); print(O.round(2).to_string(index=False)); O.to_csv(D + 'hdac_inhibitors/result_b.csv', index=False)
print('replicata (MBNL2 >= +0,8 in almeno 3 su 4):', int((O.MBNL2 >= .8).sum()), 'su 4 | montaggio (T<0 e S<=-0,25 in almeno 3 su 4):', int(((O['T'] < 0) & (O.S <= -.25)).sum()), 'su 4')
