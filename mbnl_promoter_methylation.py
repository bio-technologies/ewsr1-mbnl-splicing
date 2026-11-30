import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test MT (rule in the work log, 20/11/2026): methylation of MBNL1 and MBNL2 in the 18 ESCLA cell lines. usage: python mbnl_promoter_methylation.py > mbnl_promoter_methylation.log
import sys, gzip, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; rng = np.random.default_rng(0)
G = {'MBNL1': ('chr3', 152268928, 152465780), 'MBNL2': ('chr13', 97222332, 97394120)}
REG = {'MBNL1': {'promotore': (152268928 - 1500, 152268928 + 1500), 'secondo_inizio': (152243631 - 1500, 152243631 + 1500), 'GGAA': (152251811 - 2000, 152251811 + 2000)}, 'MBNL2': {'promotore': (97222332 - 1500, 97222332 + 1500)}}
A = pd.read_csv(D + 'metil/EPIC.hg38.manifest.tsv.gz', sep='\t', usecols=['CpG_chrm', 'CpG_beg', 'Probe_ID']); P = {}
for g, (c, a, b) in G.items():
    s = A[(A.CpG_chrm == c) & (A.CpG_beg >= a - 100000) & (A.CpG_beg <= b + 100000)]; P.update({r.Probe_ID: (g, r.CpG_beg) for r in s.itertuples()})
rows = {}; tit = None
with gzip.open(D + 'metil/GSE176334_series_matrix.txt.gz', 'rt', encoding='utf-8', errors='replace') as f:
    for l in f:
        if l.startswith('!Sample_title'): tit = [x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
        elif l[:1] == '"' or l[:2] in ('cg', 'ch'):
            k = l.split('\t', 1)[0].strip('"')
            if k in P: rows[k] = [float(x) if x not in ('', 'null', 'NA') else np.nan for x in l.rstrip('\n').split('\t')[1:]]
B = pd.DataFrame(rows, index=tit).T; print('CpG letti:', len(B), '| campioni:', B.shape[1], '| mediana dei valori', round(float(np.nanmedian(B.values)), 3))
lin = pd.Series([t.split('_EETS')[0] for t in tit], index=tit); st = pd.Series(['acceso' if 'high' in t else 'spento' for t in tit], index=tit)
H = B.T.groupby([lin, st]).mean().T; ON = H.xs('acceso', axis=1, level=1); OFF = H.xs('spento', axis=1, level=1)
E = pd.read_csv(D + 'escla/result.csv', index_col=0); nm = lambda s: s.upper().replace('-', '').replace('_', ''); E.index = [nm(i) for i in E.index]; ON.columns = [nm(c) for c in ON.columns]; OFF.columns = [nm(c) for c in OFF.columns]
com = [c for c in ON.columns if c in E.index]; print('linee comuni:', len(com), sorted(set(ON.columns) - set(com))); val = [c for c in com if E.loc[c, 'NR0B1'] <= -.5 or E.loc[c, 'NKX2-2'] <= -.5]
pos = pd.Series({k: v[1] for k, v in P.items()}); gen = pd.Series({k: v[0] for k, v in P.items()}); out = []
for g in G:
    liv = E.loc[com, g + '_acceso']; ris = (E[g + '_spento'] - E[g + '_acceso']).loc[com]
    for r, (a, b) in REG[g].items():
        ids = [k for k in B.index if gen[k] == g and a <= pos[k] <= b]; print(f'\n== {g} {r}: {len(ids)} CpG')
        if len(ids) < 3: print('   meno di 3 CpG: non valutabile'); continue
        m = ON.loc[ids, com].mean(); d = (OFF.loc[ids, val].mean() - ON.loc[ids, val].mean()); rho, p2 = spearmanr(m, liv); p1 = p2 / 2 if rho < 0 else 1 - p2 / 2
        print(f'   metilazione media per linea: mediana {m.median():.3f}, da {m.min():.3f} a {m.max():.3f} | A673 {m.get("A673", np.nan):.3f}')
        print(f'   (1) Spearman metilazione-livello del gene: {rho:+.2f}, p a una coda {p1:.3f} (attesi <= -0,5 e < 0,05) | con la risposta allo spegnimento: {spearmanr(m, ris)[0]:+.2f}')
        print(f'   (2) spento meno acceso: mediana {d.median():+.3f}; scende di almeno 0,05 in {int((d <= -.05).sum())} linee su {len(d)}')
        out.append(pd.DataFrame({'gene': g, 'regione': r, 'metil_acceso': m, 'livello': liv, 'risposta': ris}))
    ids = [k for k in B.index if gen[k] == g]; X = ON.loc[ids, com].dropna(); X = X[X.std(1) > .02]; rr = X.T.corrwith(liv, method='spearman'); n = int((rr.abs() >= .6).sum()); nul = []
    R = X.rank(axis=1).values; R = (R - R.mean(1, keepdims=True)) / R.std(1, keepdims=True); l = liv.rank().values
    for _ in range(200): q = rng.permutation(l); q = (q - q.mean()) / q.std(); nul.append(int((np.abs(R @ q / len(q)) >= .6).sum()))
    print(f'\n== {g}, tutti i CpG del gene +/- 100 kb che variano ({len(X)}): con |Spearman| >= 0,6 col livello: {n} | rimescolati: mediana {np.median(nul):.0f}, 95° {np.percentile(nul, 95):.0f}')
    t = pd.DataFrame({'pos': pos[rr.index], 'rho': rr, 'media': X.mean(1), 'A673': X.get('A673')}).sort_values('rho'); print(t.head(8).round(2).to_string()); print(t.tail(4).round(2).to_string())
pd.concat(out).to_csv(D + 'test_mt.csv')
try:
    Gg = pd.read_csv(D + 'ggaa.csv', index_col=0); Gg.index = [nm(i) for i in Gg.index]; ids = [k for k in B.index if gen[k] == 'MBNL1' and REG['MBNL1']['GGAA'][0] <= pos[k] <= REG['MBNL1']['GGAA'][1]]
    if len(ids): m = ON.loc[ids, com].mean(); c = [x for x in com if x in Gg.index]; print('\npunto GGAA: metilazione contro attacco della proteina: Spearman', round(spearmanr(m[c], Gg.loc[c, 'ggaa'])[0], 2), '| linee', len(c), '| CpG', len(ids))
except Exception as e: print('ggaa.csv:', e)
