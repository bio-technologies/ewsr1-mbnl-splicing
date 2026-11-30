import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test DOSE24 (rule in the work log, 29/11/2026): at 24 hours, which transcription factors decrease at a lower dose than the one at which MBNL2 rises? (GSE291060)
# usage: python degron_dose_24h.py -> results/degron_dose_24h.log, results/degron_dose_24h.csv
import re, sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
X = pd.read_csv(RADICE + 'degron/GSE291060_salmon.merged.gene_counts.tsv.gz', sep='\t')
h = pd.read_csv(DATI + 'geo/hgnc.tsv', sep='\t', dtype=str, usecols=['symbol', 'ensembl_gene_id']).dropna().set_index('ensembl_gene_id').symbol; h = h[~h.index.duplicated()]
X = X.set_index(X.columns[0]); X.index = [h.get(i.split('.')[0], None) for i in X.index]; X = X[X.index.notna()].select_dtypes('number'); X = X.groupby(level=0).sum()
L = np.log2(X / X.sum() * 1e6 + 1)
rx = re.compile(r'^(A2\.2|B3\.1)_(24h|\d+day)_([\d.]+)nM_dTAG(?:_(\d)day_washout)?_rep(\d)$')
S = pd.DataFrame([(c, m[1], m[2], float(m[3]), int(m[4] or 0)) for c in L.columns if (m := rx.match(c))], columns=['col', 'clone', 'durata', 'dose', 'lav']).set_index('col')
S = S[(S.durata == '24h') & (S.lav == 0)]
DOSI = [0.0, 1.5, 5.0, 15.0, 50.0, 150.0]; LD = np.log10([0.5, 1.5, 5.0, 15.0, 50.0, 150.0])
espr = (L[S.index].mean(axis=1) >= np.log2(6))           # mean CPM >= 5 at 24 hours
DELTA, PIENA, DM = {}, {}, {}
for cl in ('A2.2', 'B3.1'):
    s = S[S.clone == cl]; M = L.loc[espr, s.index].T.join(s.dose).groupby('dose').mean().T[DOSI]
    d = M.sub(M[0.0], axis=0); DELTA[cl] = d; p = (d[50.0] + d[150.0]) / 2; PIENA[cl] = p
    fr = d.div(p.replace(0, np.nan), axis=0).to_numpy(copy=True); fr[:, 0] = 0
    dm = np.full(len(d), np.nan)
    for i in range(len(d)):
        f = fr[i]; j = np.flatnonzero(f >= 0.5)
        if len(j) == 0: continue
        j = j[0]; a, b = f[j - 1], f[j]; dm[i] = 10 ** (LD[j - 1] + (0.5 - a) / (b - a) * (LD[j] - LD[j - 1])) if b > a else 10 ** LD[j]
    DM[cl] = pd.Series(dm, index=d.index)
P = pd.DataFrame({'piena_A': PIENA['A2.2'], 'piena_B': PIENA['B3.1'], 'dm_A': DM['A2.2'], 'dm_B': DM['B3.1']})
for cl, k in (('A2.2', 'A'), ('B3.1', 'B')):
    for ds in (1.5, 5.0, 15.0): P[f'd{ds:g}_{k}'] = DELTA[cl][ds]
P['dm_media'] = np.sqrt(P.dm_A * P.dm_B)
print(f'geni espressi {espr.sum()} | MBNL2: piena A2.2 {P.loc["MBNL2","piena_A"]:+.2f}, B3.1 {P.loc["MBNL2","piena_B"]:+.2f} | dose di meta\' risposta A2.2 {P.loc["MBNL2","dm_A"]:.2f} nM, B3.1 {P.loc["MBNL2","dm_B"]:.2f} nM')
SU = P[(P.piena_A >= 1) & (P.piena_B >= 1)].dropna(subset=['dm_A', 'dm_B'])
r = (SU.dm_media < SU.dm_media['MBNL2']).mean()
print(f'\n(1) geni che salgono di almeno +1 in tutti e due i cloni: {len(SU)} | MBNL2 sale prima del {100 * (SU.dm_media > SU.dm_media["MBNL2"]).mean():.0f}% di questi, dopo il {100 * r:.0f}% ->', 'nel quarto piu\' precoce' if r <= .25 else 'non nel quarto piu\' precoce')
print('    dose di meta\' risposta dei geni che salgono (media dei due cloni): quartili', np.round(np.percentile(SU.dm_media, [25, 50, 75]), 2), 'nM')
tf = set(open(RADICE + 'screens/tf_collectri.txt', encoding='utf-8').read().split())   # CollecTRI transcription factors (list of names)
GIU = P[(P.piena_A <= -1) & (P.piena_B <= -1) & P.index.isin(tf)].dropna(subset=['dm_A', 'dm_B'])
print(f'\nfattori di trascrizione che scendono di almeno 1 log2 in tutti e due i cloni: {len(GIU)}')
def cand(g): return GIU[(GIU.dm_A * 1.5 <= P.loc[g, 'dm_A']) & (GIU.dm_B * 1.5 <= P.loc[g, 'dm_B'])]
C = cand('MBNL2'); rg = np.random.default_rng(0); pool = SU.index.drop(['MBNL1', 'MBNL2', 'MBNL3'], errors='ignore')
sc = np.array([len(cand(g)) for g in rg.choice(pool, 200, replace=False)])
print(f'(2) candidati (scendono a dose almeno 1,5 volte piu\' bassa di quella di MBNL2, in tutti e due i cloni): {len(C)} | 200 geni a caso che salgono: mediana {np.median(sc):.0f}, 95 percentile {np.percentile(sc, 95):.0f} ->', 'OLTRE IL CASO' if len(C) > np.percentile(sc, 95) else 'non oltre il caso')
LI = pd.read_csv(RADICE + 'screens/lincs_knockdown_MBNL2.csv', index_col=0); AR = pd.read_csv(RADICE + 'archive_mbnl_changes.csv'); KD = r'(?:si|sh|KD|knock|KO|CRISPR|sg|deplet|silenc|-/-|null|delet)'
out = []
for g, r_ in GIU.iterrows():
    lin = LI.loc[g] if g in LI.index else None
    pat = re.compile(r'(?<![A-Za-z0-9])' + re.escape(g) + r'(?![A-Za-z0-9])'); ar = AR[AR.trattato.astype(str).str.contains(pat) & AR.trattato.astype(str).str.contains(KD, case=False)]
    ver = (lin is not None and lin.media >= 1 and lin.quota_pos >= .75) or (len(ar) > 0 and ar.MBNL2.max() >= .8)
    out.append(dict(fattore=g, piena_A=r_.piena_A, piena_B=r_.piena_B, dm_A=r_.dm_A, dm_B=r_.dm_B, d1_5_A=r_['d1.5_A'], d1_5_B=r_['d1.5_B'], d5_A=r_.d5_A, d5_B=r_.d5_B,
                    candidato=g in C.index, lincs_media=(lin.media if lin is not None else np.nan), lincs_quota=(lin.quota_pos if lin is not None else np.nan),
                    archivio_n=len(ar), archivio_max=(ar.MBNL2.max() if len(ar) else np.nan), verificato=ver))
R = pd.DataFrame(out).sort_values('dm_A'); R.round(3).to_csv(RADICE + 'results/degron_dose_24h.csv', index=False)
print('\n(3) fattori che scendono, in ordine di dose di meta\' risposta in A2.2 (candidati marcati):'); print(R.round(2).to_string(index=False))
f = R[R.candidato & R.verificato]; print('\nCANDIDATI FORTI (candidato e verificato):', ', '.join(f.fattore) if len(f) else 'nessuno')
print('\nper confronto, MBNL2 e alcuni bersagli noti della fusione:'); print(P.loc[[g for g in ['MBNL2', 'MBNL1', 'NR0B1', 'NKX2-2', 'CCND1', 'LOX', 'IGFBP3'] if g in P.index], ['piena_A', 'piena_B', 'd1.5_A', 'd5_A', 'd15_A', 'd1.5_B', 'd5_B', 'dm_A', 'dm_B']].round(2).to_string())
