import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Replicate of the ranking "MBNL1 among all genes" in pediatric tumors grown in mice (GSE318841, St. Jude).
# Rule in the work log (19/11/2026, 04:58; descriptive). Same score as the descriptive analysis of 18/11: panel exons
# with coverage >= 5 in at least 90% of the patients. usage: python pdx_gene_ranking.py > stjude/genes.log
import sys, json, os, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
import logan_psi as L
D = RADICE + ''; P = L.P; seg = P.segno.values; ne = len(P); rk = stats.rankdata
S = pd.read_csv(D + 'stjude/splicing_samples.tsv', sep='\t'); inc = {}; sk = {}; tipo = {}
for r in S.itertuples():
    f = D + f'stjude/psi/{r.run_accession}.json'
    if not os.path.exists(f): continue
    q = json.load(open(f))
    if 'errore' in q: continue
    inc[r.paz] = inc.get(r.paz, 0) + np.array([q[str(n)][0] for n in range(ne)]); sk[r.paz] = sk.get(r.paz, 0) + np.array([q[str(n)][1] for n in range(ne)]); tipo[r.paz] = r._2
paz = sorted(inc); I = np.array([inc[p] for p in paz]); K = np.array([sk[p] for p in paz]); t = np.array([tipo[p] for p in paz])
cov = (I + K) >= 5; ev = cov.mean(0) >= .9; psi = np.where(cov, I / np.maximum(I + K, 1e-9), np.nan); ori = np.where(seg > 0, psi, 1 - psi)[:, ev]
sc = np.where((~np.isnan(ori)).sum(1) >= 8, np.nanmean(ori, 1), np.nan); ok = ~np.isnan(sc); print('pazienti', int(ok.sum()), pd.Series(t[ok]).value_counts().to_dict(), '| esoni', int(ev.sum()))
C = pd.read_csv(D + 'stjude/paz_Tumor.tsv', sep='\t', index_col=0); sym = C.pop('symbol'); C = C[[c for c in C.columns if not (c.startswith('SJOS') and c.endswith('|EWS'))]]      # SJOS030605 appears twice (once with a wrong EWS label, excluded since 17/11)
cpm = np.log2(C / C.sum(0) * 1e6 + 1); cpm.columns = [c.split('|')[0] for c in cpm.columns]; assert cpm.columns.is_unique
pz = [p for p, o in zip(paz, ok) if o]; M = cpm[pz].T; M.columns = sym.reindex(M.columns).values; M = M.loc[:, ~M.columns.duplicated()]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; y = sc[ok]; tt = t[ok]; print('geni espressi', M.shape[1])
def tutti(Mx, yx, cov):
    Z = np.column_stack([np.ones(len(Mx))] + cov); Rg = Mx.rank().values; Rg = Rg - Z @ np.linalg.lstsq(Z, Rg, rcond=None)[0]; ry = rk(yx); ry = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return pd.Series((Rg * ry[:, None]).sum(0) / np.sqrt((Rg ** 2).sum(0) * (ry ** 2).sum()), index=Mx.columns)
for nome, idx, cov in [('tutti i pazienti, semplice', np.ones(len(y), bool), []), ('(a) tutti i pazienti, tipo di tumore fermo', np.ones(len(y), bool), [(tt == 'RMS').astype(float), (tt == 'EWS').astype(float)]), ('(b) solo rabdomiosarcomi', tt == 'RMS', [])]:
    Mx = M[idx]; Mx = Mx.loc[:, Mx.std() > 0]; c = tutti(Mx, y[idx], [v[idx] for v in cov]); riga = f'{nome} ({int(idx.sum())} pazienti):'
    for g in ['MBNL1', 'MBNL2']: riga += f' {g} {c[g]:+.3f}, posizione {int((c <= c[g]).sum())} su {len(c)} ({(c <= c[g]).mean() * 100:.2f}%) |'
    print(riga); print('     i 15 più negativi:', ', '.join(f'{a} {b:+.2f}' for a, b in c.sort_values().head(15).items()))
