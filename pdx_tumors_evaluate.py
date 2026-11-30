import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test TOPO2 (rule in the work log, 10:27 of 22/11/2026; criterion unchanged since 17/11): pediatric tumors in mice (GSE318841)
# read in full on Azure. usage: python pdx_tumors_evaluate.py > results/pdx_tumors.log
import sys, os, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); D = RADICE + ''; rk = stats.rankdata
seg = pd.read_csv(D + 'signature_panel.csv').segno.values; S = pd.read_csv(D + 'pdx_tumors/runs.tsv', sep='\t'); A = {}; tipo = {}; nfile = 0; lett = {}
for r in S.itertuples():
    for m in (1, 2):
        f = D + f'pdx_tumors/results/{r.run_accession}_{m}.json'
        if not os.path.exists(f): continue
        q = json.load(open(f)); nfile += 1; d = A.setdefault(r.paz, {}); tipo[r.paz] = r._2; lett[r.paz] = lett.get(r.paz, 0) + q['letture']
        for k, v in q['c'].items(): d[k] = d.get(k, 0) + v
print(f'file letti {nfile} su {2 * len(S)} | pazienti {len(A)} | letture per paziente (mediana) {np.median(list(lett.values())) / 1e6:.0f} milioni')
paz = sorted(A); t = np.array([tipo[p] for p in paz])
I = np.array([[A[p].get(f'P|{n}|inc', 0) for n in range(32)] for p in paz]); K = np.array([[A[p].get(f'P|{n}|sk', 0) for n in range(32)] for p in paz])
cov = (I + K) >= 10; ev = cov.mean(0) >= .9; print(f'esoni con copertura >= 10 in almeno il 90% dei pazienti: {int(ev.sum())} (ne servono 10; il 17/11 erano 5)')
psi = np.where(cov, I / np.maximum(I + K, 1e-9), np.nan); ori = np.where(seg > 0, psi, 1 - psi)[:, ev]
sc = np.where((~np.isnan(ori)).sum(1) >= 8, np.nanmean(ori, 1), np.nan); ok = ~np.isnan(sc)
if ev.sum() < 10: print('-> NON VALUTABILE'); sys.exit()
C = pd.read_csv(D + 'stjude/paz_Tumor.tsv', sep='\t', index_col=0); sym = C.pop('symbol'); C = C[[c for c in C.columns if not (c.startswith('SJOS') and c.endswith('|EWS'))]]
cpm = np.log2(C / C.sum(0) * 1e6 + 1); cpm.columns = [c.split('|')[0] for c in cpm.columns]
pz = [p for p, o in zip(paz, ok) if o and p in cpm.columns]; ix = [paz.index(p) for p in pz]; y = sc[ix]; tt = t[ix]
M = cpm[pz].T; M.columns = sym.reindex(M.columns).values; M = M.loc[:, ~M.columns.duplicated()]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]
print(f'pazienti con punteggio ed espressione: {len(pz)} {pd.Series(tt).value_counts().to_dict()} | geni espressi {M.shape[1]}')
print('punteggio mediano per tipo:', {k: round(float(np.median(y[tt == k])), 3) for k in sorted(set(tt))})
r1 = stats.spearmanr(y, M['MBNL1'])[0]; r2 = stats.spearmanr(y, M['MBNL2'])[0]
print(f'\nVALIDITA\': punteggio contro MBNL1 {r1:+.3f}, MBNL2 {r2:+.3f} (attesa <= -0,2 per una delle due) -> {"PASSA" if min(r1, r2) <= -.2 else "NON PASSA"}')
e = tt == 'EWS'; u = stats.mannwhitneyu(y[e], y[~e], alternative='greater'); au = u[0] / (e.sum() * (~e).sum())
print(f'CRITERIO: Ewing ({int(e.sum())}) piu\' alto degli altri sarcomi ({int((~e).sum())}): AUROC {au:.3f} (attesa >= 0,75), p a una coda {u[1]:.4f} -> {"PASSA" if au >= .75 and u[1] < .05 else "NON PASSA"}')
for a, b in (('EWS', 'RMS'), ('EWS', 'OST'), ('RMS', 'OST')):
    uu = stats.mannwhitneyu(y[tt == a], y[tt == b]); print(f'   {a} contro {b}: AUROC {uu[0] / ((tt == a).sum() * (tt == b).sum()):.2f}, p a due code {uu[1]:.4f}')
def tutti(Mx, yx, cv):
    Z = np.column_stack([np.ones(len(Mx))] + cv); Rg = Mx.rank().values; Rg = Rg - Z @ np.linalg.lstsq(Z, Rg, rcond=None)[0]; ry = rk(yx); ry = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return pd.Series((Rg * ry[:, None]).sum(0) / np.sqrt((Rg ** 2).sum(0) * (ry ** 2).sum()), index=Mx.columns)
print('\n== (a) MBNL1 fra tutti i geni (replica se nel 2% piu\' estremo a tipo di tumore fermo)')
for nome, idx, cv in [('semplice', np.ones(len(y), bool), []), ('tipo di tumore fermo', np.ones(len(y), bool), [(tt == 'RMS').astype(float), (tt == 'EWS').astype(float)]), ('solo rabdomiosarcomi', tt == 'RMS', []), ('solo Ewing', tt == 'EWS', [])]:
    Mx = M[idx]; Mx = Mx.loc[:, Mx.std() > 0]; c = tutti(Mx, y[idx], [v[idx] for v in cv]); riga = f'{nome} ({int(idx.sum())}):'
    for g in ['MBNL1', 'MBNL2']: riga += f' {g} {c[g]:+.3f}, posizione {int((c <= c[g]).sum())} su {len(c)} ({(c <= c[g]).mean() * 100:.2f}%) |'
    print(riga); print('     i 10 piu\' negativi:', ', '.join(f'{a} {b:+.2f}' for a, b in c.sort_values().head(10).items()))
print('\n== (b) RNA di fusione diretto nei tumori di Ewing')
for p in [p for p in paz if tipo[p] == 'EWS']:
    d = A[p]; fj = sorted(((v, k) for k, v in d.items() if k[0] == 'F' and v >= 3), reverse=True); ew = np.mean([d.get(f'N|EWSR1|{i}-{i + 1}', 0) for i in range(1, 7)]); F = fj[0][0] if fj else 0
    s_ = sc[paz.index(p)]; print(f'  {p}: {", ".join(f"{k[2:]} {v:.0f}" for v, k in fj[:3]) or "nessuna"} | F/EWSR1 {F / max(ew, 1):.3f} | punteggio {s_:.3f} | MBNL1 {M.loc[p, "MBNL1"] if p in M.index else float("nan"):.2f} | MBNL2 {M.loc[p, "MBNL2"] if p in M.index else float("nan"):.2f}')
ep = [p for p in pz if tipo[p] == 'EWS']; lf = np.array([np.log2((max([v for k, v in A[p].items() if k[0] == 'F'] or [0]) + .25) / (np.mean([A[p].get(f'N|EWSR1|{i}-{i + 1}', 0) for i in range(1, 7)]) + 1)) for p in ep])
if len(ep) >= 5: print(f'  {len(ep)} Ewing: log F contro punteggio {stats.spearmanr(lf, [sc[paz.index(p)] for p in ep])[0]:+.2f} | MBNL1 {stats.spearmanr(lf, M.loc[ep, "MBNL1"])[0]:+.2f} | MBNL2 {stats.spearmanr(lf, M.loc[ep, "MBNL2"])[0]:+.2f}')
nf = [(p, tipo[p], max([v for k, v in A[p].items() if k[0] == 'F'] or [0])) for p in paz if tipo[p] != 'EWS']; print('  non Ewing con giunzione di fusione >= 3:', [(a, b, round(c_, 1)) for a, b, c_ in nf if c_ >= 3] or 'nessuno')
print('\n== (c) recettore dell\'insulina, quota di forma B (esone 11 incluso), copertura >= 10')
for k in sorted(set(t)):
    v = [A[p].get('B|INSR11|inc', 0) / (A[p].get('B|INSR11|inc', 0) + A[p].get('B|INSR11|sk', 0)) for p in paz if tipo[p] == k and A[p].get('B|INSR11|inc', 0) + A[p].get('B|INSR11|sk', 0) >= 10]
    print(f'  {k}: {len(v)} pazienti, mediana {np.median(v) if v else float("nan"):.2f} (da {min(v) if v else float("nan"):.2f} a {max(v) if v else float("nan"):.2f})')
ins = np.array([A[p].get('B|INSR11|inc', 0) / max(A[p].get('B|INSR11|inc', 0) + A[p].get('B|INSR11|sk', 0), 1e-9) if A[p].get('B|INSR11|inc', 0) + A[p].get('B|INSR11|sk', 0) >= 10 else np.nan for p in pz]); g = ~np.isnan(ins)
print(f'  forma B contro MBNL1 ({int(g.sum())} pazienti): Spearman {stats.spearmanr(ins[g], M["MBNL1"].values[g])[0]:+.2f} | contro punteggio {stats.spearmanr(ins[g], y[g])[0]:+.2f}')
pd.DataFrame({'paz': pz, 'tipo': tt, 'punteggio': y, 'MBNL1': M['MBNL1'].values, 'MBNL2': M['MBNL2'].values, 'INSR_B': ins}).to_csv(D + 'results/pdx_tumors.csv', index=False)
