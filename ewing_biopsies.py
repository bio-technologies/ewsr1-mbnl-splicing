import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test EWB (rule in the work log, 22:05 of 21/11/2026): among the patient Ewing tumor biopsies (SRP680353), the
# does the panel score follow MBNL1? usage: python ewing_biopsies.py > results/biopsies.log
import sys, os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''
pd.set_option('display.width', 250)
R = pd.read_csv(D + 'trabectedin_runs.csv', dtype={'paz': str}); seg = pd.read_csv(D + 'signature_panel.csv').segno.values
c = pd.read_csv(D + 'trab/SARC037_expected_counts.txt.gz', sep='\t', index_col=0)
c.index = [i.split('_', 1)[1] if '_' in i else i for i in c.index]; c = c.groupby(level=0).sum()
M = {'003': '001003_', '013': '01013', '016': '19016', '029': '019_029', '032': '01032', '038': '001_038', '025-031': '025_031'}
U = []; COV = {}
for (paz, fase), g in R.groupby(['paz', 'fase']):
    a = np.zeros(32); b = np.zeros(32)
    for run in g.run_accession:
        f = D + (f'trabectedin_biopsies/{run}_1.json' if (os.environ.get('PIENE') or 'piene' in __import__('sys').argv) else f'trab/{run}.json')
        if not os.path.exists(f): continue
        q = json.load(open(f))
        if 'errore' in q: continue
        for n in range(32): a[n] += q[str(n)][0]; b[n] += q[str(n)][1]
    COV[(paz, fase)] = (a, b); U.append((paz, fase))
C = np.array([COV[u][0] + COV[u][1] for u in U]); fisso = (C >= 10).mean(axis=0) >= .9
print(f'{len(U)} unita\' malato x fase | esoni con copertura >= 10 nel 90% delle unita\': {int(fisso.sum())} (ne servono 10)')
rows = []
for u in U:
    a, b = COV[u]; ok = fisso & (a + b >= 10)
    sc = float(np.mean(np.where(seg[ok] > 0, a[ok] / (a[ok] + b[ok]), 1 - a[ok] / (a[ok] + b[ok])))) if ok.sum() >= .8 * fisso.sum() and fisso.sum() >= 10 else np.nan
    k = M.get(u[0]); cols = [x for x in c.columns if k and k in x and (('Pre' in x) if u[1] == 'Pre' else ('Po' in x))]
    rows.append(dict(paz=u[0], fase=u[1], esoni=int(ok.sum()), punteggio=sc, cols=len(cols), _c=cols))
T = pd.DataFrame(rows); V = T[T.punteggio.notna() & (T.cols > 0)].reset_index(drop=True)
print(T.drop(columns='_c').round(3).to_string(index=False))
if fisso.sum() < 10 or len(V) < 10: print(f'\n-> NON VALUTABILE ({len(V)} unita\' con punteggio ed espressione)'); sys.exit()
X = pd.DataFrame({i: c[r._c].sum(1) for i, r in V.iterrows()}); X = np.log2(X / X.sum() * 1e6 + 1)
G = X[(2 ** X - 1).median(1) >= 10]; s = V.punteggio.values
rs = np.array([spearmanr(v, s)[0] for v in G.values]); RS = pd.Series(rs, index=G.index).dropna()
r1 = float(RS['MBNL1']); rg = np.random.default_rng(0)
p = float(np.mean([spearmanr(rg.permutation(G.loc['MBNL1'].values), s)[0] <= r1 for _ in range(20000)]))
pos = float((RS <= r1).mean())
print(f'\n{len(V)} unita\' ({V.paz.nunique()} malati), {len(RS)} geni espressi')
print(f'punteggio contro MBNL1: Spearman {r1:+.3f}, p di permutazione a una coda {p:.4f} | posizione fra tutti i geni (lato negativo): '
      f'{int((RS <= r1).sum())} su {len(RS)} ({100 * pos:.2f}%)')
print(f'-> lettura fissata prima (<= -0,45, p < 0,05, nel 5% piu\' estremo): {"SEGNALE" if r1 <= -.45 and p < .05 and pos <= .05 else "NO"}')
print(f'\n== descrittivi\nMBNL2 {RS["MBNL2"]:+.3f} (posizione {100 * (RS <= RS["MBNL2"]).mean():.1f}%)')
pre = V[V.fase == 'Pre']; print(f'solo biopsie "prima" ({len(pre)} malati): MBNL1 {spearmanr(G.loc["MBNL1", pre.index], pre.punteggio)[0]:+.3f}')
po = V[V.fase != 'Pre']; print(f'solo biopsie "dopo" ({len(po)}): MBNL1 {spearmanr(G.loc["MBNL1", po.index], po.punteggio)[0]:+.3f}')
H = json.load(open(D + 'stjude_cloud/signature_h.json')); kn = [k for k in H if 'norm' in k.lower()]
if kn:
    gn = [g for g in H[kn[0]] if g in G.index]; z = G.loc[gn]; nrm = ((z.sub(z.mean(1), axis=0)).div(z.std(1) + 1e-9, axis=0)).mean(0).values
    res = lambda y: (lambda ry, rn: ry - np.polyval(np.polyfit(rn, ry, 1), rn))(rankdata(y), rankdata(nrm))
    print(f'cellule normali ({len(gn)} geni) tenute ferme: MBNL1 {np.corrcoef(res(G.loc["MBNL1"].values), res(s))[0, 1]:+.3f} | punteggio contro cellule normali {spearmanr(nrm, s)[0]:+.3f}')
print('primi 15 geni (piu\' negativi):', ', '.join(RS.sort_values().index[:15]))
V.drop(columns='_c').assign(MBNL1=G.loc['MBNL1'].values, MBNL2=G.loc['MBNL2'].values).to_csv(D + ('results/biopsies.csv' if (os.environ.get('PIENE') or 'piene' in __import__('sys').argv) else 'results/biopsies.csv'), index=False)
