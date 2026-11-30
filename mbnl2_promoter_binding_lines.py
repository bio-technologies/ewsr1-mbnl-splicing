import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test PROM2 (rule in the work log, 29/11/2026): fusion binding at the start of MBNL2 in the 18 ESCLA cell lines (GSE176400)
# go with how much MBNL2 rises when the fusion is silenced? Remote reading of the bigWigs; per-line results in chip/promoter_binding_<line>.pkl.
# usage: python mbnl2_promoter_binding_lines.py  -> results/promoter_binding.log, results/promoter_binding.csv
import sys, re, time, os, pickle, warnings, numpy as np, pandas as pd, pybigtools
from scipy import stats
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings('ignore'); sys.stdout.reconfigure(encoding='utf-8')
W = 200; A0, A1 = 96700000, 99100000; TSS = 97874586
t = open(RADICE + 'cerca_sc/GSE176400.txt', encoding='utf-8').read().split('^SAMPLE'); S = {}
for b in t[1:]:
    ti = re.search(r'!Sample_title = (.*)', b)[1].strip(); u = re.search(r'supplementary_file_1 = (\S+)', b)[1]
    if u != 'NONE': S[ti] = u.replace('ftp://', 'https://')
E = pd.read_csv(RADICE + 'escla/result.csv', index_col=0); E['d2'] = E.MBNL2_spento - E.MBNL2_acceso
G = pd.read_csv(RADICE + 'ggaa.csv', index_col=0)
def leggi(u):
    for k in range(12):
        try:
            b = pybigtools.open(u); ch = b.chroms(); pre = 'chr' if 'chr13' in ch else ''
            assert ch[pre + '3'] == 198022430, 'non hg19'
            return np.nan_to_num(np.array(b.values(pre + '13', A0, A1, bins=(A1 - A0) // W, summary='max', fillna=0)))
        except Exception as e:
            print('riprovo', k, str(e)[:60], flush=True); time.sleep(15)
    return None
def una(lin):
    f = RADICE + f'chip/promoter_binding_{lin}.pkl'
    if os.path.exists(f): return pickle.load(open(f, 'rb'))
    r = {'linea': lin}
    for marca in ('FLI1', 'ERG', 'H3K27ac'):
        u = S.get(f'{lin}_{marca}_ChIPSeq')
        if not u: continue
        v = leggi(u)
        if v is None: continue
        thr = np.quantile(v, .999); h = 2000 if marca != 'H3K27ac' else 1000
        val = float(v[(TSS - h - A0) // W:(TSS + h - A0) // W + 1].max()) / thr
        if marca == 'H3K27ac': r['ac_prom'] = val
        else: r.update(ab=marca, prom=val)
    pickle.dump(r, open(f, 'wb')); print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()}, flush=True); return r
with ThreadPoolExecutor(9) as ex: R = list(ex.map(una, list(E.index)))
R = pd.DataFrame(R).set_index('linea').join(E[['NR0B1', 'NKX2-2', 'd2', 'MBNL2_acceso']]).join(G[['nr0b1']])
R.to_csv(RADICE + 'results/promoter_binding.csv'); pd.set_option('display.width', 200); print(R.round(2).sort_values('d2').to_string())
V = R[(R.nr0b1 >= 1) & ((R.NR0B1 <= -.5) | (R['NKX2-2'] <= -.5))].dropna(subset=['prom', 'd2'])
rc, pc = stats.spearmanr(V.nr0b1, V.NR0B1)
print(f'\nlinee valide {len(V)} | CONTROLLO POSITIVO: attacco a NR0B1 contro calo di NR0B1 {rc:+.2f} (atteso <= -0,5) ->', 'PASSA' if rc <= -0.5 else 'NON PASSA')
r, p = stats.spearmanr(V.prom, V.d2); p1 = p / 2 if r > 0 else 1 - p / 2
print(f'CRITERIO: attacco all\'inizio di MBNL2 contro risposta di MBNL2 {r:+.2f} (p a una coda {p1:.3f}; atteso >= +0,5 e < 0,05) ->', 'INDIZIO DELLA STRADA DIRETTA' if (rc <= -0.5 and r >= 0.5 and p1 < 0.05) else 'NON SOSTENUTO')
print(f"descrittivo: linee con attacco sopra soglia (rapporto >= 1): {int((R.prom >= 1).sum())} su {int(R.prom.notna().sum())} | valide: {int((V.prom >= 1).sum())} su {len(V)}")
va = V.dropna(subset=['ac_prom'])
print(f"descrittivo: H3K27ac all'inizio di MBNL2 contro risposta {stats.spearmanr(va.ac_prom, va.d2)[0]:+.2f}; contro attacco {stats.spearmanr(va.ac_prom, va.prom)[0]:+.2f}; attacco contro MBNL2 di partenza {stats.spearmanr(V.prom, V.MBNL2_acceso)[0]:+.2f}")
