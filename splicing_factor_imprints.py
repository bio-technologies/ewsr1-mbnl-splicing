import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test F (rule in the work log, 19/11/2026, 15:47): does the splicing shift across all exons resemble the MBNL footprint
# more than that of other splicing proteins? recount3 junction files per study (r3/). usage: python splicing_factor_imprints.py scarica | valuta > test_f.log
import sys, os, gzip, pickle, re, subprocess, numpy as np, pandas as pd
from scipy.io import mmread
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; pd.set_option('display.width', 250)
C = pickle.load(open(D + 'contrasts.pkl', 'rb')); EW = [27776, 34706, 35762, 85939, 85938, 107190, 130471, 155394, 155404, 155396]
ALTRI = {'MBNL2 (A-498)': 'SRP077885', 'HNRNPC a': 'ERP001458', 'HNRNPC b': 'SRP049607', 'HNRNPC c': 'SRP065825', 'HNRNPA1': 'SRP149970', 'HNRNPF': 'SRP010280', 'HNRNPK': 'SRP111756', 'HNRNPL': 'SRP063510', 'HNRNPM': 'SRP041962', 'PTBP1': 'SRP124244', 'QKI': 'SRP038702', 'RBM17': 'SRP126064', 'RBM25': 'SRP144520', 'SF3B1': 'SRP126849', 'SRSF1 a': 'SRP126849', 'SRSF1 b': 'SRP005342', 'SRSF3': 'SRP104405', 'U2AF1': 'SRP160510'}
GENE = {k: re.sub(r' .*', '', k).replace('(A-498)', '') for k in ALTRI}
def scegli(nome, studio):      # the oriented comparison of the study with that gene in the label and more samples
    g = GENE[nome].split()[0]; q = C[(C.study == studio) & C.orientato & C.trattato.astype(str).str.contains(g, case=False)]
    return None if not len(q) else (q.nt + q.nc).idxmax()
studi = sorted(set(C.loc[EW, 'study']) | set(ALTRI.values()))
if sys.argv[1] == 'scarica':
    for s in studi:
        for e in ('MM', 'RR', 'ID'):
            f = D + f'r3/{s}.{e}.gz'
            if not os.path.exists(f): subprocess.run(['curl', '-s', '-L', '-m', '600', '-o', f, f'https://duffel.rail.bio/recount3/human/data_sources/sra/junctions/{s[-2:]}/{s}/sra.junctions.{s}.ALL.{e}.gz'])
        print(s, {e: os.path.getsize(D + f'r3/{s}.{e}.gz') // 1024 for e in ('MM', 'RR', 'ID')}, 'KB', flush=True)
    raise SystemExit
T = pd.read_parquet(D + 'signature_all_exons.parquet').reset_index(drop=True); cache = {}
def carica(s):
    if s not in cache:
        rr = pd.read_csv(D + f'r3/{s}.RR.gz', sep='\t', usecols=['chromosome', 'start', 'end', 'strand']); mm = mmread(gzip.open(D + f'r3/{s}.MM.gz', 'rb')).tocsr(); ids = gzip.open(D + f'r3/{s}.ID.gz', 'rt').read().split()[1:]
        pos = {(c, a, b, sd): i for i, (c, a, b, sd) in enumerate(zip(rr.chromosome, rr.start, rr.end, rr.strand))}; col = {str(x): j for j, x in enumerate(ids)}
        ix = np.array([[pos.get((r.chr, r.a, r.b, r.strand), -1), pos.get((r.chr, r.c, r.d, r.strand), -1), pos.get((r.chr, r.a, r.d, r.strand), -1)] for r in T.itertuples()]); cache[s] = (mm, col, ix)
    return cache[s]
def delta(cid):
    r = C.loc[cid]; mm, col, ix = carica(r.study); out = []
    for ids in (r.ids_t, r.ids_c):
        j = [col[str(x)] for x in ids if str(x) in col]
        if not j: return None
        v = np.asarray(mm[:, j].sum(1)).ravel(); g = lambda k: np.where(ix[:, k] >= 0, v[np.maximum(ix[:, k], 0)], 0.0); out.append(((g(0) + g(1)) / 2, g(2)))
    (it, kt), (ic, kc) = out; ok = (it + kt >= 20) & (ic + kc >= 20); d = np.full(len(T), np.nan); d[ok] = it[ok] / (it[ok] + kt[ok]) - ic[ok] / (ic[ok] + kc[ok]); return d
F = {'MBNL1+2 (riferimento)': T.dKD.where(T[['dKD_293T', 'dKD_HeLa']].notna().all(axis=1)).values}
for nome, studio in ALTRI.items():
    cid = scegli(nome, studio)
    if cid is None: print('nessun confronto per', nome); continue
    try: d = delta(cid)
    except Exception as e: print('errore', nome, str(e)[:80]); continue
    if d is not None and np.isfinite(d).sum() >= 300: F[nome] = d; print(f'impronta {nome}: confronto {cid} ({C.loc[cid, "nt"]}v{C.loc[cid, "nc"]}), esoni valutabili {int(np.isfinite(d).sum())} | {str(C.loc[cid, "trattato"])[:50]}')
    else: print('impronta non usabile:', nome)
R = []
for cid in EW:
    try: d = delta(cid)
    except Exception as e: print('errore Ewing', cid, str(e)[:80]); continue
    if d is None or np.isfinite(d).sum() < 300: print('Ewing non valutabile', cid); continue
    r = dict(confronto=f'{C.loc[cid, "study"]} {str(C.loc[cid, "trattato"])[:22]}', n=int(np.isfinite(d).sum()))
    for nome, f in F.items():
        m = np.isfinite(d) & np.isfinite(f); r[nome] = stats.spearmanr(d[m], f[m])[0] if m.sum() >= 150 else np.nan
    R.append(r)
R = pd.DataFrame(R).set_index('confronto'); nomi = [c for c in R.columns if c != 'n']; print('\ncorrelazioni (Spearman) tra lo spostamento nell Ewing e ogni impronta:'); print(R.round(2).T.to_string()); R.to_csv(D + 'test_f.csv')
rif = 'MBNL1+2 (riferimento)'; altri = [c for c in nomi if c != rif and not c.startswith('MBNL2')]; prima = (R[rif] <= R[altri].min(axis=1)); ind = R.get('MBNL2 (A-498)')
med = R[nomi].median().sort_values(); print('\nmediane per impronta:'); print(med.round(3).to_string())
print(f'\nimpronte usabili oltre a MBNL: {len(altri)} | riferimento con la correlazione più negativa in {int(prima.sum())} confronti su {len(R)} | impronta indipendente negativa in {int((ind < 0).sum()) if ind is not None else "-"} su {len(R)} | massimo |mediana| tra le altre: {med[altri].abs().max():.3f} ({med[altri].abs().idxmax()}) contro MBNL {abs(med[rif]):.3f}')
spec = len(altri) >= 8 and prima.mean() >= .7 and ind is not None and (ind < 0).mean() >= .7; tante = med[altri].abs().max() > abs(med[rif]); print('PROVA F:', 'MBNL SPECIFICA' if spec else ('UNA TRA LE TANTE' if tante else 'MISTO'))
