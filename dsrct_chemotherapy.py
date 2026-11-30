import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test CHE (rule in the work log, 23:53 of 22/11/2026): French DSRCT, untreated versus already treated with chemotherapy. usage: python dsrct_chemotherapy.py > results/chemotherapy.log
import sys, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); P = pd.read_csv(RADICE + 'dsrct_cohorts/gr_bulk/patients_s.tsv', sep='\t'); nt = (P.chemio == 0).values; print('non trattati', int(nt.sum()), '| trattati', int((~nt).sum()))
def res(v, cs): X = np.column_stack([np.ones(len(v))] + [stats.rankdata(c) for c in cs]); r = stats.rankdata(v); return r - X @ np.linalg.lstsq(X, r, rcond=None)[0]
def mw(v, alt): u, p = stats.mannwhitneyu(v[nt], v[~nt], alternative=alt); return u / nt.sum() / (~nt).sum(), p
a, p = mw(P.att.values, 'greater'); a2, p2 = mw(res(P.att, [P.norm]), 'greater'); print(f'attivita\' del gene di fusione piu\' alta nei non trattati: AUROC {a:.2f}, p a una coda {p:.3f} (atteso < 0,05) | con cellule normali ferme AUROC {a2:.2f}, p {p2:.3f} (atteso < 0,05) -> {"SOSTENUTA" if p < .05 and p2 < .05 else "non sostenuta"}')
for g, alt in (('MBNL2', 'less'), ('MBNL1', 'less'), ('pro', 'greater'), ('norm', 'two-sided'), ('pur', 'two-sided')): a, p = mw(P[g].values, alt); print(f'   {g}: AUROC {a:.2f} (non trattati contro trattati), p {p:.3f} ({alt})')
a, p = mw(res(P.MBNL2, [P.att]), 'less'); print(f'   MBNL2 con l\'attivita\' ferma: AUROC {a:.2f}, p {p:.3f}'); a, p = mw(res(P.MBNL2, [P.pro]), 'less'); print(f'   MBNL2 con la proliferazione ferma: AUROC {a:.2f}, p {p:.3f}')
print('   valori dei 5 non trattati (att, MBNL1, MBNL2, pro):'); print(P[nt][['P', 'att', 'MBNL1', 'MBNL2', 'pro', 'norm']].round(2).to_string(index=False)); print('   mediane dei trattati:', P[~nt][['att', 'MBNL1', 'MBNL2', 'pro', 'norm']].median().round(2).to_dict())
