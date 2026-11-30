import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Note S2 of the paper: the few tumor cells with the fusion program almost silenced have more MBNL2, in three collections of only
# Ewing sarcoma tumor cells (tumors in mice and derived cultures): GSE200529 (dsrct_cohorts/q_ewing_ES.json), Curie GSE130024
# (curie_pdx/q_curie.json), St. Jude GSE319124 (single_cell_pdx/q_ewing.json). Each valid sample has a z of MBNL2 against 100 sets of genes at
# chance (fusion_low_cells.py). Here the three cohorts are combined with Stouffer (unweighted), counting each patient (or tumor) only once:
# patient z = mean of the z of its samples; collection z = Stouffer over the patients; then Stouffer over the three collections.
# The per-sample count and the mixed one are also reported (per sample in GSE200529, per patient in GSE319124: it is the count that
# gave p = 0,0008 in version 8 of the paper, wrong because it mixes the two levels).
# usage: python note_s2_stouffer.py > results/note_s2.log
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE
def validi(f):
    R = pd.DataFrame(json.load(open(D + f, encoding='utf-8'))).T
    R = R[R['n_lo'].notna()].copy()
    for c in R.columns:
        if c not in ('tumore', 'protocollo', 'titolo'): R[c] = pd.to_numeric(R[c])
    return R[(R.tenuti <= -.5) & (R.n_lo >= 50)].copy()        # same rule as fusion_low_cells.py
RAC = [('GSE200529 (tumori nel topo, MD Anderson)', 'dsrct_cohorts/q_ewing_ES.json', lambda v: v.tumore),
       ('GSE130024 (tumori nel topo, Institut Curie)', 'curie_pdx/q_curie.json', lambda v: v.tumore),
       ('GSE319124 (tumori nel topo e colture, St. Jude)', 'single_cell_pdx/q_ewing.json', lambda v: v.tumore.str.extract(r'EW(\d+)_')[0])]
zc = []; zp = []
for nome, f, paz in RAC:
    v = validi(f); v['paz'] = paz(v).values
    a = v.z_MBNL2.sum() / np.sqrt(len(v)); m = v.groupby('paz').z_MBNL2.mean(); b = m.sum() / np.sqrt(len(m)); zc.append(a); zp.append(b)
    print(f'{nome}: campioni validi {len(v)}, pazienti {v.paz.nunique()} | z per campione {a:+.3f} | z per paziente {b:+.3f} | z dei pazienti {m.round(3).to_dict()}')
def unisci(z): z = sum(z) / np.sqrt(len(z)); return z, 1 - stats.norm.cdf(z)
npaz = sum(validi(f).pipe(lambda v: paz(v).nunique()) for _, f, paz in RAC)
z, p = unisci(zp); print(f'\nTRE RACCOLTE, PER PAZIENTE ({npaz} pazienti): z {z:+.3f} | p a una coda {p:.4f}')
z, p = unisci(zc); print(f'tre raccolte, per campione: z {z:+.3f} | p {p:.6f}')
z, p = unisci([zc[0], zc[1], zp[2]]); print(f'conto misto della versione 8 (per campione in GSE200529, per paziente in GSE319124): z {z:+.3f} | p {p:.5f}')
