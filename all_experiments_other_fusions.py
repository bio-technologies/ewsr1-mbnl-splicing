import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Systematic search, nine other fusions (rule in the work log, 29-30/11/2026, written before measurements): complete set of experiments
# public ones in which the fusion is silenced. Merges:
#   (a) the 26 already reported: other_fusions/result.csv (other sarcomas) and leukemia_fusions/result2.csv (leukemias and prostate), type "perdita", with measurable S;
#   (b) the experiments of the archive up to 2019 with at least 2 versus 2 (leukemia_fusions/groups.csv, type "perdita"; T and S from signature_results.pkl),
#       if the study is not already in (a) or in (c);
#   (c) the new ones from the exhaustive search: all_experiments/other_fusions/result.csv (from all_experiments_evaluate.py all_experiments/other_fusions), type "verdetto".
# Validity of the new ones (specified before measurements): where samples are in ARCHS4 (all_experiments/other_fusions/expression.csv), valid if one of the two genes of the
# fusion decreases by at least 1 log2; otherwise "not verifiable" and the experiment stays in the count.
# Per fusion: experiments, studies, T < 0, median S, per-study z (Stouffer, one value per study).
# usage: python all_experiments_other_fusions.py -> stdout, all_experiments/other_fusions/combined.csv, all_experiments/other_fusions/per_fusion.csv
import sys, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 260); pd.set_option('display.max_columns', 30); pd.set_option('display.max_colwidth', 70)
D = RADICE; C = D + 'all_experiments/other_fusions/'
ORD = ['EWSR1::ATF1', 'FUS::DDIT3', 'SS18::SSX', 'PAX3::FOXO1', 'ASPSCR1::TFE3', 'RUNX1::RUNX1T1', 'KMT2A::AFF1', 'PML::RARA', 'TMPRSS2::ERG']
GENI = {'EWSR1::ATF1': ['EWSR1'], 'FUS::DDIT3': [], 'SS18::SSX': ['SS18', 'SSX1', 'SSX2'], 'PAX3::FOXO1': ['PAX3', 'FOXO1'], 'ASPSCR1::TFE3': ['ASPSCR1', 'TFE3'],
        'RUNX1::RUNX1T1': ['RUNX1', 'RUNX1T1'], 'KMT2A::AFF1': ['KMT2A', 'AFF1'], 'PML::RARA': ['PML', 'RARA'], 'TMPRSS2::ERG': ['ERG', 'TMPRSS2']}
f = pd.read_csv(D + 'other_fusions/result.csv'); f = f[(f.tipo == 'perdita') & f.S.notna()].copy()
f['fusione'] = f.tumore.map({'ccs': 'EWSR1::ATF1', 'mls': 'FUS::DDIT3', 'syn': 'SS18::SSX', 'arms': 'PAX3::FOXO1', 'asps': 'ASPSCR1::TFE3'})
g = pd.read_csv(D + 'leukemia_fusions/result2.csv'); g = g[(g.tipo == 'perdita') & g.S.notna()].copy()
g['fusione'] = g.tumore.map({'RUNX1-RUNX1T1': 'RUNX1::RUNX1T1', 'PML-RARA': 'PML::RARA', 'MLL-AF4': 'KMT2A::AFF1', 'TMPRSS2-ERG': 'TMPRSS2::ERG'})
a = pd.concat([f, g], ignore_index=True); a = a[a.fusione.notna()]
# SRP293797 ("fetal model, CRISPR"): the KMT2A::AFF1 fusion is created in cells that lack it, not silenced (error of 24/11, found on 30/11)
CREATA = a[a.studio == 'SRP293797']; a = a[a.studio != 'SRP293797']
if len(CREATA): print('a parte, fusione creata (non spenta): %s T %+.2f S %+.2f' % (CREATA.studio.iloc[0], CREATA['T'].iloc[0], CREATA.S.iloc[0]))
A = pd.DataFrame(dict(origine='già riportati (26)', fusione=a.fusione, studio=a.studio, esperimento=a.confronto, esoni=a.eventi, T=a['T'], S=a.S, p_neg=a.p_neg, validita='non controllata'))
n = pd.read_csv(C + 'result.csv'); n['fusione'] = n.esperimento.str.split(' | ', regex=False).str[0]; n['nome'] = n.esperimento.str.split(' | ', regex=False).str[1]
E = pd.read_csv(C + 'expression.csv').set_index(['studio', 'esperimento']) if _os.path.exists(C + 'expression.csv') else pd.DataFrame()
def validita(r):
    if 'degradazione' in r.esperimento: return 'non verificabile (degradazione della proteina)'
    if not len(E) or (r.studio, r.esperimento) not in E.index: return 'non verificabile (espressione non disponibile)'
    e = E.loc[(r.studio, r.esperimento)]; v = {k: e[k] for k in GENI[r.fusione] if k in e.index and pd.notna(e[k])}
    if not v: return 'non verificabile (espressione non disponibile)'
    k = min(v, key=v.get); return ('valido' if v[k] <= -1 else 'non verificabile') + ' (%s %+.2f)' % (k, v[k])
n['validita'] = [validita(r) for r in n.itertuples()]
nv = n[(n.tipo == 'verdetto') & n['T'].notna()]
N = pd.DataFrame(dict(origine='ricerca a tappeto', fusione=nv.fusione, studio=nv.studio, esperimento=nv.nome, esoni=nv.esoni, T=nv['T'], S=nv.S, p_neg=nv.p_neg, validita=nv.validita))
q = pd.read_csv(D + 'leukemia_fusions/groups.csv'); q = q[q.tipo == 'perdita']; O = pd.read_pickle(D + 'signature_results.pkl')
q = q.merge(O[['T', 'S', 'n_ev', 'nt', 'nc']], left_on='id', right_index=True, how='left')
q['fus'] = q.fusione.map({'MLL-AF4': 'KMT2A::AFF1', 'RUNX1-RUNX1T1': 'RUNX1::RUNX1T1', 'PAX3-FOXO1': 'PAX3::FOXO1', 'SS18-SSX': 'SS18::SSX'})
print('archivio fino al 2019, esperimenti di perdita:'); print(q[['fusione', 'studio', 'linea', 'nt', 'nc', 'n_ev', 'T', 'S']].round(2).to_string(index=False))
q = q[q.fus.notna() & (q.nt >= 2) & (q.nc >= 2) & q['T'].notna() & ~q.studio.isin(set(A.studio) | set(n.studio))]
B = pd.DataFrame(dict(origine='archivio fino al 2019', fusione=q.fus, studio=q.studio, esperimento=q.linea + ' (' + q.nota.fillna('') + ')', esoni=q.n_ev, T=q['T'], S=q.S,
                      p_neg=stats.t.cdf(q['T'], q.n_ev - 1), validita='non controllata'))
T = pd.concat([A, B, N], ignore_index=True); T['z'] = stats.norm.ppf(T.p_neg.clip(1e-12, 1 - 1e-12)); T.round(6).to_csv(C + 'combined.csv', index=False)
print('\nNUOVI DELLA RICERCA A TAPPETO'); print(n[['studio', 'esperimento', 'tipo', 'n', 'esoni', 'T', 'p_neg', 'S', 'verso_adulto', 'MBNL1', 'MBNL2', 'validita']].round(3).to_string(index=False))
nl = n[n['T'].isna()]
if len(nl): print('non leggibili (meno di 10 esoni):', '; '.join(nl.esperimento))
righe = []
for fu in ORD:
    t = T[T.fusione == fu]
    if not len(t): righe.append(dict(fusione=fu, esperimenti=0)); continue
    zs = t.groupby('studio').z.mean(); z = zs.sum() / np.sqrt(len(zs))
    righe.append(dict(fusione=fu, esperimenti=len(t), studi=t.studio.nunique(), gia_riportati=int((t.origine == 'già riportati (26)').sum()), archivio=int((t.origine == 'archivio fino al 2019').sum()),
                      nuovi=int((t.origine == 'ricerca a tappeto').sum()), T_negativi=int((t['T'] < 0).sum()), S_mediano=t.S.median(), S_mediano_prima=t[t.origine == 'già riportati (26)'].S.median(),
                      z_per_studio=z, p=stats.norm.cdf(z), supera=bool(len(t) >= 3 and t.studio.nunique() >= 2 and (t['T'] < 0).mean() >= .7 and t.S.median() <= -.40)))
P = pd.DataFrame(righe); P.round(6).to_csv(C + 'per_fusion.csv', index=False)
print('\nPER FUSIONE (tutti gli esperimenti pubblici di spegnimento leggibili)'); print(P.round(3).to_string(index=False))
print('\nin tutto: %d esperimenti di %d studi (prima: %d di %d) | fusioni con S mediano <= -0,40, almeno 3 esperimenti di 2 studi e T < 0 nel 70%%: %s' % (
    len(T), T.studio.nunique(), len(A), A.studio.nunique(), ', '.join(P[P.supera == True].fusione) or 'nessuna'))
print('S mediano dei mediani per fusione: %+.3f | intervallo dei mediani: da %+.3f a %+.3f' % (P.S_mediano.median(), P.S_mediano.min(), P.S_mediano.max()))
