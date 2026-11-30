import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test V4 (DSRCT) and VE4 (Ewing): within the same tumor, do cells with the most active fusion gene have less MBNL1?
# Rules in the work log (19/11/2026: V4 at 00:48; corrected at 00:50: primary comparison = top third versus MIDDLE third of activity;
# second correction of 01:21: condition (c), percentile among genes with the same normal/tumor cell ratio; VE4 at 01:18).
# usage: python single_cell_fusion_activity.py stjude | gr | us | esito            (DSRCT; per-sample results in single_nucleus_atlas/v4.json)
#      python single_cell_fusion_activity.py ewing_sj | ewing_co | ewing_esito   (Ewing; results in single_nucleus_atlas/ewing4.json)
import sys, glob, re, json, os, numpy as np, pandas as pd
from scipy import io, stats, sparse
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
D = RADICE + ''; modo = sys.argv[1]; EW = modo.startswith('ewing'); CACHE = D + ('single_nucleus_atlas/ewing4.json' if EW else 'single_nucleus_atlas/v4.json')
ACC = json.load(open(D + ('ewing14/signature_ewing.json' if EW else 'dsrct_tumors/signature_v.json')))['accesi']; FER = json.load(open(D + 'dsrct_tumors/signature_v_stable.json'))['fermi_tumorali']
IMM = ['PTPRC', 'CD3E', 'CD3D', 'CD2', 'NKG7', 'CD14', 'LYZ', 'CD68', 'CD79A', 'MS4A1']; SOS = ['PECAM1', 'VWF', 'COL1A1', 'COL1A2', 'DCN', 'LUM']; NORM = IMM + SOS + ['HBB', 'HBA1']
def leggi(fm):
    M = io.mmread(fm).tocsc(); ft = pd.read_csv(fm.replace('matrix.mtx', 'features.tsv'), sep='\t', header=None)
    sym = np.array([re.sub('^GRCh38_+', '', str(x)) for x in (ft[1].values if ft.shape[1] > 1 else ft[0].values)]); hum = np.array([not str(x).lower().startswith(('mm10', 'grcm')) for x in ft[0].values]); return M, sym, hum
def terzi(att, strato, rng):
    lo = []; me = []; hi = []
    for s in np.unique(strato):
        ix = np.flatnonzero(strato == s); o = ix[np.lexsort((rng.random(len(ix)), att[ix]))]; k = len(o) // 3
        if k == 0: continue
        lo += list(o[:k]); hi += list(o[-k:]); me += list(o[k:len(o) - k])
    return np.array(lo), np.array(me), np.array(hi)
def confronto(Mc, sym, nt, escl, a_ix, b_ix, rif=None):
    a = np.asarray(Mc[:, a_ix].sum(1)).ravel(); b = np.asarray(Mc[:, b_ix].sum(1)).ravel(); d = {'a': a, 'b': b, 'nt': nt, 'ex': escl}; ag = {'a': 'sum', 'b': 'sum', 'nt': 'all', 'ex': 'any'}
    if rif:
        for k, v in rif.items(): d[k] = v; ag[k] = 'sum'
    S = pd.DataFrame(d, index=sym).groupby(level=0).agg(ag)
    ca = S.a / S.a[S.nt].sum() * 1e6; cb = S.b / S.b[S.nt].sum() * 1e6; l2 = np.log2((ca + 1) / (cb + 1)); me = np.log2((ca + cb) / 2 + 1); cand = S.index[~S.ex]; out = {}
    rap = {}
    if rif:                                     # normal cells / tumor cells ratio for each gene (immune and supporting cells)
        cT = S['T'] / S['T'].sum() * 1e6
        for k in ('imm', 'sos'):
            if k in S and S[k].sum() > 0: rap[k] = np.log2((S[k] / S[k].sum() * 1e6 + 1) / (cT + 1))
    for g in ['MBNL1', 'MBNL2']:
        if g not in S.index: continue
        vic = (me[cand] - me[g]).abs().sort_values().index[:500]; out[g] = float(l2[g]); out['pct_' + g] = float((l2[vic] <= l2[g]).mean() * 100); out['cpm_' + g] = float((ca[g] + cb[g]) / 2)
        if rap:                                 # condition (c): genes with the same normal/tumor ratio (within 0,5 log2), the 300 closest in expression
            ok = pd.Series(True, index=cand)
            for k, r in rap.items(): ok &= ((r[cand] - r[g]).abs() <= .5); out[f'rap_{k}_{g}'] = float(r[g])
            c2 = cand[ok.values]
            if len(c2) >= 100:
                v2 = (me[c2] - me[g]).abs().sort_values().index[:300]; out['pct2_' + g] = float((l2[v2] <= l2[g]).mean() * 100); out['n2_' + g] = int(len(c2)); out['atteso2_' + g] = float(l2[v2].median())
    return out
def nucleo(M, sym, base, normali=None):         # M: genes x valid cells (csr); computation shared by all collections
    n = M.shape[1]; base['n'] = n; base['c_fatto'] = True
    if n < 300: return base
    it = np.flatnonzero(np.isin(sym, ACC)); iu = np.flatnonzero(np.isin(sym, FER)); tot = np.asarray(M.sum(0)).ravel(); tg = np.asarray(M[it].sum(0)).ravel(); A = tg / tot; U = np.asarray(M[iu].sum(0)).ravel() / tot
    rng = np.random.default_rng(0); fascia = (np.lexsort((rng.random(n), U)).argsort() * 5 // n)
    nt = np.ones(len(sym), bool); nt[it] = False; escl = np.isin(sym, ACC + FER + ['MBNL1', 'MBNL2', 'MBNL3']); Mc = M.tocsc()
    lo, me, hi = terzi(A, fascia, np.random.default_rng(0)); lo0, me0, hi0 = terzi(A, np.zeros(n, int), np.random.default_rng(0))
    q = lambda ix: float(tg[ix].sum() / tot[ix].sum() * 1e6); rif = None
    if normali:
        rif = {k: v for k, (v, nc) in normali.items() if nc >= 30}; base.update({f'n_{k}': int(nc) for k, (v, nc) in normali.items()})
        if rif: rif['T'] = np.asarray(Mc.sum(1)).ravel()
        else: rif = None
    base.update(trascritti_mediani=float(np.median(tot)), bersagli=int(len(set(sym[it]))), fermi=int(len(set(sym[iu]))), quota_zero=float((tg == 0).mean()), att_basso=q(lo), att_medio=q(me), att_alto=q(hi))
    for nome, a_ix, b_ix in [('am', hi, me), ('ab', hi, lo), ('am0', hi0, me0), ('ab0', hi0, lo0)]:
        for k, v in confronto(Mc, sym, nt, escl, a_ix, b_ix, rif if nome in ('am', 'ab') else None).items(): base[f'{k}_{nome}'] = v
    return base
def uno(camp, paz, coorte, tipo, fm):
    M, sym, hum = leggi(fm); tot_all = np.asarray(M.sum(0)).ravel(); M = M.tocsr()[np.flatnonzero(hum)]; sym = sym[hum]; tot = np.asarray(M.sum(0)).ravel()
    if tipo == 'cell':
        mt = np.asarray(M[np.flatnonzero(np.char.startswith(sym.astype(str), 'MT-'))].sum(0)).ravel(); ok = (tot >= 1000) & (mt <= .20 * np.maximum(tot, 1))
    else: ok = (tot >= 500)
    ok &= (tot >= .9 * np.maximum(tot_all, 1)); n_qc = int(ok.sum()); nm = np.zeros(M.shape[1], bool); normali = None
    if not re.search(r'_X\d$', camp):                              # in the mouse the human nuclei are tumor only: no filter on markers
        seg = {}
        for nome, L in [('imm', IMM), ('sos', SOS), ('altro', ['HBB', 'HBA1'])]:
            m_ = np.zeros(M.shape[1], bool)
            for g in L:
                for i in np.where(sym == g)[0]: m_ |= (np.asarray(M[i].todense()).ravel() >= 2)
            seg[nome] = m_; nm |= m_
        Mc0 = M.tocsc(); ci = np.flatnonzero(ok & seg['imm']); cs = np.flatnonzero(ok & seg['sos'] & ~seg['imm'])
        normali = {'imm': (np.asarray(Mc0[:, ci].sum(1)).ravel(), len(ci)), 'sos': (np.asarray(Mc0[:, cs].sum(1)).ravel(), len(cs))}
    ok &= ~nm; M = M.tocsc()[:, np.flatnonzero(ok)].tocsr()
    return nucleo(M, sym, dict(camp=camp, paz=paz, coorte=coorte, tipo=tipo, n_qc=n_qc), normali)
P = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
ZERO = bool(os.environ.get('FMS_FROM_SCRATCH')); GUASTI = []      # with FMS_FROM_SCRATCH (reproduce.py --from-scratch) every sample of the mode is measured again; the stored file is shared by several modes, so the other entries are kept
def salva(camp, r):
    P[camp] = r; json.dump(P, open(CACHE, 'w'), indent=1)
    print(camp, r['coorte'], 'cellule', r['n'], 'MBNL1 alto/medio %+.2f (pct %.0f; contro geni di pari rapporto normali/tumorali: pct %.0f, atteso %+.2f) | MBNL2 %+.2f (pct %.0f)' % (r['MBNL1_am'], r['pct_MBNL1_am'], r.get('pct2_MBNL1_am', np.nan), r.get('atteso2_MBNL1_am', np.nan), r.get('MBNL2_am', np.nan), r.get('pct_MBNL2_am', np.nan)) if 'MBNL1_am' in r else '(non valutabile)', flush=True)
def fai(lista):
    for camp, paz, coorte, tipo, fm in lista:
        if camp in P and P[camp].get('c_fatto') and not ZERO: continue
        if not os.path.exists(fm): print('manca', camp, fm, flush=True); GUASTI.append(camp); continue
        try: r = uno(camp, paz, coorte, tipo, fm)
        except Exception as e: print('errore', camp, str(e)[:100], flush=True); GUASTI.append(camp); continue
        salva(camp, r)
if modo in ('stjude', 'ewing_sj'):
    C = pd.read_csv(D + 'single_nucleus_atlas/samples.tsv', sep='\t'); C = C[C.tipo == ('EWS' if EW else 'DSRCT')]
    fai([(r.titolo, 'SJ' + re.search(r'(\d{6})', r.titolo)[1], 'St. Jude', 'nucleus', (glob.glob(D + f'single_nucleus_atlas/mtx/{r.gsm}_*matrix.mtx.gz') or ['?'])[0]) for r in C.itertuples()])
if modo == 'gr':                                 # GSE263521: whole cells; the "Juxtatumor" sample (IC, site 1) excluded
    L = [('GR2_1', 'GR2'), ('GR2_2', 'GR2'), ('GR2_3', 'GR2'), ('GR2_4', 'GR2'), ('GR4', 'GR4'), ('GR4_PC', 'GR4'), ('IC_2', 'IC'), ('IC_3', 'IC'), ('GR7_1', 'GR7'), ('GR7_2', 'GR7')]
    fai([(c, p, 'Gustave Roussy', 'cell', (glob.glob(D + f'dsrct_cohorts/gr_sc/GSM*_{c}_matrix.mtx.gz') or ['?'])[0]) for c, p in L])
if modo == 'us':                                 # GSE310924: nuclei
    fai([(f'DSRCT-{i}', f'US{i}', 'GSE310924', 'nucleus', (glob.glob(D + f'dsrct_cohorts/us_sn/GSM*_DSRCT-{i}_matrix.mtx.gz') or ['?'])[0]) for i in (1, 2, 4)])
if modo == 'ewing_co':                           # GSE277083: whole cells; tumor cells according to the authors
    S = D + 'sc_ewing/'; m = pd.read_csv(S + 'GSE277083_cell_metadata_primary.txt.gz', sep='\t').set_index('Cell'); X = pd.read_csv(S + 'GSE277083_counts_matrix_primary.txt.gz', sep='\t', index_col=0)
    X = X[~X.index.duplicated()]; X = X[[c for c in X.columns if c in m.index]]; m = m.loc[X.columns]; tum = m['Broad.Cell.Type'] == 'Ewing sarcoma'; sym = X.index.values.astype(str)
    for p, n in m[tum].Sample.value_counts().items():
        camp = 'CO_' + str(p)
        if camp in P and not ZERO: continue
        c = m.index[tum & (m.Sample == p)]; M = sparse.csr_matrix(X[c].values); tot = np.asarray(M.sum(0)).ravel(); M = M.tocsc()[:, np.flatnonzero(tot >= 500)].tocsr()
        salva(camp, nucleo(M, sym, dict(camp=camp, paz=camp, coorte='GSE277083', tipo='cell', n_qc=int(n))))
if GUASTI: raise SystemExit('ERRORE: campioni non misurati (matrice mancante o errore): ' + ', '.join(GUASTI))      # a sample that was asked for and could not be measured is an error, not a silent skip
if modo in ('esito', 'ewing_esito'):
    R = pd.DataFrame(P.values()); col = [c for c in ['camp', 'paz', 'coorte', 'n_qc', 'n', 'n_imm', 'n_sos', 'trascritti_mediani', 'quota_zero', 'att_basso', 'att_medio', 'att_alto', 'MBNL1_am', 'pct_MBNL1_am', 'pct2_MBNL1_am', 'atteso2_MBNL1_am', 'rap_imm_MBNL1_am', 'rap_sos_MBNL1_am', 'MBNL1_ab', 'pct_MBNL1_ab', 'pct2_MBNL1_ab', 'MBNL2_am', 'pct_MBNL2_am', 'pct2_MBNL2_am'] if c in R.columns]
    print(R[col].round(2).to_string(index=False)); v = R[R.get('MBNL1_am', pd.Series(dtype=float)).notna()]; soglia = .025 if EW else .05
    U = v.groupby(['coorte', 'paz'])[[c for c in v.columns if c.startswith(('MBNL1_', 'pct_MBNL1_', 'pct2_MBNL1_', 'atteso2_MBNL1_', 'MBNL2_', 'pct_MBNL2_', 'pct2_MBNL2_'))]].mean(); print('\nun valore per paziente:'); print(U[[c for c in U.columns if c.endswith(('_am', '_ab'))]].round(2).to_string())
    for nome, et in [('am', 'PRIMARIO: terzo alto contro terzo medio, dentro le fasce di U'), ('ab', 'secondario: alto contro basso'), ('am0', 'senza fasce: alto contro medio'), ('ab0', 'senza fasce: alto contro basso')]:
        for g in ['MBNL1', 'MBNL2']:
            x = U[f'{g}_{nome}']; pc = U[f'pct_{g}_{nome}']; t = stats.ttest_1samp(x, 0, alternative='less') if len(x) >= 3 else None
            riga = f'{et} | {g}: pazienti {len(x)}, log2 medio {x.mean():+.3f}, negativi {(x < 0).sum()}, t a una coda p {t.pvalue:.5f}, percentile mediano {pc.median():.0f}' if t else f'{et} | {g}: pazienti {len(x)}'
            p2 = U.get(f'pct2_{g}_{nome}')
            if p2 is not None and p2.notna().any(): riga += f' | (c) percentile tra geni di pari rapporto normali/tumorali: mediano {p2.median():.0f} su {int(p2.notna().sum())} pazienti'
            if nome == 'am' and (EW or g == 'MBNL1'):
                base_ok = len(x) >= 6 and x.mean() < 0 and t.pvalue < soglia and pc.median() <= 20; c_ok = EW or (p2 is not None and p2.notna().any() and p2.median() <= 20)
                riga += ' -> ' + ('NON VALUTABILE' if len(x) < 6 else ('SOSTENUTA' if (base_ok and c_ok) else ('NON SOSTENUTA' if EW else 'NON SOSTENUTA (condizioni di prima: ' + ('sì' if base_ok else 'no') + '; condizione (c): ' + ('sì' if c_ok else 'no') + ')')))      # for Ewing sarcoma the rule has no condition (c)
            print(riga)
    topo = v[v.camp.str.contains(r'_X\d$')]; paz_ = v[~v.camp.str.contains(r'_X\d$')]
    print('\nsolo tumori nel topo (%d campioni): MBNL1 alto/medio %s | percentili %s' % (len(topo), topo.MBNL1_am.round(2).tolist(), topo.pct_MBNL1_am.round(0).tolist()))
    print('per raccolta (primario, MBNL1; campioni dei pazienti):'); print(paz_.groupby('coorte')[[c for c in ['MBNL1_am', 'pct_MBNL1_am', 'pct2_MBNL1_am', 'atteso2_MBNL1_am'] if c in paz_.columns]].mean().round(2).to_string())
