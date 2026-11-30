import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test Q (rule in the work log, 19/11/2026): tumor cells with the fusion gene almost switched off, tumors grown in mice GSE200529.
# usage: python fusion_low_cells.py ewing ES | dsrct DSRCT | ewing OS     -> dsrct_cohorts/q_<signature>_<type>.json ; python fusion_low_cells.py esito
import sys, os, glob, json, re, numpy as np, pandas as pd, h5py
from scipy import sparse, stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; NS = 20; NR = 100; Q = .05
def leggi(h5, meta):
    md = pd.read_csv(meta, index_col=0)
    with h5py.File(h5, 'r') as f:
        g = f['matrix']; bc = np.array([x.decode().split('-')[0] for x in g['barcodes'][:]]); sym = g['features/name'][:].astype(str); M = sparse.csc_matrix((g['data'][:], g['indices'][:], g['indptr'][:]), shape=tuple(g['shape'][:]))
    pos = pd.Series(np.arange(len(bc)), index=bc); pos = pos[~pos.index.duplicated()]; tengo = [b for b in md.index if b in pos.index]; return M[:, pos[tengo].values].tocsr(), sym, md.loc[tengo]
G = pd.read_csv(DATI + 'trascrittomica/probemap_gencode23.tsv', sep='\t'); G.columns = ['id', 'gene', 'chrom', 'start', 'end', 'strand'][:len(G.columns)]; LUN = (G.end - G.start).groupby(G.gene).max()
def uno(h5, meta, ACC):
    M, sym, md = leggi(h5, meta); tot = np.asarray(M.sum(0)).ravel(); tipo = md.sample_type.iloc[0]
    if tipo == 'Nuclei': ok = tot >= 500
    else: mt = np.asarray(M[np.flatnonzero(np.char.startswith(sym, 'MT-'))].sum(0)).ravel(); ok = (tot >= 1000) & (mt <= .20 * np.maximum(tot, 1))
    return core(M.tocsc()[:, np.flatnonzero(ok)].tocsr().astype(np.float64), sym, tot[ok], dict(tumore=md.lab_id.iloc[0], protocollo=tipo), ACC)
def uno_sj(fm, titolo, ACC):          # St. Jude atlas (GSE293805), tumors grown in mice: human genes only, nuclei with at least 90% human transcripts
    from scipy import io as sio
    M = sio.mmread(fm).tocsc(); ft = pd.read_csv(fm.replace('matrix.mtx', 'features.tsv'), sep='\t', header=None); sym = np.array([re.sub('^GRCh38_+', '', str(x)) for x in (ft[1].values if ft.shape[1] > 1 else ft[0].values)]); hum = np.array([not str(x).lower().startswith(('mm10', 'grcm')) for x in ft[0].values])
    tot_all = np.asarray(M.sum(0)).ravel(); M = M.tocsr()[np.flatnonzero(hum)]; sym = sym[hum]; tot = np.asarray(M.sum(0)).ravel(); ok = (tot >= 500) & (tot >= .9 * np.maximum(tot_all, 1))
    return core(M.tocsc()[:, np.flatnonzero(ok)].tocsr().astype(np.float64), sym, tot[ok], dict(tumore='SJ' + re.search(r'(\d{6})', titolo)[1], protocollo='Nuclei', titolo=titolo), ACC)
def core(M, sym, tot, out, ACC, norm=None):      # norm: per-gene counts of the discarded normal cells (patient samples)
    n = M.shape[1]; out['n'] = int(n)
    if n < 1000: return out
    sym0 = sym; us, ix = np.unique(sym, return_index=True); M = M[ix]; sym = us; gi = {g: i for i, g in enumerate(sym)}; acc = [gi[g] for g in ACC if g in gi]; tutti = np.asarray(M.sum(1)).ravel(); cpm_all = tutti / tutti.sum() * 1e6
    fascia = pd.qcut(pd.Series(tot).rank(method='first'), 5, labels=False).values; rng = np.random.default_rng(7); lun = pd.Series(LUN.reindex(sym).values, index=np.arange(len(sym)))
    espr = np.flatnonzero((cpm_all >= 5) & ~np.isin(np.arange(len(sym)), acc) & ~np.char.startswith(sym, 'MT-'))
    def atteso(g, l):      # median of the 200 genes of equal length and closest expression
        L = lun[gi[g]]; c = espr[(lun[espr].values >= L / 2) & (lun[espr].values <= L * 2) & (sym[espr] != g) & ~np.char.startswith(sym[espr], 'MBNL')]; c = c[np.argsort(np.abs(np.log(cpm_all[c]) - np.log(cpm_all[gi[g]])))[:200]]; return float(np.median(l[c]))
    RN = None
    if norm is not None:
        nv = pd.Series(norm).groupby(sym0).sum().reindex(sym).values; RN = np.log2((nv / max(nv.sum(), 1) * 1e6 + 1) / (cpm_all + 1))
    def atteso_n(g, l):    # genes with the same normal/tumor ratio (within 0.5) and the closest expression
        c = espr[(np.abs(RN[espr] - RN[gi[g]]) <= .5) & (sym[espr] != g) & ~np.char.startswith(sym[espr], 'MBNL')]; c = c[np.argsort(np.abs(np.log(cpm_all[c]) - np.log(cpm_all[gi[g]])))[:200]]; return float(np.median(l[c])) if len(c) >= 50 else np.nan
    def prova(classif, tenuti=None):
        a = np.asarray(M[classif].sum(0)).ravel() / tot; lo = np.zeros(n, bool)
        for f in range(5):
            j = np.flatnonzero(fascia == f); o = j[np.lexsort((rng.random(len(j)), a[j]))]; lo[o[:max(1, int(round(Q * len(j))))]] = True
        s_lo = np.asarray(M[:, lo].sum(1)).ravel(); s_re = tutti - s_lo; l = np.log2((s_lo / s_lo.sum() * 1e6 + 1) / (s_re / s_re.sum() * 1e6 + 1))
        r = {g: l[gi[g]] - (atteso_n(g, l) if RN is not None else atteso(g, l)) for g in ('MBNL1', 'MBNL2') if g in gi}; r['n_lo'] = int(lo.sum())
        if tenuti is not None: r['tenuti'] = float(np.log2((s_lo[tenuti].sum() / s_lo.sum() * 1e6 + 1) / (s_re[tenuti].sum() / s_re.sum() * 1e6 + 1)))
        return r
    acc = np.array(acc); V = []
    for s in range(NS): p = rng.permutation(len(acc)); V.append(prova(acc[p[:len(acc) // 2]], acc[p[len(acc) // 2:]]))
    V = pd.DataFrame(V).mean(); out.update(n_lo=int(V.n_lo), tenuti=float(V.tenuti), MBNL1=float(V.get('MBNL1', np.nan)), MBNL2=float(V.get('MBNL2', np.nan)), bersagli=int(len(acc)))
    dec = pd.qcut(pd.Series(cpm_all[espr]).rank(method='first'), 10, labels=False).values; da = [dec[np.searchsorted(espr, a)] if a in espr else None for a in acc]; cpa = np.log(cpm_all[acc] + 1e-9); C = []
    for s in range(NR):   # random sets: for each target a gene with similar expression
        h = rng.choice(len(acc), len(acc) // 2, replace=False); c = [espr[np.argsort(np.abs(np.log(cpm_all[espr]) - cpa[k]))[rng.integers(0, 40)]] for k in h]; C.append(prova(np.array(c)))
    C = pd.DataFrame(C)
    for g in ('MBNL1', 'MBNL2'): out[f'caso_{g}'] = float(C[g].mean()); out[f'z_{g}'] = float((out[g] - C[g].mean()) / C[g].std(ddof=1)); out[f'quota_{g}'] = float((C[g] >= out[g]).mean())
    return out
modo = sys.argv[1]
ZERO = bool(os.environ.get('FMS_FROM_SCRATCH'))      # with FMS_FROM_SCRATCH (reproduce.py --from-scratch) the stored measurements are ignored and every sample is measured again from its matrix
def fine(P):                                    # end of a measuring mode: with FMS_FROM_SCRATCH, no sample measured (matrices not downloaded) is an error
    if ZERO and not P: raise SystemExit('ERRORE: nessun campione misurato: mancano le matrici a cellule singole (vedi l elenco dei dati)')
    raise SystemExit
if modo == 'sj':        # replicate: python fusion_low_cells.py sj ewing EWS | sj dsrct DSRCT | sj ewing OS   -> single_nucleus_atlas/q_<signature>_<type>.json
    firma, tt = sys.argv[2], sys.argv[3]; ACC = json.load(open(D + ('ewing14/signature_ewing.json' if firma == 'ewing' else 'dsrct_tumors/signature_v.json')))['accesi']; OUT = D + f'single_nucleus_atlas/q_{firma}_{tt}.json'; P = json.load(open(OUT)) if os.path.exists(OUT) and not ZERO else {}
    C = pd.read_csv(D + 'single_nucleus_atlas/samples.tsv', sep='\t'); C = C[(C.tipo == tt) & C.titolo.str.contains(r'_X\d+$')]
    for r in C.itertuples():
        fm = glob.glob(D + f'single_nucleus_atlas/mtx/{r.gsm}_*matrix.mtx.gz')
        if r.gsm in P or not fm: continue
        x = uno_sj(fm[0], r.titolo, ACC); P[r.gsm] = x; json.dump(P, open(OUT, 'w'), indent=1); print(r.gsm, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items()}, flush=True)
    fine(P)
if modo == 'gr':        # patient samples, whole cells, DSRCT (GSE263521): python fusion_low_cells.py gr   -> dsrct_cohorts/q_gr.json
    from scipy import io as sio
    ACC = json.load(open(D + 'dsrct_tumors/signature_v.json'))['accesi']; OUT = D + 'dsrct_cohorts/q_gr.json'; P = json.load(open(OUT)) if os.path.exists(OUT) and not ZERO else {}
    NORM = ['PTPRC', 'CD3E', 'CD3D', 'CD2', 'NKG7', 'CD14', 'LYZ', 'CD68', 'CD79A', 'MS4A1', 'PECAM1', 'VWF', 'COL1A1', 'COL1A2', 'DCN', 'LUM', 'HBB', 'HBA1']
    for c, p in [('GR2_1', 'GR2'), ('GR2_2', 'GR2'), ('GR2_3', 'GR2'), ('GR2_4', 'GR2'), ('GR4', 'GR4'), ('GR4_PC', 'GR4'), ('IC_2', 'IC'), ('IC_3', 'IC'), ('GR7_1', 'GR7'), ('GR7_2', 'GR7')]:
        fm = glob.glob(D + f'dsrct_cohorts/gr_sc/GSM*_{c}_matrix.mtx.gz')
        if c in P or not fm: continue
        M = sio.mmread(fm[0]).tocsr(); ft = pd.read_csv(fm[0].replace('matrix.mtx', 'features.tsv'), sep='	', header=None); sym = np.array([str(x) for x in (ft[1].values if ft.shape[1] > 1 else ft[0].values)])
        tot = np.asarray(M.sum(0)).ravel(); mt = np.asarray(M[np.flatnonzero(np.char.startswith(sym, 'MT-'))].sum(0)).ravel(); ok = (tot >= 1000) & (mt <= .20 * np.maximum(tot, 1)); nm = np.zeros(M.shape[1], bool)
        for g in NORM:
            for i in np.where(sym == g)[0]: nm |= (np.asarray(M[i].todense()).ravel() >= 2)
        Mc = M.tocsc(); norm = np.asarray(Mc[:, np.flatnonzero(ok & nm)].sum(1)).ravel()
        x = core(Mc[:, np.flatnonzero(ok & ~nm)].tocsr().astype(np.float64), sym, tot[ok & ~nm], dict(tumore=p, protocollo='cellule', titolo=c, n_normali=int((ok & nm).sum())), ACC, norm)
        P[c] = x; json.dump(P, open(OUT, 'w'), indent=1); print(c, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items()}, flush=True)
    fine(P)
if modo == 'curie':     # replicate 2: Ewing in mice, whole cells, Institut Curie (GSE130024): python fusion_low_cells.py curie -> curie_pdx/q_curie.json
    from scipy import io as sio
    ACC = json.load(open(D + 'ewing14/signature_ewing.json'))['accesi']; OUT = D + 'curie_pdx/q_curie.json'; P = json.load(open(OUT)) if os.path.exists(OUT) and not ZERO else {}
    for fm in sorted(glob.glob(D + 'curie_pdx/GSM*_matrix.mtx.gz')):
        c = re.search(r'(PDX-\d+)', fm)[1]
        if c in P: continue
        M = sio.mmread(fm).tocsr(); ft = pd.read_csv(fm.replace('matrix.mtx', 'genes.tsv'), sep='	', header=None); hum = ft[0].astype(str).str.startswith('GRCh38').values; hum = hum if hum.any() else ~ft[0].astype(str).str.lower().str.startswith(('mm10', 'ensmus')).values; M = M[np.flatnonzero(hum)]; sym = np.array([re.sub('^GRCh38_+', '', str(x)) for x in ft[1].values[hum]])
        tot = np.asarray(M.sum(0)).ravel(); mt = np.asarray(M[np.flatnonzero(np.char.startswith(sym, 'MT-'))].sum(0)).ravel(); ok = (tot >= 1000) & (mt <= .20 * np.maximum(tot, 1))
        x = core(M.tocsc()[:, np.flatnonzero(ok)].tocsr().astype(np.float64), sym, tot[ok], dict(tumore=c, protocollo='cellule', titolo=c, n_tutte=int(M.shape[1])), ACC)
        P[c] = x; json.dump(P, open(OUT, 'w'), indent=1); print(c, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items()}, flush=True)
    fine(P)
if modo == 'linee9':    # wide round: 9 Ewing lines at single-cell level (GSE236284, CITE-seq; values = ln(counts+1), converted back to counts)
    ACC = json.load(open(D + 'ewing14/signature_ewing.json'))['accesi']; OUT = D + 'giro/q_linee9.json'; P = json.load(open(OUT)) if os.path.exists(OUT) and not ZERO else {}
    md = pd.read_csv(D + 'giro/GSE236284_metadata.csv.gz', index_col=0); X = pd.read_csv(D + 'giro/GSE236284_rna_counts_processed.csv.gz', index_col=0); X.columns = [c.replace('.', '-') for c in X.columns]; md.index = [c.replace('.', '-') for c in md.index]
    sym = np.array([str(x) for x in X.index], dtype=str); com = [c for c in X.columns if c in md.index]; print('cellule', len(com), '| linee', md.loc[com, 'CellLine'].value_counts().to_dict(), flush=True)
    for linea, g in md.loc[com].groupby('CellLine'):
        if linea in P: continue
        M = sparse.csr_matrix(np.rint(np.expm1(X[list(g.index)].values))); tot = np.asarray(M.sum(0)).ravel(); x = core(M.astype(np.float64), sym, tot, dict(tumore=str(linea), protocollo='cellule', titolo=str(linea)), ACC)
        P[str(linea)] = x; json.dump(P, open(OUT, 'w'), indent=1); print(linea, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items()}, flush=True)
    fine(P)
if modo == 'pazienti2':  # wide round: Ewing tumors of two patients, whole cells 5' (GSE261693); normal cells removed and used for the comparison
    from scipy import io as sio
    ACC = json.load(open(D + 'ewing14/signature_ewing.json'))['accesi']; OUT = D + 'giro/q_patients2.json'; P = json.load(open(OUT)) if os.path.exists(OUT) and not ZERO else {}
    NORM = ['PTPRC', 'CD3E', 'CD3D', 'CD2', 'NKG7', 'CD14', 'LYZ', 'CD68', 'CD79A', 'MS4A1', 'PECAM1', 'VWF', 'COL1A1', 'COL1A2', 'DCN', 'LUM', 'HBB', 'HBA1']
    for c, cart in [('Ewing1', 'Ewing1_GEX'), ('Ewing2', 'Ewing2_GEX'), ('Ewing3', 'filtered_feature_bc_matrix')]:
        if c in P: continue
        b = D + f'giro/GSE261693/{cart}/'; M = sio.mmread(b + 'matrix.mtx.gz').tocsr(); ft = pd.read_csv(b + 'features.tsv.gz', sep='	', header=None); sym = np.array([str(x) for x in ft[1].values])
        tot = np.asarray(M.sum(0)).ravel(); mt = np.asarray(M[np.flatnonzero(np.char.startswith(sym, 'MT-'))].sum(0)).ravel(); ok = (tot >= 1000) & (mt <= .20 * np.maximum(tot, 1)); nm = np.zeros(M.shape[1], bool)
        for g in NORM:
            for i in np.where(sym == g)[0]: nm |= (np.asarray(M[i].todense()).ravel() >= 2)
        Mc = M.tocsc(); norm = np.asarray(Mc[:, np.flatnonzero(ok & nm)].sum(1)).ravel()
        x = core(Mc[:, np.flatnonzero(ok & ~nm)].tocsr().astype(np.float64), sym, tot[ok & ~nm], dict(tumore=c, protocollo='cellule', titolo=c, n_normali=int((ok & nm).sum())), ACC, norm)
        P[c] = x; json.dump(P, open(OUT, 'w'), indent=1); print(c, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items()}, flush=True)
    fine(P)
if modo == 'mtx':       # wide round, generic: python fusion_low_cells.py mtx <output.json> <name>=<prefix of the three files>:<linea|paziente> ...   (linea = cell line, paziente = patient sample)
    from scipy import io as sio
    ACC = json.load(open(D + 'ewing14/signature_ewing.json'))['accesi']; OUT = D + sys.argv[2]; P = json.load(open(OUT)) if os.path.exists(OUT) and not ZERO else {}
    NORM = ['PTPRC', 'CD3E', 'CD3D', 'CD2', 'NKG7', 'CD14', 'LYZ', 'CD68', 'CD79A', 'MS4A1', 'PECAM1', 'VWF', 'COL1A1', 'COL1A2', 'DCN', 'LUM', 'HBB', 'HBA1']
    for arg in sys.argv[3:]:
        c, resto = arg.split('=', 1); pre, tipo = resto.rsplit(':', 1)
        if c in P: continue
        M = sio.mmread(D + pre + 'matrix.mtx.gz').tocsr(); ft = pd.read_csv(D + pre + 'features.tsv.gz', sep='	', header=None); sym = np.array([str(x) for x in (ft[1].values if ft.shape[1] > 1 else ft[0].values)], dtype=str)
        misto = np.char.startswith(sym, 'GRCh38_'); tot_all = np.asarray(M.sum(0)).ravel()
        if misto.any(): M = M[np.flatnonzero(misto)]; sym = np.array([re.sub('^GRCh38_+', '', x) for x in sym[misto]], dtype=str)   # human + mouse alignment: human genes only
        tot = np.asarray(M.sum(0)).ravel(); mt = np.asarray(M[np.flatnonzero(np.char.startswith(sym, 'MT-'))].sum(0)).ravel(); ok = (tot >= 1000) & (mt <= .20 * np.maximum(tot, 1)) & (tot >= .9 * np.maximum(tot_all, 1)); Mc = M.tocsc()
        if tipo == 'paziente':
            nm = np.zeros(M.shape[1], bool)
            for g in NORM:
                for i in np.where(sym == g)[0]: nm |= (np.asarray(M[i].todense()).ravel() >= 2)
            x = core(Mc[:, np.flatnonzero(ok & ~nm)].tocsr().astype(np.float64), sym, tot[ok & ~nm], dict(tumore=c, protocollo='cellule', titolo=c, n_normali=int((ok & nm).sum())), ACC, np.asarray(Mc[:, np.flatnonzero(ok & nm)].sum(1)).ravel())
        else: x = core(Mc[:, np.flatnonzero(ok)].tocsr().astype(np.float64), sym, tot[ok], dict(tumore=c, protocollo='cellule', titolo=c), ACC)
        P[c] = x; json.dump(P, open(OUT, 'w'), indent=1); print(c, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items()}, flush=True)
    fine(P)
if modo == 'esito_curie': LISTA = [('REPLICA Curie: EWING nel topo, cellule intere (GSE130024)', 'curie_pdx/q_curie')]
elif modo == 'esito_gr': LISTA = [('MALATI, DSRCT, cellule intere (GSE263521)', 'dsrct_cohorts/q_gr')]
elif modo == 'esito_sj': LISTA = [('REPLICA St. Jude: EWING, bersagli Ewing (CRITERIO)', 'single_nucleus_atlas/q_ewing_EWS'), ('REPLICA St. Jude: DSRCT, bersagli DSRCT', 'single_nucleus_atlas/q_dsrct_DSRCT'), ('REPLICA St. Jude: osteosarcoma, bersagli Ewing (controllo)', 'single_nucleus_atlas/q_ewing_OS')]
else: LISTA = [('EWING, bersagli Ewing (CRITERIO)', 'dsrct_cohorts/q_ewing_ES'), ('DSRCT, bersagli DSRCT (secondario)', 'dsrct_cohorts/q_dsrct_DSRCT'), ('osteosarcoma, bersagli Ewing (controllo)', 'dsrct_cohorts/q_ewing_OS')]
if modo not in ('esito', 'esito_sj', 'esito_gr', 'esito_curie'):
    tt = sys.argv[2]; ACC = json.load(open(D + ('ewing14/signature_ewing.json' if modo == 'ewing' else 'dsrct_tumors/signature_v.json')))['accesi']; OUT = D + f'dsrct_cohorts/q_{modo}_{tt}.json'; P = json.load(open(OUT)) if os.path.exists(OUT) and not ZERO else {}
    for h5 in sorted(glob.glob(D + 'dsrct_cohorts/mda_pdx/*_raw_feature_bc_matrix.h5')):
        gsm = os.path.basename(h5).split('_')[0]; meta = glob.glob(D + f'dsrct_cohorts/mda_pdx/{gsm}_*_metadata.csv.gz')[0]; lab = pd.read_csv(meta, index_col=0, nrows=2).lab_id.iloc[0]
        if gsm in P or not (lab.startswith(tt) or (tt == 'OS' and lab.startswith('MDA'))): continue
        r = uno(h5, meta, ACC); P[gsm] = r; json.dump(P, open(OUT, 'w'), indent=1); print(gsm, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    fine(P)
for nome, f in LISTA:
    if not os.path.exists(D + f'{f}.json'): continue
    R = pd.DataFrame(json.load(open(D + f'{f}.json'))).T; R = R[R.get('n_lo', pd.Series(dtype=float)).notna()] if 'n_lo' in R else R.iloc[:0]; print(f'\n=== {nome}: campioni con almeno 1.000 cellule {len(R)}')
    if not len(R): continue
    for c in R.columns:
        if c not in ('tumore', 'protocollo', 'titolo'): R[c] = pd.to_numeric(R[c])
    print(R[['tumore', 'protocollo', 'n', 'n_lo', 'tenuti', 'MBNL1', 'caso_MBNL1', 'z_MBNL1', 'quota_MBNL1', 'MBNL2', 'caso_MBNL2', 'z_MBNL2', 'quota_MBNL2']].round(3).to_string())
    v = R[(R.tenuti <= -.5) & (R.n_lo >= 50)]; print(f'  validi (bersagli tenuti da parte <= -0,5 e almeno 50 cellule spente): {len(v)} campioni di {v.tumore.nunique()} tumori')
    if len(v) < 5 or v.tumore.nunique() < 2: print('  -> NON VALUTABILE'); continue
    for g in ('MBNL1', 'MBNL2'):
        t = v.groupby('tumore')[g].mean(); z = v[f'z_{g}'].sum() / np.sqrt(len(v)); p = 1 - stats.norm.cdf(z); ok = (t > 0).all() and (v[g] > 0).mean() >= .75 and p < .025
        print(f'  {g}: media {v[g].mean():+.3f} | positivi {int((v[g] > 0).sum())} su {len(v)} | per tumore {t.round(3).to_dict()} | z combinato contro geni a caso {z:+.2f}, p {p:.4f} ->', 'SOSTENUTA' if ok else 'non sostenuta')
