import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Pilot 23: prepares expression (z per gene) and clinical data of the three Ewing sarcoma cohorts. Rule in the work log (18/11/2026).
import sys, re, gzip, json, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''; S = D + 'survival/'
J = json.load(open(D + 'stjude_cloud/signature_h.json')); PRO = J['pro']; NORM = J['stroma']

def meta(g):
    out = []
    for s in open(S + g + '.gsm.txt', encoding='utf-8', errors='replace').read().split('^SAMPLE')[1:]:
        d = {'gsm': s.split()[1], 'title': re.search('!Sample_title = (.*)', s)[1].strip()}
        for k, v in re.findall('!Sample_characteristics_ch1 = ([^:\n]+): (.*)', s): d[k.strip()] = v.strip()
        out.append(d)
    return pd.DataFrame(out).set_index('gsm')

def matrice(f):
    rows = []; ids = None
    with gzip.open(f, 'rt', errors='replace') as h:
        for l in h:
            if l.startswith('"ID_REF"'): ids = [x.strip('"') for x in l.rstrip('\n').split('\t')]
            elif ids is not None and not l.startswith('!'): rows.append(l.rstrip('\n').split('\t'))
    A = pd.DataFrame(rows, columns=ids).set_index('ID_REF'); A.index = A.index.str.strip('"')
    A = A.apply(pd.to_numeric, errors='coerce')
    return A

def log_se_serve(A, nome):
    q = np.nanpercentile(A.values, 99)
    if q > 50:
        m = np.nanmin(A.values[A.values > 0]); A = np.log2(A.clip(lower=m)); print(nome, 'applicato log2 (99° percentile %.0f)' % q)
    else: print(nome, 'già in log (99° percentile %.1f)' % q)
    return A

def scrivi(nome, X, clin):
    # X: genes x patients (log2); z per gene within the cohort
    X = X.loc[:, clin.index]; X = X.dropna(thresh=int(.9 * X.shape[1])); X = X.T.fillna(X.median(axis=1)).T
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1, ddof=1).replace(0, np.nan), axis=0).dropna()
    for n, L in [('pro', PRO), ('norm', NORM)]:
        g = [x for x in L if x in Z.index]; clin[n] = Z.loc[g].mean().values; print(nome, n, 'geni presenti', len(g), 'su', len(L))
        assert len(g) >= .7 * len(L)
    for g in ['MBNL1', 'MBNL2', 'MBNL3', 'MYBL2', 'MKI67']: clin[g] = Z.loc[g].values if g in Z.index else np.nan
    Z.to_csv(S + f'{nome}_z.tsv.gz', sep='\t', float_format='%.4f'); clin.to_csv(S + f'{nome}_clin.tsv', sep='\t')
    print(nome, 'pazienti', len(clin), 'morti', int(clin.os_ev.sum()), 'eventi EFS', int(clin.efs_ev.sum()), 'geni', len(Z)); return Z

# ---------- A: GSE17679
mA = meta('GSE17679'); mA = mA[mA['ovs (months)'].notna()].copy()
A = log_se_serve(matrice(S + 'GSE17679_series_matrix.txt.gz')[mA.index], 'A')
gp = pd.read_csv(DATI + 'geo/gpl/GPL570.tsv', sep='\t', dtype=str).dropna(); gp = gp[~gp.sym.str.contains('///')].set_index('id').sym
A = A[A.index.isin(gp.index)]
# mean of the two sets per patient
paz = mA['sample id']; Ap = A.T.groupby(paz.values).mean().T
cA = mA.groupby('sample id').first()
assert (mA.groupby('sample id').size() == 2).all(), 'attesi due set per paziente'
sonda = pd.DataFrame({'sym': gp.reindex(Ap.index).values, 'm': Ap.mean(axis=1).values}, index=Ap.index)
best = sonda.sort_values('m', ascending=False).drop_duplicates('sym').index       # probe with the highest mean per gene
Ag = Ap.loc[best]; Ag.index = sonda.loc[best, 'sym'].values
cA = cA.loc[Ap.columns]
cA['os_t'] = cA['ovs (months)'].astype(float); cA['os_ev'] = (cA.status == 'Dead').astype(int)
cA['efs_t'] = cA['efs (months)'].astype(float); cA['efs_ev'] = ((cA.status.isin(['Dead', 'AWD'])) | (cA.efs_t < cA.os_t - 0.05)).astype(int)
cA['eta'] = pd.to_numeric(cA.age, errors='coerce'); cA['sesso'] = cA.sex.str[0].str.upper(); cA['primario'] = (cA.state == 'Primary').astype(int)
cA = cA[['os_t', 'os_ev', 'efs_t', 'efs_ev', 'eta', 'sesso', 'primario', 'state', 'diagnosis']]
print('A stato:', cA.state.value_counts().to_dict())

# ---------- B, C: GSE63157
mB = meta('GSE63157'); M = log_se_serve(matrice(S + 'GSE63157_series_matrix.txt.gz'), 'B+C')
g5 = pd.read_csv(D + 'array/GPL5175.txt', sep='\t', skiprows=14, dtype=str, low_memory=False, usecols=['ID', 'gene_assignment'], quoting=3)
g5 = g5[g5.gene_assignment.notna() & (g5.gene_assignment != '---')]; sym = g5.set_index('ID').gene_assignment.str.split(' // ').str[1]
M = M[M.index.isin(sym.index)]; M.index = sym.reindex(M.index).values; M = M.groupby(level=0).mean()
b = mB[mB['survival time (days)'].notna()].copy(); c = mB[mB['os-time'].notna()].copy()
cB = pd.DataFrame({'os_t': b['survival time (days)'].astype(float) / 30.44, 'os_ev': (b['survival status'] == 'Dead').astype(int),
                   'efs_t': b['efs time (days)'].astype(float) / 30.44, 'efs_ev': (b['efs event'] != 'No event').astype(int),
                   'eta': b['age at enrollment (days)'].astype(float) / 365.25, 'sesso': b.Sex.str[0].str.upper(), 'primario': 1,
                   'contenuto': b['tumor content'], 'study': b.study}, index=b.index)
cC = pd.DataFrame({'os_t': c['os-time'].astype(float) / 30.44, 'os_ev': c['os (0=alive; 1=dead)'].astype(int),
                   'efs_t': c['efs-time'].astype(float) / 30.44, 'efs_ev': c['efs (0=no event, 1=event)'].astype(int),
                   'eta': pd.to_numeric(c['age (years)'], errors='coerce'), 'sesso': c.Sex.str[0].str.upper(), 'primario': 1, 'study': c.study}, index=c.index)

# ---------- duplicates between cohorts from the clinical fields
def doppi(x, nx, y, ny):
    out = []
    for i, r in x.iterrows():
        k = y[(y.sesso == r.sesso) & ((y.eta - r.eta).abs() <= 1) & ((y.os_t - r.os_t).abs() <= 1)]
        for j in k.index: out.append((nx, i, ny, j, r.sesso, round(r.eta, 1), round(y.eta[j], 1), round(r.os_t, 1), round(y.os_t[j], 1)))
    return out
dd = doppi(cA, 'A', cB, 'B') + doppi(cA, 'A', cC, 'C') + doppi(cB, 'B', cC, 'C')
print('coppie sospette tra raccolte (sesso, età ±1 anno, durata ±1 mese):', len(dd))
for x in dd: print('  ', x)
json.dump(dd, open(S + 'doppioni.json', 'w'))
# rule: the patient is removed from the smaller cohort (C < A < B)
ordine = {'C': 0, 'A': 1, 'B': 2}; via = {'A': set(), 'B': set(), 'C': set()}
for nx, i, ny, j, *_ in dd:
    if ordine[nx] < ordine[ny]: via[nx].add(i)
    else: via[ny].add(j)
cA = cA.drop(index=list(via['A'])); cB = cB.drop(index=list(via['B'])); cC = cC.drop(index=list(via['C'])); print('tolti per doppione:', {k: len(v) for k, v in via.items()})
ZA = scrivi('A', Ag, cA); ZB = scrivi('B', M, cB); ZC = scrivi('C', M, cC)
com = sorted(set(ZA.index) & set(ZB.index) & set(ZC.index)); print('geni comuni alle tre raccolte', len(com)); open(S + 'common_genes.txt', 'w').write('\n'.join(com))
