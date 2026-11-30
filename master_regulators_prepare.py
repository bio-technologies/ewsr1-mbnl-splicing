import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test GS (rule in the work log, 26/11/2026): prepares the counts for DESeq2 and corto.
# writes master_regulators/culture_counts.tsv.gz (genes x samples), master_regulators/culture_design.tsv, master_regulators/icgc_counts.tsv.gz, master_regulators/dsrct_tum_counts.tsv.gz, master_regulators/regulators.txt
import sys, re, json, glob, gzip, numpy as np, pandas as pd, h5py
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE; O = D + 'master_regulators/'; _os.makedirs(O, exist_ok=True); H5 = DATI + 'archs4/human_gene_v2.6.h5'

# --- Ewing sarcoma in culture (counts already extracted from ARCHS4)
G = pd.read_csv(D + 'ewing14/groups_gsm.csv'); T = pd.DataFrame(json.load(open(D + 'ew_result_dedup.json'))['tabella'])
X = np.load(D + 'ewing14/counts.npy'); info = pd.read_csv(D + 'ewing14/samples.tsv', sep='\t'); sym = np.array(open(D + 'ewing14/genes.txt').read().split('\n'))
dup = G[(G.studio == 'SRP300739') & (G.confronto == 'A673 (ASP14), 7 giorni')]; dis = []
for _, r in T.iterrows():
    g = dup if r.studio == 'SRP185614' else G[(G.studio == r.studio) & (G.confronto == r.confronto)]
    for lato in ('perdita', 'controllo'):
        for x in sorted(set(g[g.lato == lato].gsm)): dis.append(dict(tumore='Ewing', tipo='spento', studio=r.studio, confronto=r.confronto, lato=lato, gsm=x))
C = pd.DataFrame(X.T, index=sym, columns=info.gsm)

# --- DSRCT in culture (from ARCHS4)
Gd = pd.read_csv(D + 'dsrct/groups.csv'); A = pd.read_csv(D + 'dsrct/alias.tsv', sep='\t', header=None, names=['run', 'alias', 'exp'])
A['gsm'] = [next((m for m in re.findall(r'GSM\d+', str(a) + ' ' + str(e))), None) for a, e in zip(A.alias, A.exp)]
Gd = Gd.merge(A[['run', 'gsm']], on='run', how='left')
with h5py.File(H5, 'r') as f:
    gsm = f['meta/samples/geo_accession'][:].astype(str); s2 = f['meta/genes/symbol'][:].astype(str); assert (s2 == sym).all()
    pos = pd.Series(np.arange(len(gsm)), index=gsm); tutti = sorted(set(Gd.gsm.dropna())); assert all(x in pos.index for x in tutti)
    idx = np.sort(pos[tutti].values); m = f['data/expression']
    Xd = (m[:, idx].T if m.shape[0] == len(sym) else m[idx, :]).astype(np.int64)
Cd = pd.DataFrame(Xd.T, index=sym, columns=gsm[idx])
for (st, tp, cf), g in Gd.groupby(['studio', 'tipo', 'confronto'], sort=False):
    for lato in ('perdita', 'controllo'):
        for x in sorted(set(g[g.lato == lato].gsm)): dis.append(dict(tumore='DSRCT', tipo='spento' if tp == 'perdita' else 'acceso', studio=st, confronto=cf, lato=lato, gsm=x))
dis = pd.DataFrame(dis); dis.to_csv(O + 'culture_design.tsv', sep='\t', index=False)
print(dis.groupby(['tumore', 'tipo']).apply(lambda g: g.drop_duplicates(['studio', 'confronto']).shape[0]).to_dict(), '| lato "perdita" = campioni trattati (spenti o, per "acceso", con la fusione)')
tot = pd.concat([C, Cd.loc[:, [c for c in Cd.columns if c not in C.columns]]], axis=1); tot = tot.groupby(level=0).sum()
tot = tot[tot.sum(axis=1) >= 10]; tot.to_csv(O + 'culture_counts.tsv.gz', sep='\t'); print('coltura: geni', tot.shape[0], 'campioni', tot.shape[1])

# --- ICGC Ewing sarcoma tumors (raw counts, one sample per donor, as in survival_prepare_icgc.py)
I = D + 'survival/icgc/'; hdr = lambda n: gzip.open(I + f'hdr_{n}.tsv.gz', 'rt').readline().rstrip('\n').split('\t')
def tab(n, cols=None):
    out = []
    for f in sorted(glob.glob(I + f'*__{n}__*.gz')):
        try: out.append(pd.read_csv(f, sep='\t', header=None, names=hdr(n), dtype=str, usecols=cols, quoting=3))
        except pd.errors.EmptyDataError: pass
    return pd.concat(out, ignore_index=True)
spe = tab('specimen').drop_duplicates('icgc_specimen_id').set_index('icgc_specimen_id')
E = tab('exp_seq', cols=['icgc_donor_id', 'icgc_specimen_id', 'icgc_sample_id', 'gene_id', 'raw_read_count']); E['raw'] = pd.to_numeric(E.raw_read_count, errors='coerce')
cs = E[['icgc_donor_id', 'icgc_specimen_id', 'icgc_sample_id']].drop_duplicates(); cs['tipo'] = spe.specimen_type.reindex(cs.icgc_specimen_id).values
cs['ord'] = (~cs.tipo.fillna('').str.startswith('Primary')).astype(int); sc = cs.sort_values(['icgc_donor_id', 'ord', 'icgc_sample_id']).drop_duplicates('icgc_donor_id')
E = E[E.icgc_sample_id.isin(sc.icgc_sample_id)]; Xi = E.pivot_table(index='gene_id', columns='icgc_donor_id', values='raw', aggfunc='sum')
hg = pd.read_csv(DATI + 'geo/hgnc.tsv', sep='\t', dtype=str, usecols=['symbol', 'ensembl_gene_id']).dropna().drop_duplicates('ensembl_gene_id').set_index('ensembl_gene_id').symbol
Xi = Xi[Xi.index.isin(hg.index)]; Xi.index = hg.reindex(Xi.index).values; Xi = Xi.groupby(level=0).sum().round().astype(int)
Xi.to_csv(O + 'icgc_counts.tsv.gz', sep='\t'); print('ICGC Ewing: geni', Xi.shape[0], 'tumori', Xi.shape[1])

# --- DSRCT tumors of the patients (counts of the authors; R1 + R2 summed; DSRCT tissue only)
M = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); M.index = [x.split('_', 1)[1] for x in M.index]; M = M.groupby(level=0).sum()
camp = pd.Index([re.sub(r'_?R[12]$', '', c) for c in M.columns]); M = M.T.groupby(camp.values).sum().T
es = pd.read_csv(D + 'dsrct_tumors/result.csv', index_col=0); ok = [c for c in M.columns if c in es.index and es.tessuto[c] == 'DSRCT']
print('DSRCT: colonne', M.shape[1], '| in esito come DSRCT', len(ok)); M[ok].round().astype(int).to_csv(O + 'dsrct_tum_counts.tsv.gz', sep='\t')
reg = sorted(set(pd.read_csv(D + 'splicing_regulators.csv').gene) | {'MBNL1', 'MBNL2', 'MBNL3'}); open(O + 'regulators.txt', 'w').write('\n'.join(reg)); print('regolatori', len(reg))
