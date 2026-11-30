import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Pilot 23b: prepares the ICGC BOCA-FR collection (Ewing, Institut Curie). Rule in the work log (18/11/2026).
import sys, glob, gzip, json, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''; S = D + 'survival/'; I = S + 'icgc/'
J = json.load(open(D + 'stjude_cloud/signature_h.json')); PRO = J['pro']; NORM = J['stroma']
hdr = lambda n: gzip.open(I + f'hdr_{n}.tsv.gz', 'rt').readline().rstrip('\n').split('\t')
def tab(n, cols=None):
    fs = sorted(glob.glob(I + f'*__{n}__*.gz')); out = []
    for f in fs:
        try: out.append(pd.read_csv(f, sep='\t', header=None, names=hdr(n), dtype=str, usecols=cols, quoting=3))
        except pd.errors.EmptyDataError: pass
    return pd.concat(out, ignore_index=True)
don = tab('donor').drop_duplicates('icgc_donor_id').set_index('icgc_donor_id'); spe = tab('specimen').drop_duplicates('icgc_specimen_id').set_index('icgc_specimen_id')
print('donatori', len(don), '| stato:', don.donor_vital_status.value_counts(dropna=False).to_dict()); print('tipi di campione:', spe.specimen_type.value_counts().to_dict())
E_ = tab('exp_seq', cols=['icgc_donor_id', 'icgc_specimen_id', 'icgc_sample_id', 'gene_id', 'normalized_read_count', 'raw_read_count'])
E_['raw'] = pd.to_numeric(E_.raw_read_count, errors='coerce'); print('righe espressione', len(E_), 'donatori', E_.icgc_donor_id.nunique(), 'campioni', E_.icgc_sample_id.nunique(), 'conteggi grezzi presenti:', float(E_.raw.notna().mean()))
# one sample per donor: primary tumor if indicated, otherwise the first by code
cs = E_[['icgc_donor_id', 'icgc_specimen_id', 'icgc_sample_id']].drop_duplicates(); cs['tipo'] = spe.specimen_type.reindex(cs.icgc_specimen_id).values
cs['ord'] = (~cs.tipo.fillna('').str.startswith('Primary')).astype(int); scelti = cs.sort_values(['icgc_donor_id', 'ord', 'icgc_sample_id']).drop_duplicates('icgc_donor_id')
print('campioni per donatore:', cs.groupby('icgc_donor_id').size().value_counts().to_dict(), '| tipo dei scelti:', scelti.tipo.value_counts(dropna=False).to_dict())
E_ = E_[E_.icgc_sample_id.isin(scelti.icgc_sample_id)]
X = E_.pivot_table(index='gene_id', columns='icgc_donor_id', values='raw', aggfunc='sum')
hg = pd.read_csv(DATI + 'geo/hgnc.tsv', sep='\t', dtype=str, usecols=['symbol', 'ensembl_gene_id']).dropna().drop_duplicates('ensembl_gene_id').set_index('ensembl_gene_id').symbol
X = X[X.index.isin(hg.index)]; X.index = hg.reindex(X.index).values; X = X.groupby(level=0).sum()
print('profondità (milioni di conteggi): min %.1f mediana %.1f' % (X.sum().min() / 1e6, X.sum().median() / 1e6))
cpm = X / X.sum() * 1e6; L = np.log2(cpm + 1); L = L[cpm.median(axis=1) >= 1]
c = don.loc[L.columns].copy(); num = lambda s: pd.to_numeric(s, errors='coerce')
morto = c.donor_vital_status == 'deceased'
c['os_t'] = np.where(morto, num(c.donor_survival_time), num(c.donor_interval_of_last_followup).fillna(num(c.donor_survival_time))) / 30.44
c['os_ev'] = morto.astype(int)
ri = num(c.donor_relapse_interval); c['efs_ev'] = (ri.notna() | morto).astype(int); c['efs_t'] = np.where(ri.notna(), ri / 30.44, c.os_t)
c['eta'] = num(c.donor_age_at_diagnosis); c['sesso'] = c.donor_sex.str[0].str.upper(); c['primario'] = 1
c['stadio'] = c.donor_tumour_stage_at_diagnosis; c['meta'] = c.stadio.map(lambda x: float(str(x).lower().startswith('metast')) if isinstance(x, str) and x else float('nan'))   # 'Non-metastatic' is not metastatic; missing stage = missing
print('stadio:', c.stadio.value_counts(dropna=False).to_dict())
c = c[['os_t', 'os_ev', 'efs_t', 'efs_ev', 'eta', 'sesso', 'primario', 'stadio', 'meta', 'donor_vital_status']]
ok = c.os_t.notna() & (c.os_t > 0) & c.donor_vital_status.isin(['alive', 'deceased']); print('con sopravvivenza utilizzabile:', int(ok.sum()), 'su', len(c)); c = c[ok]
# duplicates with A, B, C
dd = []
for n in 'ABC':
    y = pd.read_csv(S + f'{n}_clin.tsv', sep='\t', index_col=0)
    for i, r in c.iterrows():
        k = y[(y.sesso == r.sesso) & ((y.eta - r.eta).abs() <= 1) & ((y.os_t - r.os_t).abs() <= 1)]
        for j in k.index: dd.append((i, n, j, r.sesso, r.eta, round(float(y.eta[j]), 1), round(r.os_t, 1), round(float(y.os_t[j]), 1)))
print('coppie sospette con A, B, C:', len(dd)); [print('  ', x) for x in dd]
c = c.drop(index=sorted(set(x[0] for x in dd)))
L = L[c.index]; Z = L.sub(L.mean(axis=1), axis=0).div(L.std(axis=1, ddof=1).replace(0, np.nan), axis=0).dropna()
for n, G in [('pro', PRO), ('norm', NORM)]:
    g = [x for x in G if x in Z.index]; c[n] = Z.loc[g].mean().values; print(n, 'geni presenti', len(g), 'su', len(G)); assert len(g) >= .7 * len(G)
for g in ['MBNL1', 'MBNL2', 'MBNL3', 'MYBL2', 'MKI67']: c[g] = Z.loc[g].values if g in Z.index else np.nan
Z.to_csv(S + 'D_z.tsv.gz', sep='\t', float_format='%.4f'); c.to_csv(S + 'D_clin.tsv', sep='\t')
print('D pazienti', len(c), 'morti', int(c.os_ev.sum()), 'eventi EFS', int(c.efs_ev.sum()), 'geni', len(Z), '| metastatici alla diagnosi', int(c.meta.sum()))
print('valutabile secondo la regola (>= 40 pazienti e >= 12 morti):', bool(len(c) >= 40 and c.os_ev.sum() >= 12))
