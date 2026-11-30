import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# LINCS Phase I signatures of genes silenced one by one (trt_sh.cgs: consensus signatures across several shRNAs) in the eight cell lines used for genes
# silenced, averaged per (silenced gene, line), on the 978 directly measured genes (landmark). This is the preparation read by lincs_knockdown_screen.py
# (Table S3, row on the genes silenced in LINCS). Same calculation as an earlier script of ours (14/11/2026), which is not
# in this repository; here only the silenced-gene part, and the gene list derived from the GSE92742 files.
# Input (GEO GSE92742, as downloaded; see reproduce/data.tsv):
#   dati/lincs/GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx.gz, dati/lincs/GSE92742_Broad_LINCS_sig_info.txt.gz,
#   dati/lincs/GSE92742_Broad_LINCS_gene_info.txt.gz
# Output: dati/lincs_prep/kd_sh.npy, kd_sh.tsv, genes.tsv. The decompressed gctx file (23 GB) is written to a temporary folder
#   (variable FMS_TMP, otherwise the system one) and is deleted at the end.
# usage: python lincs_prepare.py
import gzip, shutil, tempfile, h5py, numpy as np, pandas as pd
L = DATI + 'lincs/'; O = DATI + 'lincs_prep/'; P = 'GSE92742_Broad_LINCS_'
CELLS = ['A375', 'A549', 'HA1E', 'HCC515', 'HT29', 'MCF7', 'PC3', 'VCAP']
_os.makedirs(O, exist_ok=True)
gctx = _os.path.join(_os.environ.get('FMS_TMP', tempfile.gettempdir()), 'lincs_level5_phase1.gctx')
if not _os.path.exists(gctx):
    with gzip.open(L + P + 'Level5_COMPZ.MODZ_n473647x12328.gctx.gz', 'rb') as a, open(gctx, 'wb') as b: shutil.copyfileobj(a, b, 1 << 24)
    print('decompresso', _os.path.basename(gctx), _os.path.getsize(gctx), flush=True)
sig = pd.read_csv(L + P + 'sig_info.txt.gz', sep='\t', dtype=str); sig = sig[sig.cell_id.isin(CELLS)]
sh = sig[sig.pert_type == 'trt_sh.cgs'].assign(name=lambda d: d.pert_iname)
gi = pd.read_csv(L + P + 'gene_info.txt.gz', sep='\t', dtype=str)
genes = list(gi.loc[gi.pr_is_lm == '1', 'pr_gene_id'])      # in the order of the gene_info file (the same as the preparation of 14/11)
with h5py.File(gctx, 'r') as f:
    rid = f['0/META/ROW/id'][:].astype(str); cid = f['0/META/COL/id'][:].astype(str); m = f['0/DATA/0/matrix']
    pos = {g: i for i, g in enumerate(rid)}; gidx = np.array([pos[g] for g in genes])
    print('geni misurati', len(genes), flush=True)
    cpos = pd.Series(np.arange(len(cid)), index=cid)
    t = sh.assign(row=cpos.reindex(sh.sig_id.values).values).dropna(subset=['row']).sort_values('row')
    rows = t.row.astype(int).values
    X = np.zeros((len(rows), len(gidx)), dtype=np.float32)
    for k in range(0, len(rows), 20000):
        X[k:k + 20000] = m[rows[k:k + 20000], :][:, gidx]
        print('sh', min(k + 20000, len(rows)), len(rows), flush=True)
key = t.name.values + '\t' + t.cell_id.values
u, inv = np.unique(key, return_inverse=True)
S = np.zeros((len(u), X.shape[1]), dtype=np.float64); np.add.at(S, inv, X); S /= np.bincount(inv)[:, None]
np.save(O + 'kd_sh.npy', S.astype(np.float32))
pd.DataFrame([x.split('\t') for x in u], columns=['name', 'cell']).to_csv(O + 'kd_sh.tsv', sep='\t', index=False)
gi.set_index('pr_gene_id').loc[genes].reset_index().to_csv(O + 'genes.tsv', sep='\t', index=False)
print('sh firme', len(rows), '-> medie', len(u), flush=True)
_os.remove(gctx); print('cancellato', _os.path.basename(gctx))
