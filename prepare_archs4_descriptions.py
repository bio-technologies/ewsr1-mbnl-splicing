import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Sample descriptions of all the samples of ARCHS4 v2.6 (no expression): accession, series, title, characteristics, source.
# It is the table read by the STAG2 analysis to find the samples. -> nat/archs4_meta.parquet
# usage: python prepare_archs4_descriptions.py [output file]
import sys, h5py, numpy as np, pandas as pd
out = sys.argv[1] if len(sys.argv) > 1 else RADICE + 'nat/archs4_meta.parquet'
_os.makedirs(_os.path.dirname(out), exist_ok=True)
COL = ['geo_accession', 'series_id', 'title', 'characteristics_ch1', 'source_name_ch1']
with h5py.File(DATI + 'archs4/human_gene_v2.6.h5', 'r') as f:
    m = f['meta/samples']
    d = {k: np.array([x.decode('utf-8', 'replace') if isinstance(x, bytes) else str(x) for x in m[k][:]]) for k in COL}
M = pd.DataFrame(d)[COL]; M.to_parquet(out, index=False); print('samples', len(M), '->', out)
