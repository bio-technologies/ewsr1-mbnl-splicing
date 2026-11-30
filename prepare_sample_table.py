import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# From the list of the samples of the Snaptron compilation (samples.tsv, downloaded as it is) makes meta.parquet, the table
# reduced to the 14 columns that all the programs use. usage: python prepare_sample_table.py
import sys, csv, pandas as pd
COL = ['rail_id', 'external_id', 'study', 'study_title', 'study_abstract', 'experiment_title', 'sample_description', 'library_name', 'library_strategy', 'library_source',
       'library_selection', 'sample_attributes', 'sample_name', 'sample_title']
src = RADICE + 'samples.tsv' if _os.path.exists(RADICE + 'samples.tsv') else DATI + 'snaptron/samples.tsv'
M = pd.read_csv(src, sep='\t', dtype=str, usecols=COL, quoting=csv.QUOTE_NONE)[COL]
out = sys.argv[1] if len(sys.argv) > 1 else RADICE + 'meta.parquet'; M.to_parquet(out, index=False); print('campioni', len(M), '->', out)
