import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Reads the Treehouse matrix as a stream and keeps all the genes for the sarcoma samples only.
import sys, subprocess, pandas as pd
D = RADICE + 'treehouse/'
m = pd.read_csv(D + 'clinical.tsv', sep='\t', low_memory=False)
dis = m.disease.fillna('')
ok = set(m.th_dataset_id[dis.str.contains('sarcoma', case=False) & ~dis.isin(['uterine carcinosarcoma', 'gliosarcoma'])])
U = 'https://xena.treehouse.gi.ucsc.edu/download/Tumor-25.01-Polya_hugo_log2tpm_58581genes_2025-02-27.tsv'
LOC = DATI + 'treehouse/' + U.split('/')[-1]          # the matrix downloaded as it is (reproduce/download.py treehouse), if present; otherwise it is read as a stream
class _F:
    def __init__(s): s.stdout = open(LOC, 'rb')
    def wait(s): return 0
p = _F() if _os.path.exists(LOC) else subprocess.Popen(['curl', '-s', '--speed-limit', '20000', '--speed-time', '120', U], stdout=subprocess.PIPE)
idx = None; n = 0
with open(D + 'sarcomi_all_genes.tsv', 'wb') as o:
    for i, l in enumerate(p.stdout):
        f = l.rstrip(b'\n').split(b'\t')
        if i == 0:
            idx = [0] + [j for j, x in enumerate(f) if x.decode() in ok]; print('campioni tenuti', len(idx) - 1, flush=True)
        o.write(b'\t'.join(f[j] for j in idx) + b'\n'); n += 1
        if i % 10000 == 0: print(i, flush=True)
print('righe lette', n, 'curl', p.wait())
