import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Counts the k-mers of the junctions of the panel in the raw reads (compressed FASTQ read as a stream, only the first MAXB bytes;
# if the file is already in dati/reads/, that copy is read).
import sys, os, json, time, numpy as np
sys.path.insert(0, RADICE[:-1]); import logan_psi as L
import fastq_stream as FS
D = RADICE + ''; K = L.K; A = L.A
def conta(buf, acc):
    a = np.frombuffer(buf, np.uint8); c = L.LUT[a]; n = len(a)
    if n < K: return
    bad = (c > 3).astype(np.int32); cs = np.concatenate(([0], np.cumsum(bad))); m = n - K + 1; okw = (cs[K:K + m] - cs[:m]) == 0
    c32 = (c & 3).astype(np.uint32); km = np.zeros(n - A + 1, np.uint32)
    for j in range(A): km = (km << np.uint32(2)) | c32[j:n - A + 1 + j]
    for p in np.flatnonzero(L.TAB[km[:m] & np.uint32(0xFFFFFF)] & okw):
        t = L.KM.get(buf[p:p + K])
        if t is not None: acc[t] = acc.get(t, 0.0) + 1.0
def quantifica(run, url, maxb=1_200_000_000, cart='trab', dim=None, _taglia=0):
    # Reads the first maxb bytes of the file as a stream (fastq_stream.leggi): if the connection drops, it resumes from the byte
    # it had reached, with checks on the server response and on the FASTQ structure.
    os.makedirs(D + cart, exist_ok=True); f = D + f'{cart}/{run}.json'
    if os.path.exists(f) and not os.environ.get('FMS_FROM_SCRATCH'): return json.load(open(f))      # with FMS_FROM_SCRATCH (--from-scratch) the measurement is made again
    loc = DATI + 'reads/' + os.path.basename(url)      # local copy of the file, if it was downloaded with the data list
    acc, tot, nl, cz, tent, err = FS.leggi(url, maxb, conta, {}, dim=dim, loc=loc, blocco=1 << 22, _taglia=_taglia)
    if err or tot == 0: return {'errore': err or '?'}
    out = {'byte': tot, 'letture': nl // 4, 'byte_compressi': cz, 'riprese': tent}
    for n, t in L.TG.items(): out[n] = (acc.get((int(n), 'inc'), 0.0) / max(len(t['inc']), 1), acc.get((int(n), 'sk'), 0.0) / max(len(t['sk']), 1))
    json.dump(out, open(f, 'w')); return out
if __name__ == '__main__':
    import pandas as pd
    R = pd.read_csv(D + 'trabectedin_runs.csv'); r = R.iloc[0]; t = time.time()
    q = quantifica(r.run_accession, r.fastq_ftp.split(';')[0], maxb=150_000_000)
    print(r.run_accession, r.sample_title, q.get('errore') or f"{q['letture']/1e6:.1f} milioni di letture in {time.time()-t:.0f} s; eventi con segnale {sum(1 for n in L.TG if sum(q[n]) > 0)}; copertura mediana {np.median([sum(q[n]) for n in L.TG]):.1f}")
    os.remove(D + f'trab/{r.run_accession}.json')
