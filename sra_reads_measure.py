import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Measurement from the reads, for runs that are not in the Logan assemblies.
# Source: public NCBI copy (https://sra-pub-run-odp.s3.amazonaws.com/sra/<run>/<run>), read with fastq-dump (sra-tools 3.4.1).
# Same 31-mers and same counting as the reader of the ENA files; check of 29/11/2026: counts identical to those from the ENA files.
# The 31-mers are those of study2025/targets.json (the 32 exons of the signature and the fusion junctions).
# For each run: uses dati/sra/<run>.sra if it was already downloaded (reproduce/download.py), otherwise downloads the .sra file and
# deletes it at the end; counts; writes <folder>/ena/results/<run>_1.json (and _2.json if paired).
# usage: python sra_reads_measure.py <folder> <list.tsv: run, expected reads, PAIRED or SINGLE> [processes]
import sys, json, time, subprocess, numpy as np
from multiprocessing import Pool
K, A = 31, 16
TG = json.load(open(RADICE + 'study2025/targets.json')); NOMI = list(TG); RC = str.maketrans('ACGT', 'TGCA'); KM = {}
for n, nome in enumerate(NOMI):
    for k in TG[nome]:
        for s in (k, k.translate(RC)[::-1]): KM[s.encode()] = n      # each 31-mer and its reverse complement
LUT = np.full(256, 4, np.uint8)
for i, ch in enumerate(b'ACGT'): LUT[ch] = i
TAB = np.zeros(1 << 24, bool)                                        # first filter: the last 12 bases of the first 16 of every 31-mer
for k in KM:
    v = 0
    for ch in k[:A]: v = (v << 2) | int(LUT[ch])
    TAB[v & 0xFFFFFF] = True
def conta(buf, acc):
    a = np.frombuffer(buf, np.uint8); c = LUT[a]; n = len(a)
    if n < K: return
    cs = np.concatenate(([0], np.cumsum((c > 3).astype(np.int32)))); m = n - K + 1; okw = (cs[K:K + m] - cs[:m]) == 0
    c32 = (c & 3).astype(np.uint32); km = np.zeros(n - A + 1, np.uint32)
    for j in range(A): km = (km << np.uint32(2)) | c32[j:n - A + 1 + j]
    for p in np.flatnonzero(TAB[km[:m] & np.uint32(0xFFFFFF)] & okw):
        t = KM.get(buf[p:p + K])
        if t is not None: acc[t] += 1.0
FD = _os.environ.get('FMS_FASTQ_DUMP', 'fastq-dump')   # on Linux: FMS_FASTQ_DUMP=fastq-dump
def tratto(job):
    sra, a, b, coppie = job
    pr = subprocess.Popen([FD, '--split-spot', '-N', str(a), '-X', str(b), '-Z', sra], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    acc = [np.zeros(len(NOMI)), np.zeros(len(NOMI))]; nl = 0; resto = b''; byte = [0, 0]
    while True:
        ch = pr.stdout.read(1 << 22)
        if not ch: break
        buf = resto + ch; cut = buf.rfind(b'\n')
        if cut < 0: resto = buf; continue
        resto = buf[cut + 1:]; x = np.frombuffer(buf[:cut + 1], np.uint8); fine = (x == 10)
        if coppie:
            riga = nl + np.cumsum(fine) - fine; seconda = (riga % 8) >= 4
            for m in (0, 1):
                y = x.copy(); y[seconda if m == 0 else ~seconda] = 78      # the bases of the other read are masked with N
                conta(y.tobytes(), acc[m]); byte[m] += int((~seconda).sum() if m == 0 else seconda.sum())
        else:
            conta(x.tobytes(), acc[0]); byte[0] += len(x)
        nl += int(fine.sum())
    rc = pr.wait()
    return a, b, rc, nl, len(resto), acc[0], acc[1], byte
if __name__ == '__main__':
    CART = RADICE + sys.argv[1].strip('/') + '/'; npr = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    _os.makedirs(CART + 'sra', exist_ok=True); _os.makedirs(CART + 'ena/results', exist_ok=True)
    DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')      # the folder of the downloaded files
    L = [x.split('\t') for x in open(RADICE + sys.argv[2], encoding='utf-8').read().split('\n') if x.strip() and not x.startswith('#')]
    falliti = []                                    # runs that could not be measured: the program ends with exit code 1
    for corsa, attese, layout in L:
        attese = int(attese); coppie = layout.strip() == 'PAIRED'; per = 8 if coppie else 4
        if _os.path.exists(CART + 'ena/results/%s_1.json' % corsa) and not _os.environ.get('FMS_FROM_SCRATCH'): print(corsa, 'già fatta', flush=True); continue      # with FMS_FROM_SCRATCH the stored measurement is redone
        t0 = time.time(); loc = DATI + 'sra/%s.sra' % corsa; mio = not _os.path.exists(loc)      # a run already downloaded (rows 'sra/' of the data list) is used as it is and kept
        sra = CART + 'sra/%s.sra' % corsa if mio else loc; rc = 0
        for _ in range(4 if mio else 0):
            rc = subprocess.call(['curl', '-s', '-f', '-C', '-', '--retry', '5', '--speed-limit', '20000', '--speed-time', '120', '-o', sra,
                                  'https://sra-pub-run-odp.s3.amazonaws.com/sra/%s/%s' % (corsa, corsa)])
            if rc == 0: break
        if rc != 0: print(corsa, 'ERRORE: file non scaricato dalla copia pubblica di NCBI (curl %d)' % rc, flush=True); falliti.append(corsa); continue
        dim = _os.path.getsize(sra); t1 = time.time(); passo = 1500000
        J = [(sra, a, min(a + passo - 1, attese), coppie) for a in range(1, attese + 1, passo)]
        acc = [np.zeros(len(NOMI)), np.zeros(len(NOMI))]; nl = 0; byte = [0, 0]; male = []
        with Pool(npr) as p:
            for a, b, rc, n, r, a1, a2, by in p.imap_unordered(tratto, J):
                if rc != 0 or r != 0 or n != per * (b - a + 1): male.append((a, b, rc, n, r))
                acc[0] += a1; acc[1] += a2; nl += n; byte[0] += by[0]; byte[1] += by[1]
        if male or nl != per * attese:
            print(corsa, 'ERRORE: lettura incompleta (righe %d, attese %d; tratti con problemi %s): nessun file scritto' % (nl, per * attese, male[:3]), flush=True); falliti.append(corsa)
        else:
            for m in ((0, 1) if coppie else (0,)):
                out = {'letture': nl // per, 'byte': byte[m], 'byte_compressi': dim, 'riprese': 0, 'fonte': 'NCBI SRA (sra-pub-run-odp), fastq-dump --split-spot',
                       'c': {NOMI[i]: round(float(acc[m][i]) / len(TG[NOMI[i]]), 4) for i in np.flatnonzero(acc[m])}}
                json.dump(out, open(CART + 'ena/results/%s_%d.json' % (corsa, m + 1), 'w'))
            print(corsa, 'fatta | %d letture | file %.2f GB | scaricamento %.1f min, conteggio %.1f min' % (nl // per, dim / 1e9, (t1 - t0) / 60, (time.time() - t1) / 60), flush=True)
        try: _os.remove(sra) if mio else None      # only the file downloaded here is deleted
        except OSError: pass
    print('FINITO', flush=True)
    if falliti: sys.exit('ERRORE: corse non misurate: ' + ' '.join(falliti))
