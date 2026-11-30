import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Counts, as a stream, the 31-mers of a set of targets (JSON file: name -> list of 31-mers) in the public read files of ENA.
# Only the counts stay on disk: <folder of the targets file>/results/<name>.json. Same count as the reader that made the stored
# measurements in fusion_rna/, pdx_tumors/, cd44/idq/ and ewing_extension/ena6/ (that reader is not in this repository).
# usage: python reads_count_targets.py <targets.json> <list.tsv> [processes] [max_bytes]
#      list.tsv: name <tab> address (without https://); max_bytes limits the reading to the first compressed bytes of each file.
#      A measurement that is already stored is not made again, except with FMS_FROM_SCRATCH. (option --from-scratch of reproduce.py).
#      If the file is already downloaded in dati/reads/ (data list), that copy is read: same bytes, same count.
#      The stream reading (resumes and checks on the server response and on the FASTQ structure) is in fastq_stream.py.
import sys, os, json, time, numpy as np
from multiprocessing import Pool
sys.path.insert(0, RADICE[:-1])
import fastq_stream as FS
K, A = 31, 16
G = {}
def prepara(fb):
    TG = json.load(open(fb)); NOMI = list(TG); RC = str.maketrans('ACGT', 'TGCA'); KM = {}
    for n, nome in enumerate(NOMI):
        for k in TG[nome]:
            for s in (k, k.translate(RC)[::-1]): KM[s.encode()] = n
    LUT = np.full(256, 4, np.uint8)
    for i, ch in enumerate(b'ACGT'): LUT[ch] = i
    TAB = np.zeros(1 << 24, bool)
    for k in KM:
        v = 0
        for ch in k[:A]: v = (v << 2) | int(LUT[ch])
        TAB[v & 0xFFFFFF] = True
    G.update(TG=TG, NOMI=NOMI, KM=KM, LUT=LUT, TAB=TAB, OUT=os.path.join(os.path.dirname(fb), 'results'))
def conta(buf, acc):
    LUT, TAB, KM = G['LUT'], G['TAB'], G['KM']
    a = np.frombuffer(buf, np.uint8); c = LUT[a]; n = len(a)
    if n < K: return
    cs = np.concatenate(([0], np.cumsum((c > 3).astype(np.int32)))); m = n - K + 1; okw = (cs[K:K + m] - cs[:m]) == 0
    c32 = (c & 3).astype(np.uint32); km = np.zeros(n - A + 1, np.uint32)
    for j in range(A): km = (km << np.uint32(2)) | c32[j:n - A + 1 + j]
    for p in np.flatnonzero(TAB[km[:m] & np.uint32(0xFFFFFF)] & okw):
        t = KM.get(buf[p:p + K])
        if t is not None: acc[t] += 1.0
def leggi(job):
    nome, url, maxb = job; TG, NOMI = G['TG'], G['NOMI']; os.makedirs(G['OUT'], exist_ok=True); f = os.path.join(G['OUT'], nome + '.json')
    if os.path.exists(f) and not os.environ.get('FMS_FROM_SCRATCH'): return nome, 'gia fatto'
    t0 = time.time(); loc = DATI + 'reads/' + os.path.basename(url)
    acc, tot, nl, cz, tent, err = FS.leggi(url, maxb, conta, np.zeros(len(NOMI)), loc=loc, blocco=1 << 23)
    if err or tot == 0: return nome, 'ERRORE ' + (err or '?')
    out = {'letture': nl // 4, 'byte': tot, 'byte_compressi': cz, 'riprese': tent, 'c': {NOMI[i]: round(float(acc[i]) / len(TG[NOMI[i]]), 4) for i in np.flatnonzero(acc)}}
    json.dump(out, open(f + '.tmp', 'w')); os.replace(f + '.tmp', f)
    return nome, f"{nl / 4e6:.1f} milioni di letture, {cz / 1e6:.0f} MB, {(time.time() - t0) / 60:.1f} min, {cz / 1e6 / (time.time() - t0):.1f} MB/s"
if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    ass = lambda p: p if os.path.isabs(p) else RADICE + p
    fb, fl = ass(sys.argv[1]), ass(sys.argv[2]); npr = int(sys.argv[3]) if len(sys.argv) > 3 else 4; maxb = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    J = [(a, b, maxb) for a, b in (l.split()[:2] for l in open(fl) if l.strip())]
    print('file', len(J), 'processi', npr, 'bersagli', fb, flush=True); t = time.time(); err = 0
    with Pool(npr, initializer=prepara, initargs=(fb,)) as p:
        for nome, esito in p.imap_unordered(leggi, J): print(nome, esito, flush=True); err += esito.startswith('ERRORE')
    print('FINITO', f'{(time.time() - t) / 60:.1f} min', '| file con errore:', err, flush=True)
    sys.exit(1 if err else 0)
