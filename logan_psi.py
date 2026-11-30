import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Measures the panel events from Logan unitigs (junction k-mers weighted by abundance).
# usage as a module: quantifica(run) -> {event: (inclusion, skipping)}
import sys, os, re, json, time, urllib.request, numpy as np, pandas as pd, zstandard
D = RADICE + ''; K = 31; A = 16
P = pd.read_csv(D + 'signature_panel.csv')
COMP = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(COMP)[::-1]
def seq(ch, s0, e0):                       # 0-based, end excluded
    for k in range(5):
        try:
            u = f'https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={ch};start={s0};end={e0}'
            return json.loads(urllib.request.urlopen(u, timeout=60).read())['dna'].upper()
        except Exception: time.sleep(2 + 2 * k)
    raise RuntimeError('UCSC')
def bersagli():
    f = D + 'logan/targets.json'
    if os.path.exists(f): return json.load(open(f))
    T = {}
    for n, r in enumerate(P.itertuples()):
        up = seq(r.chr, r.a - 31, r.a - 1); ca = seq(r.chr, r.b, r.c - 1); dn = seq(r.chr, r.d, r.d + 30)
        don = seq(r.chr, r.a - 1, r.a + 1)   # first two nt of the intron (GT on + ; CT on -)
        inc = up + ca + dn; sk = up + dn; L = len(ca)
        ki = {inc[i:i + K] for i in range(len(inc) - K + 1) if (i < 30 < i + K) or (i < 30 + L < i + K)}
        ks = {sk[i:i + K] for i in range(len(sk) - K + 1) if i < 30 < i + K}
        com = ki & ks; ki -= com; ks -= com
        T[str(n)] = {'inc': sorted(ki), 'sk': sorted(ks), 'don': don, 'strand': r.strand, 'L': L}
    json.dump(T, open(f, 'w')); return T
TG = bersagli()
KM = {}                                     # 31-mer (bytes) -> (event, type)
for n, t in TG.items():
    for typ in ('inc', 'sk'):
        for k in t[typ]:
            for s in (k, rc(k)): KM[s.encode()] = (int(n), typ)
LUT = np.full(256, 4, np.uint8)
for i, ch in enumerate(b'ACGT'): LUT[ch] = i
def cod16(b):                                # 32-bit code of the first 16 nt
    v = 0
    for ch in b[:A]: v = (v << 2) | int(LUT[ch])
    return v
TAB = np.zeros(1 << 24, bool)
for k in KM: TAB[cod16(k) & 0xFFFFFF] = True
KA = re.compile(rb'ka:f:([0-9.]+)')
def scandisci(buf, acc):
    a = np.frombuffer(buf, np.uint8); c = LUT[a]; n = len(a)
    if n < K: return
    bad = (c > 3).astype(np.int32); cs = np.concatenate(([0], np.cumsum(bad)))
    m = n - K + 1; okw = (cs[K:K + m] - cs[:m]) == 0
    c32 = (c & 3).astype(np.uint32); km = np.zeros(n - A + 1, np.uint32)
    for j in range(A): km = (km << np.uint32(2)) | c32[j:n - A + 1 + j]
    cand = np.flatnonzero(TAB[km[:m] & np.uint32(0xFFFFFF)] & okw)
    if len(cand) == 0: return
    hd = np.flatnonzero(a == 62); hit = {}
    for p in cand:
        t = KM.get(buf[p:p + K])
        if t is None: continue
        h = hd[np.searchsorted(hd, p, 'right') - 1]; hit.setdefault(int(h), []).append(t)
    for h, ts in hit.items():
        mm = KA.search(buf, h, h + 200); ka = float(mm.group(1)) if mm else 0.0
        for (ev, typ) in ts: acc[(ev, typ)] = acc.get((ev, typ), 0.0) + ka
def quantifica(run, forza=False):
    # reads the file as a stream through curl, which gives up and retries if the transfer stalls
    import subprocess
    f = D + f'logan/{run}.json'
    if os.path.exists(f) and not forza and not _os.environ.get('FMS_FROM_SCRATCH'): return json.load(open(f))
    u = (lambda _p: ('file:///' + _p) if _os.path.exists(_p) else f'https://logan-pub.s3.amazonaws.com/u/{run}/{run}.unitigs.fa.zst')(DATI + f'logan/{run}.unitigs.fa.zst')   # file downloaded as is in dati/logan/, otherwise streamed from Logan
    err = '?'
    for tent in range(6):
        acc = {}; tot = 0
        pr = subprocess.Popen(['curl', '-s', '-f', '--speed-limit', '200000', '--speed-time', '40', '--connect-timeout', '30', u], stdout=subprocess.PIPE)
        try:
            rd = zstandard.ZstdDecompressor().stream_reader(pr.stdout); resto = b''
            while True:
                ch = rd.read(1 << 25)
                if not ch: break
                buf = resto + ch; cut = buf.rfind(b'\n>')
                if cut < 0: resto = buf; continue
                resto = buf[cut + 1:]; scandisci(buf[:cut + 1], acc); tot += cut + 1
            if resto: scandisci(resto, acc); tot += len(resto)
            rc_ = pr.wait()
            if rc_ == 0 and tot > 0: break
            err = f'curl {rc_}'
        except Exception as e:
            err = str(e)[:80]
            try: pr.kill()
            except Exception: pass
        time.sleep(5 + 5 * tent)
    else: return {'errore': err}
    out = {'byte': tot}
    for n, t in TG.items():
        out[n] = (acc.get((int(n), 'inc'), 0.0) / max(len(t['inc']), 1), acc.get((int(n), 'sk'), 0.0) / max(len(t['sk']), 1))
    json.dump(out, open(f, 'w')); return out
if __name__ == '__main__':
    t0 = time.time(); bad = [n for n, t in TG.items() if not ((t['strand'] == '+' and t['don'] == 'GT') or (t['strand'] == '-' and t['don'] == 'CT'))]
    print('eventi', len(TG), '| k-mer bersaglio', len(KM), '| eventi con sito di splicing non canonico (controllo coordinate):', bad)
    guasti = []
    for run in sys.argv[1:]:
        t1 = time.time(); r = quantifica(run); print(run, 'errore' in r and r or f"{r['byte']/1e6:.0f} MB di unitig, {time.time()-t1:.0f} s, eventi con segnale {sum(1 for n in TG if sum(r[n]) > 0)}", flush=True)
        if 'errore' in r: guasti.append(run)
    if guasti: sys.exit('ERRORE: corse non misurate: ' + ' '.join(guasti))      # a run that could not be measured is an error, not a silent skip
