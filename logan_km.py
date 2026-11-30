import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Generic Logan reader: abundance (ka) of the unitigs that contain the 31-mers of a set of targets.
# usage as a module: L = Lettore(json name -> list of 31-mers); L.quantifica(run, folder)
import os, re, json, time, subprocess, numpy as np, zstandard
K, A = 31, 16; RC = str.maketrans('ACGT', 'TGCA'); KA = re.compile(rb'ka:f:([0-9.]+)')
class Lettore:
    def __init__(s, T):
        s.T = T; s.nomi = list(T); s.KM = {}
        for n, nome in enumerate(s.nomi):
            for k in T[nome]:
                for x in (k, k.translate(RC)[::-1]): s.KM[x.encode()] = n
        s.LUT = np.full(256, 4, np.uint8)
        for i, ch in enumerate(b'ACGT'): s.LUT[ch] = i
        s.TAB = np.zeros(1 << 24, bool)
        for k in s.KM:
            v = 0
            for ch in k[:A]: v = (v << 2) | int(s.LUT[ch])
            s.TAB[v & 0xFFFFFF] = True
    def scandisci(s, buf, acc):
        a = np.frombuffer(buf, np.uint8); c = s.LUT[a]; n = len(a)
        if n < K: return
        cs = np.concatenate(([0], np.cumsum((c > 3).astype(np.int32)))); m = n - K + 1; okw = (cs[K:K + m] - cs[:m]) == 0
        c32 = (c & 3).astype(np.uint32); km = np.zeros(n - A + 1, np.uint32)
        for j in range(A): km = (km << np.uint32(2)) | c32[j:n - A + 1 + j]
        cand = np.flatnonzero(s.TAB[km[:m] & np.uint32(0xFFFFFF)] & okw)
        if len(cand) == 0: return
        hd = np.flatnonzero(a == 62)
        for p in cand:
            t = s.KM.get(buf[p:p + K])
            if t is None: continue
            h = hd[np.searchsorted(hd, p, 'right') - 1]; mm = KA.search(buf, int(h), int(h) + 200); acc[t] += float(mm.group(1)) if mm else 0.0
    def quantifica(s, run, cart):
        f = os.path.join(cart, run + '.json')
        if os.path.exists(f) and not _os.environ.get('FMS_FROM_SCRATCH'): return json.load(open(f))
        u = (lambda _p: ('file:///' + _p) if _os.path.exists(_p) else f'https://logan-pub.s3.amazonaws.com/u/{run}/{run}.unitigs.fa.zst')(DATI + f'logan/{run}.unitigs.fa.zst')   # file downloaded as is in dati/logan/, otherwise streamed from Logan
        err = '?'
        for tent in range(6):
            acc = np.zeros(len(s.nomi)); tot = 0
            pr = subprocess.Popen(['curl', '-s', '-f', '--speed-limit', '100000', '--speed-time', '40', '--connect-timeout', '30', u], stdout=subprocess.PIPE)
            try:
                rd = zstandard.ZstdDecompressor().stream_reader(pr.stdout); resto = b''
                while True:
                    ch = rd.read(1 << 25)
                    if not ch: break
                    buf = resto + ch; cut = buf.rfind(b'\n>')
                    if cut < 0: resto = buf; continue
                    resto = buf[cut + 1:]; s.scandisci(buf[:cut + 1], acc); tot += cut + 1
                if resto: s.scandisci(resto, acc); tot += len(resto)
                if pr.wait() == 0 and tot > 0: break
                err = 'curl'
            except Exception as e:
                err = str(e)[:80]
                try: pr.kill()
                except Exception: pass
            time.sleep(5 + 5 * tent)
        else: return {'errore': err}
        out = {'byte': tot, 'c': {s.nomi[i]: round(float(acc[i]) / len(s.T[s.nomi[i]]), 4) for i in np.flatnonzero(acc)}}
        json.dump(out, open(f, 'w')); return out
