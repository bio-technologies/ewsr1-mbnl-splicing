import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Stream reading of the compressed (gzip) FASTQ files of ENA, shared by fastq_psi.py and reads_count_targets.py.
# If the connection drops, the reading resumes from the byte it had reached. On 3 December 2026 we saw that a reading with
# resumes, even a single one, can contain wrong bytes without any decompression error: the length of the text stays almost
# the same, but some lines are lost and the number of reads comes out lower. For this reason the reading makes three checks:
#  1. the server response must be the one requested: code 206 with a Content-Range that starts at the requested byte
#     (code 200 only for a reading from the start of the file), and the same file size at every attempt;
#  2. every block of decompressed lines must have the FASTQ structure: 4 lines per read, the first starts with '@',
#     the third with '+', the second and the fourth have the same length;
#  3. if check 2 fails, or the decompression gives an error, the reading goes back to the last return point and resumes
#     from there, with the counts of that point. Return points are at the start of each attempt and every 64 MB of compressed bytes.
#     If the same failure (same line, same content) happens again when resuming from the same point, the error is in the state
#     saved at that point: the reading goes back to the previous point. If it happens again from the start of the file, it stops with an error.
# An error of the gzip integrity check (only when the file is read to the end) stops the reading with an error.
# Without errors the result is identical to that of the reading without checks.
import os, re, copy, time, zlib, subprocess, numpy as np

TENTATIVI, GUASTI_MAX, PASSO = 200, 40, 1 << 26      # default values (the tests can change them)

class Locale:
    # In place of curl, when the file is already downloaded in dati/reads/: the same bytes that curl -r from-to would give
    # (ends included; empty or 0 = up to the end of the file). The count is identical to the one made from the stream.
    def __init__(s, f, da, a):
        s.h = open(f, 'rb'); s.h.seek(da); s.n = None if not a else max(0, int(a) + 1 - da); s.stdout = s
    def read(s, k):
        if s.n is not None: k = min(k, s.n)
        b = s.h.read(k) if k > 0 else b''
        if s.n is not None: s.n -= len(b)
        return b
    def wait(s): s.h.close(); return 0
    def kill(s): s.h.close()

class Struttura:
    # Checks the FASTQ structure of blocks of complete lines. The state (lines already seen; length of the last sequence
    # if its quality line is in the next block) passes from one block to the next.
    def __init__(s): s.nl = 0; s.lseq = -1
    def controlla(s, a):
        # a: bytes of complete lines. Returns None if the block is good, otherwise (index of the first wrong line
        # in the block, its first byte, its line end). The state changes only if the block is good.
        pos = np.flatnonzero(a == 10)                          # end of each line
        n = len(pos)
        if not n: return None
        ini = np.empty_like(pos); ini[0] = 0; ini[1:] = pos[:-1] + 1
        lun = pos - ini
        fase = (s.nl + np.arange(n)) % 4
        c0 = a[ini]                                            # first character of each line (the line end if the line is empty)
        cattiva = ((fase == 0) & (c0 != 64)) | ((fase == 2) & (c0 != 43))
        prima = np.empty(n, dtype=lun.dtype)                   # length of the line two positions before (the sequence)
        prima[2:] = lun[:-2]; prima[:2] = s.lseq
        cattiva |= (fase == 3) & (lun != prima)                # quality as long as the sequence
        if cattiva.any():
            i = int(np.argmax(cattiva)); return i, int(ini[i]), int(pos[i])
        dopo = (s.nl + n) % 4                                  # phase of the first line of the next block
        if dopo == 2: s.lseq = int(lun[-1])
        elif dopo == 3: s.lseq = int(lun[-2]) if n >= 2 else s.lseq
        else: s.lseq = -1
        s.nl += n
        return None

class Rifiuto(Exception): pass       # wrong server response: no byte is used, the attempt is repeated from the same byte
class Guasto(Exception):             # wrong bytes already used: the reading goes back to the last return point
    def __init__(s, riga, impronta):
        super().__init__(f'struttura FASTQ non valida alla riga {riga + 1}'); s.riga, s.impronta = riga, impronta

FINE_TESTA = bytes([13, 10, 13, 10])  # end of the HTTP headers

def risposta(testa, da, totale):
    # Checks the HTTP headers (curl -i) of an attempt that asks for the bytes from 'da' onward.
    # Returns (file size, bytes expected at the end of the range) or raises Rifiuto.
    m = re.match(rb'HTTP/[\d.]+ (\d{3})', testa)
    if not m: raise Rifiuto('risposta senza codice')
    cod = int(m.group(1))
    cr = re.search(rb'(?im)^content-range:\s*bytes\s+(\d+)-(\d+)/(\d+|\*)\s*$', testa)
    cl = re.search(rb'(?im)^content-length:\s*(\d+)\s*$', testa)
    if cod == 206:
        if not cr: raise Rifiuto('206 senza Content-Range')
        if int(cr.group(1)) != da: raise Rifiuto(f'Content-Range da {int(cr.group(1))} invece di {da}')
        t = None if cr.group(3) == b'*' else int(cr.group(3)); fino = int(cr.group(2)) + 1
    elif cod == 200 and da == 0:
        t = int(cl.group(1)) if cl else None; fino = t
    else: raise Rifiuto(f'codice {cod}')
    if totale is not None and t is not None and t != totale: raise Rifiuto(f'dimensione del file {t} invece di {totale}')
    return (t if t is not None else totale), fino

def ferma(pr):
    try: pr.kill()
    except Exception: pass
    try: pr.wait()
    except Exception: pass

def leggi(url, maxb, conta, acc, dim=None, loc=None, tentativi=None, blocco=1 << 22, passo=None, guasti_max=None, registro=None, _taglia=0):
    # Reads the bytes 0..maxb (both included; maxb 0 = the whole file) of https://<url>, or of the local copy loc if it exists,
    # decompresses them and passes the blocks of complete lines to conta(righe, acc). dim (if known) is the file size.
    # registro (an optional list) receives one row for each interruption, refused response, failure and step back.
    # _taglia (only for the tests): the first attempt stops after _taglia bytes.
    # Returns (acc, decompressed bytes, lines, compressed bytes, resumes, error or None).
    tentativi = tentativi or TENTATIVI; passo = passo or PASSO; guasti_max = GUASTI_MAX if guasti_max is None else guasti_max
    fine = [x for x in ((int(maxb) + 1) if maxb else None, int(dim) if dim else None) if x]
    fine = min(fine) if fine else None                         # byte after the last one to read, if known
    locale = bool(loc) and os.path.isfile(loc)
    def foto(s): return dict(cz=s['cz'], dz=s['dz'].copy(), resto=s['resto'], tot=s['tot'], st=copy.copy(s['st']), acc=copy.deepcopy(s['acc']))
    def nota(*x):
        if registro is not None: registro.append(x)
    S = dict(cz=0, dz=zlib.decompressobj(31), resto=b'', tot=0, st=Struttura(), acc=acc)
    punti = [dict(stato=foto(S), visti=set())]                 # return points, in order; 'visti': failures seen when resuming from there
    totale = None; guasti = 0; err = '?'; tent = 0
    for tent in range(tentativi):
        if S['cz'] != punti[-1]['stato']['cz']: punti.append(dict(stato=foto(S), visti=set()))
        da = S['cz']; fino = None
        if locale: pr = Locale(loc, da, maxb); testa = None
        else:
            pr = subprocess.Popen(['curl', '-s', '-f', '-i', '-r', f'{da}-' + (str(maxb) if maxb else ''), '--speed-limit', '50000',
                                   '--speed-time', '60', '--connect-timeout', '30', 'https://' + url], stdout=subprocess.PIPE)
            testa = b''
        try:
            while True:
                ch = pr.stdout.read(blocco)
                if not ch: break
                if testa is not None:                          # first the HTTP headers, then the bytes of the file
                    testa += ch; i = testa.find(FINE_TESTA)
                    if i < 0:
                        if len(testa) > 65536: raise Rifiuto('intestazioni troppo lunghe')
                        continue
                    totale, fino = risposta(testa[:i], da, totale)
                    if dim and totale is not None and totale != int(dim): raise Rifiuto(f'dimensione del file {totale} invece di {dim}')
                    ch = testa[i + 4:]; testa = None
                    if not ch: continue
                if fine is not None and S['cz'] + len(ch) > fine: ch = ch[:fine - S['cz']]    # never beyond the last requested byte
                out = S['dz'].decompress(ch)
                while S['dz'].unused_data and S['dz'].eof:                 # gz file with several members
                    r_ = S['dz'].unused_data; S['dz'] = zlib.decompressobj(31); out += S['dz'].decompress(r_)
                S['cz'] += len(ch)
                buf = S['resto'] + out; cut = buf.rfind(b'\n')
                if cut >= 0:
                    righe = buf[:cut + 1]
                    g = S['st'].controlla(np.frombuffer(righe, np.uint8))
                    if g is not None: raise Guasto(S['st'].nl + g[0], zlib.crc32(righe[g[1]:g[2] + 1]))
                    S['resto'] = buf[cut + 1:]; conta(righe, S['acc']); S['tot'] += cut + 1
                    if S['cz'] - punti[-1]['stato']['cz'] >= passo: punti.append(dict(stato=foto(S), visti=set()))
                else: S['resto'] = buf
                if fine is not None and S['cz'] >= fine: break
                if _taglia and tent == 0 and S['cz'] >= _taglia: break
            if fine is not None and S['cz'] >= fine:
                ferma(pr); return S['acc'], S['tot'], S['st'].nl, S['cz'], tent, None
            rc = pr.wait()
            if rc == 0 and testa is None and not (_taglia and tent == 0) and (fino is None or S['cz'] >= fino):
                return S['acc'], S['tot'], S['st'].nl, S['cz'], tent, None
            err = f'curl {rc}' if rc else 'tratto incompleto'; nota(tent, 'interruzione', err, da, S['cz'])
        except Rifiuto as e:
            ferma(pr); err = 'risposta: ' + str(e)[:80]; nota(tent, 'rifiuto', err, da, S['cz'])
        except Exception as e:                                 # wrong structure, decompression error or other
            ferma(pr); guasti += 1
            err = ('zlib ' if isinstance(e, zlib.error) else '') + str(e)[:80]
            if isinstance(e, zlib.error) and ('incorrect data check' in str(e) or 'incorrect length check' in str(e)):
                nota(tent, 'integrita', err, da, S['cz'])
                return S['acc'], S['tot'], S['st'].nl, S['cz'], tent, err + ' (controllo di integrita del gzip non superato: lettura da rifare)'
            p = punti[-1]
            if isinstance(e, Guasto):
                chiave = (e.riga, e.impronta)
                if chiave in p['visti']:                       # the same failure, identical, when resuming from the same point
                    if len(punti) == 1:
                        nota(tent, 'guasto fisso', err, da, S['cz'])
                        return S['acc'], S['tot'], S['st'].nl, S['cz'], tent, err + ", identico anche rileggendo dall'inizio del file"
                    punti.pop(); nota(tent, 'indietro', err, p['stato']['cz'], punti[-1]['stato']['cz'])
                else: p['visti'].add(chiave)
            nota(tent, 'guasto', err, da, S['cz'], punti[-1]['stato']['cz'])
            if guasti > guasti_max: return S['acc'], S['tot'], S['st'].nl, S['cz'], tent, err
            S = foto(punti[-1]['stato'])                       # copy: the point stays valid for another return
        time.sleep(min(60, 3 + 3 * tent))
    return S['acc'], S['tot'], S['st'].nl, S['cz'], tent, err
