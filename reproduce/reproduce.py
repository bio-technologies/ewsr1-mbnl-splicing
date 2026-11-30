# RIPETI: every number in the paper from a deterministic program.
# usage:  python reproduce/reproduce.py            runs all blocks and compares each number with the one written in the paper
#       python reproduce/reproduce.py c01        one block only
#       python reproduce/reproduce.py c01 --from-scratch   also redoes the measurements from the sequences downloaded in dati/ (ignores the saved measurements)
# Each block (reproduce/cNN_*.py) has: COMANDI (the programs that redo the calculation from saved or public data), DATI (the public codes
# it starts from) and numeri() that returns {nome: (recomputed value, value written in the paper, decimal places in the paper)}.
import sys, os, glob, json, subprocess, importlib.util, datetime
sys.stdout.reconfigure(encoding='utf-8'); QUI = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(QUI); PY = sys.executable
DATI = os.environ.get('FMS_DATI', BASE + '/dati/')      # the folder of the downloaded files, as in the programs (the variable must end with a slash)
def carica(f):
    sp = importlib.util.spec_from_file_location(os.path.basename(f)[:-3], f); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
def lancia(c, amb):
    # The output of a command ("> file") goes first to a temporary file, which replaces the old file only if the command succeeds:
    # a command that fails (for example because a file that must be obtained by hand is missing) leaves the stored result untouched.
    esce = None
    if ' > ' in c: c, esce = [x.strip() for x in c.split(' > ', 1)]; os.makedirs(os.path.dirname(os.path.join(BASE, esce)), exist_ok=True)
    cmd = c.replace('python ', f'"{PY}" -I -X utf8 -W ignore ', 1) if c.startswith('python ') else (c.replace('Rscript ', '"' + os.environ.get('FMS_RSCRIPT', 'Rscript') + '" ', 1) if c.startswith('Rscript ') else c)
    r = subprocess.run(cmd + (f' > {esce}.tmp' if esce else ''), shell=True, cwd=BASE, capture_output=True, text=True, env=amb, encoding='utf-8', errors='replace')
    if esce:
        tmp = os.path.join(BASE, esce + '.tmp')
        if r.returncode == 0: os.replace(tmp, os.path.join(BASE, esce))
        elif os.path.exists(tmp): os.remove(tmp)
    return r
def prepara(nome, amb, fatte, falliti):
    # preparations (reproduce/prepare.py): intermediate tables made from the downloaded files; each one runs only if its output is missing
    f = os.path.join(QUI, 'prepare.py')
    if not os.path.isfile(f): return
    P = {v['nome']: v for v in carica(f).PREPARA}
    def fai(v):
        if v['nome'] in fatte: return
        fatte.add(v['nome'])
        for p in v['prima']: fai(P[p])
        if all(os.path.exists(DATI + u[5:] if u.startswith('dati/') else os.path.join(BASE, u)) for u in v['esce']): return
        for c in v['comandi']:
            r = lancia(c, amb); print(f'   {"ok " if r.returncode == 0 else "ERROR"} preparation {v["nome"]}: {c}', flush=True)
            if r.returncode: print(r.stderr[-800:]); falliti.append(c); break
    for v in P.values():
        if nome[:3] in v['blocchi']: fai(v)
def main():
    filtro = [a for a in sys.argv[1:] if not a.startswith('-')]; amb = dict(os.environ, **({'FMS_FROM_SCRATCH': '1'} if '--from-scratch' in sys.argv else {})); blocchi = sorted(glob.glob(os.path.join(QUI, 'c[0-9][0-9]_*.py'))); rap = []; manca = []; falliti = []; tot = ok = 0; fatte = set(); misure_fatte = set()
    for f in blocchi:
        nome = os.path.basename(f)[:-3]
        if filtro and not any(nome.startswith(x) for x in filtro): continue
        m = carica(f); print(f'\n== {nome}: {m.TITOLO}', flush=True)
        if '--no-compute' not in sys.argv:
            prepara(nome, amb, fatte, falliti)
            lista = [(c, 1) for c in (list(getattr(m, 'MISURE', [])) if '--from-scratch' in sys.argv else [])] + [(c, 0) for c in m.COMANDI]
            for c, misura in lista:      # MEASUREMENTS: reads from raw files, only with --from-scratch
                if misura and c in misure_fatte: print(f'   already done in this run: {c}', flush=True); continue      # a measurement read by several blocks is made only once
                if misura: misure_fatte.add(c)
                r = lancia(c, amb)
                print(f'   {"ok " if r.returncode == 0 else "ERROR"} {c}', flush=True)
                if r.returncode: print(r.stderr[-800:]); rap.append((nome, c, 'ERROR', '', '')); falliti.append(c)
        try: numeri = m.numeri()
        except FileNotFoundError as e:      # an intermediate file or a non-distributed dataset is missing: it is regenerated with the commands of the block (see SOURCES.md)
            print(f'   NOT VERIFIABLE: missing {str(getattr(e, "filename", None) or e).replace(chr(92), "/").replace(BASE.replace(chr(92), "/") + "/", "")}'); rap.append((nome, 'missing file', 'NOT VERIFIABLE', getattr(e, 'filename', ''), '')); manca.append(nome); continue
        except Exception as e:              # a stored result cannot be read as expected: this block is not checked, the other blocks go on
            print(f'   NOT VERIFIABLE: error in the check ({type(e).__name__}: {str(e)[:200]})'); rap.append((nome, 'error in the check', 'NOT VERIFIABLE', f'{type(e).__name__}: {e}', '')); manca.append(nome); continue
        for k, (v, p, d) in numeri.items():
            tot += 1; uguale = abs(round(float(v), d) - float(p)) < 0.5 * 10 ** -d + 1e-12 if d is not None else v == p; ok += uguale
            fv = f'{v:.6g}' if d is not None else str(v)      # d None: exact comparison (text, true/false, integer)
            rap.append((nome, k, 'equal' if uguale else 'DIFFERENT', v, p)); print(f'   {"=" if uguale else "DIFFERENT"}  {k}: recomputed {fv} | in the manuscript {p}' if not uguale or '-v' in sys.argv else '', end='' if uguale and '-v' not in sys.argv else '\n')
    print(f'\nNUMBERS CHECKED: {ok} equal out of {tot}')
    if falliti: print(f'COMMANDS FAILED: {len(falliti)} (the output file of each one is still the stored one)')
    if manca: print('BLOCKS NOT VERIFIABLE: ' + ' '.join(manca))
    with open(os.path.join(QUI, 'report.tsv'), 'w', encoding='utf-8') as o:
        o.write('block\tnumber\toutcome\trecomputed\tin_manuscript\n'); [o.write('\t'.join(str(x) for x in r) + '\n') for r in rap]
    return 0 if ok == tot and not manca and not falliti else 1
if __name__ == '__main__': sys.exit(main())
