import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Exact check of the stored measurements made from read files (3 December 2026). A measurement is a .json file with the fields 'letture'
# (number of reads counted) and 'byte_compressi' (bytes of the file that were read). Three checks:
#  1. reading of a whole file (the compressed FASTQ file of ENA, or the SRA copy of NCBI read with fastq-dump): the reads
#     must be the number of reads of the run declared by ENA (read_count) or, for the runs that ENA does not have, by NCBI (spots);
#  2. same run, same file, same bytes read in two or more measurements: the reads must be the same;
#  3. reading of the first part of a file: the reads must be in proportion to the bytes read; below 95% the measurement is out of
#     line. This check cannot see a loss of a few per cent.
# A measurement without the file number in its name (e.g. SRR37176217.json) is the reading of the first file of the run.
# Usage: python check_read_measurements.py [folder]   (without arguments, the folder of the programs). It asks ENA and NCBI for the numbers.
# It exits with 1 if a check finds a difference.
import os, re, sys, json, time, glob, subprocess, collections, urllib.parse
BASE = (sys.argv[1].replace(chr(92), '/').rstrip('/') + '/') if len(sys.argv) > 1 else RADICE
FUORI = ('.git/', 'dati/')

def scarica(url, testa=False, tentativi=6):
    for t in range(tentativi):
        r = subprocess.run(['curl', '-s', '-f', '--max-time', '120'] + (['-I'] if testa else []) + [url], capture_output=True, text=True)
        if r.returncode == 0 and r.stdout: return r.stdout
        time.sleep(10)
    return None

M = []
for f in sorted(glob.glob(BASE + '**/*.json', recursive=True)):
    rel = f.replace(chr(92), '/')[len(BASE):]
    if rel.startswith(FUORI): continue
    try: d = json.load(open(f))
    except Exception: continue
    if not isinstance(d, dict) or 'letture' not in d or not d.get('byte_compressi'): continue
    r = re.search(r'([SED]RR\d+)', os.path.basename(f))
    if not r: continue
    m = re.search(r'_(\d)\.json$', f)
    M.append(dict(f=rel, run=r.group(1), mate=int(m.group(1)) if m else 1, letture=d['letture'], cz=d['byte_compressi'],
                  rip=d.get('riprese')))
runs = sorted({x['run'] for x in M})
print('misure', len(M), '| corse', len(runs), flush=True)
# numbers of ENA (in groups of 40 runs)
ena = {}
for i in range(0, len(runs), 40):
    q = ' OR '.join(f'run_accession="{r}"' for r in runs[i:i + 40])
    t = scarica('https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&fields=run_accession,read_count,fastq_bytes,fastq_ftp'
                '&format=tsv&limit=0&query=' + urllib.parse.quote(q))
    if t is None: raise SystemExit('ENA non risponde')
    for riga in t.strip().split('\n')[1:]:
        p = riga.split('\t')
        if len(p) >= 4 and p[1]:
            ena[p[0]] = dict(rc=int(p[1]), fb=[int(z) for z in p[2].split(';') if z], nomi=[os.path.basename(z) for z in p[3].split(';') if z])
# numbers of NCBI for the runs that ENA does not have (rows without a header: run, release date, load date, spots, ...)
ncbi = {}
for r in [r for r in runs if r not in ena]:
    t = scarica(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={r}&rettype=runinfo&retmode=csv')
    if t is None: raise SystemExit('NCBI non risponde')
    ncbi[r] = next(int(z.split(',')[3]) for z in t.strip().split('\n') if z.split(',')[0] == r)
print('corse con i numeri di ENA', len(ena), '| di NCBI', len(ncbi), '| senza numeri', len(runs) - len(ena) - len(ncbi), flush=True)
SRA = {}
def dim_sra(r):
    # size of the SRA copy of the run at NCBI (None if there is none)
    if r not in SRA:
        h = scarica(f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{r}/{r}', testa=True, tentativi=2)
        m = re.search(r'(?im)^content-length:\s*(\d+)', h or '')
        SRA[r] = int(m.group(1)) if m else None
    return SRA[r]

def file_ena(x):
    e = ena.get(x['run'])
    if not e: return None
    if len(e['fb']) == 1: return e['fb'][0]
    j = next((k for k, n in enumerate(e['nomi']) if n.endswith(f"_{x['mate']}.fastq.gz")), None)
    return e['fb'][j] if j is not None else None

problemi = 0
# 1. whole files
n_ena = n_sra = 0
for x in M:
    fb = file_ena(x)
    if fb is not None and x['cz'] == fb: n_ena += 1
    elif x['cz'] == dim_sra(x['run']): n_sra += 1
    else: continue
    x['ok'] = 1; atteso = ena[x['run']]['rc'] if x['run'] in ena else ncbi[x['run']]
    if x['letture'] != atteso:
        problemi += 1
        print(f"  1. file intero, letture diverse: {x['f']} letture {x['letture']} invece di {atteso} (riprese {x['rip']})", flush=True)
print(f'1. letture di file interi: {n_ena} di file di ENA, {n_sra} di copie SRA di NCBI', flush=True)
# 2. same bytes read more than once
g = collections.defaultdict(list)
for x in M: g[(x['run'], x['mate'], x['cz'])].append(x)
gruppi = [v for v in g.values() if len(v) > 1]
for v in gruppi:
    for y in v: y['ok'] = 1
    if len({y['letture'] for y in v}) > 1:
        problemi += 1
        print('  2. stessi byte, letture diverse: ' + ' | '.join(f"{y['f']} {y['letture']} (riprese {y['rip']})" for y in v), flush=True)
print(f'2. gruppi di misure degli stessi byte: {len(gruppi)}', flush=True)
# 3. readings of the first part of a file of ENA
n_par = 0
for x in M:
    fb = file_ena(x)
    if fb is None or x['cz'] >= fb or x['cz'] == SRA.get(x['run']): continue
    n_par += 1; x['ok'] = 1; q = x['letture'] / (ena[x['run']]['rc'] * x['cz'] / fb)
    if q < 0.95:
        problemi += 1
        print(f"  3. fuori linea: {x['f']} letture {x['letture']}, {q:.3f} di quelle attese per i byte letti (riprese {x['rip']})", flush=True)
print(f'3. letture della prima parte di un file: {n_par}', flush=True)
altre = [x for x in M if not x.get('ok')]
print('misure senza nessuno dei tre controlli:', len(altre), flush=True)
for x in altre[:10]: print('   ', x['f'], x['letture'], x['cz'], flush=True)
print('differenze trovate:', problemi, flush=True)
sys.exit(1 if problemi else 0)
