import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test N2: Ewing genetics. Open Targets (public API): do MBNL1 and MBNL2 have genetic evidence for Ewing sarcoma?
# The service responses are saved in screens/n2_opentargets.json, with the Open Targets data version: when re-run they are read
# from there (same result even when Open Targets releases a new version). With FMS_FROM_SCRATCH=1 the service is queried again.
import json, urllib.request
U = 'https://api.platform.opentargets.org/api/v4/graphql'
J = RADICE + 'screens/n2_opentargets.json'
DA_ZERO = _os.environ.get('FMS_FROM_SCRATCH') == '1' or not _os.path.exists(J)
cache = {} if DA_ZERO else json.load(open(J, encoding='utf-8'))
def q(query, var=None):
    k = json.dumps([' '.join(query.split()), var or {}], sort_keys=True)
    if k not in cache:
        if not DA_ZERO: raise SystemExit('risposta non salvata in ' + J + ': rieseguire con FMS_FROM_SCRATCH=1')
        r = urllib.request.Request(U, data=json.dumps({'query': query, 'variables': var or {}}).encode(), headers={'Content-Type': 'application/json'})
        cache[k] = json.loads(urllib.request.urlopen(r, timeout=60).read())
    return cache[k]
out = open(RADICE + 'screens/opentargets_genetics.log', 'w', encoding='utf-8')
def P(*a):
    print(*a); print(*a, file=out)
v = q('query{meta{name apiVersion{x y z} dataVersion{year month iteration}}}')
P('versione dei dati di Open Targets:', v.get('data') or v.get('errors'))
s = q('query($t:String!){search(queryString:$t,entityNames:["disease"]){hits{id name}}}', {'t': 'Ewing sarcoma'})
hits = s['data']['search']['hits'][:8]
P('malattie trovate:', [(h['id'], h['name']) for h in hits])
G = {'MBNL1': 'ENSG00000152601', 'MBNL2': 'ENSG00000139793', 'MBNL3': 'ENSG00000076770', 'EGR2': 'ENSG00000122877', 'NKX2-2': 'ENSG00000125820'}
for h in hits:
    if 'wing' not in h['name']: continue
    d = q('''query($d:String!){disease(efoId:$d){name associatedTargets(page:{index:0,size:3000}){count rows{target{approvedSymbol id} score datatypeScores{id score}}}}}''', {'d': h['id']})
    dd = d['data']['disease']
    if not dd: continue
    rows = dd['associatedTargets']['rows']
    P('\n', h['id'], dd['name'], '| bersagli associati', dd['associatedTargets']['count'], '(letti', len(rows), ')')
    gen = [r for r in rows if any(x['id'] in ('genetic_association', 'genetic_literature') and x['score'] > 0 for x in r['datatypeScores'])]
    P('  con evidenza genetica ereditaria:', len(gen), '|', ', '.join(r['target']['approvedSymbol'] for r in gen[:40]))
    for g, e in G.items():
        r = [x for x in rows if x['target']['id'] == e]
        if r: P('  ', g, 'score', round(r[0]['score'], 3), {x['id']: round(x['score'], 3) for x in r[0]['datatypeScores']})
        else: P('  ', g, 'non associato')
out.close()
if DA_ZERO: json.dump(cache, open(J, 'w', encoding='utf-8')); print('salvate le risposte in', J)
