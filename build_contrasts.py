import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Builds automatically the comparisons inside each study from the metadata (no splicing data).
import pandas as pd, numpy as np, re, sys, collections, itertools, json
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''
NUIS = re.compile(r'(^|[^a-z])(id|accession|identifier|barcode|replicate|replicates|rep|batch|lane|run|patient|donor|individual|subject|isolate|alias|biomaterial[ _]provider|provider|date|age|sex|gender|race|ethnicity|bmi|weight|height|rin|pmi|library|platform|instrument|submitter|broker[ _]name|ena[- ]|insdc|biosamplemodel|collection|geo_loc_name|lat_lon|description|title|sample[ _]name|number|plate|well|flowcell|index|sequenc)([^a-z]|$)')
TISS = re.compile(r'(tissue|organ|cell[ _]?type|cell[ _]?line|cellline|^line$|^cell$|cells$|strain|species|organism|origin|region|compartment|site|location|histolog|tumou?r[ _]?(type|site|stage|grade)|stage|subtype|lineage|population|fraction|development|dev[ _]stage|passage|clone)')
CTRL = re.compile(r'(^|[^a-z0-9])(control|controls|ctrl|ctl|con|vehicle|veh|dmso|untreated|untransfected|uninfected|uninduced|unstimulated|mock|scramble|scrambled|scr|non[- ]?targeting|nontargeting|nt|sicontrol|sictrl|sictl|shcontrol|shctrl|shctl|shluc|shgfp|siluc|sigfp|sinc|shnc|nc|negative|wild[- ]?type|wildtype|wt|empty|ev|vector|gfp|luciferase|luc|lacz|parental|normal|healthy|none|naive|baseline|pbs|etoh|ethanol|water|h2o|saline|placebo|sham|no treatment|non[- ]?treated|not treated|0 ?h|0 ?hr|0 ?hrs|0 ?hours?|0 ?min|day ?0|d0|t0)([^a-z0-9]|$)')
REP = re.compile(r'([\s_\-\.,;:#\(\[]*(biological|technical|bio|tech)?[\s_\-\.]*(replicates?|repeat|rep|r|n|exp|expt|run|batch|sample|donor|patient)?[\s_\-\.#]*\d+[\s\)\]]*)$', re.I)
def parse(s):
    d = {}
    for kv in str(s).split('|'):
        if ';;' in kv:
            k, v = kv.split(';;', 1); d[k.strip().lower()] = v.strip()
    return d
def costruisci(M):
    out = []; stat = collections.Counter()
    for st, g in M.groupby('study', sort=False):
        n = len(g)
        if n < 2: continue
        A = [parse(x) for x in g.sample_attributes.fillna('')]
        keys = collections.Counter(k for a in A for k in a)
        kept = []
        for k, c in keys.items():
            if c < 0.8 * n: continue
            vals = [a.get(k, '') for a in A]; u = len(set(vals))
            if u < 2: continue
            if NUIS.search(k) and k != 'source_name': continue
            if u > max(2, 0.67 * n) and n > 4: continue
            kept.append(k)
        modo = 'attr'
        if kept:
            cond = [tuple(a.get(k, '') for k in kept) for a in A]
        else:
            modo = 'titolo'; kept = ['titolo']
            cond = [(REP.sub('', REP.sub('', str(t))).strip().lower(),) for t in g.sample_title.fillna('')]
        grp = collections.defaultdict(list)
        for r, c in zip(g.rail_id.values, cond): grp[c].append(r)
        if len(grp) < 2 or len(grp) > 0.9 * n and n > 6: stat['senza_gruppi'] += 1; continue
        cs = list(grp); pairs = []
        for a, b in itertools.combinations(cs, 2):
            diff = [kept[i] for i in range(len(kept)) if a[i] != b[i]]
            ca = bool(CTRL.search(' ' + ' '.join(a[i] for i in range(len(kept)) if a[i] != b[i]).lower() + ' ')); cb = bool(CTRL.search(' ' + ' '.join(b[i] for i in range(len(kept)) if a[i] != b[i]).lower() + ' '))
            if len(diff) > 3 and not (ca ^ cb): continue
            tis = any(TISS.search(k) for k in diff)
            if ca and not cb: a2, b2, o = b, a, 1
            elif cb and not ca: a2, b2, o = a, b, 1
            else: a2, b2, o = a, b, 0
            pairs.append((len(diff), -min(len(grp[a]), len(grp[b])), st, modo, '|'.join(diff), tis, o, ' / '.join(x for i, x in enumerate(a2) if a[i] != b[i])[:200], ' / '.join(x for i, x in enumerate(b2) if a[i] != b[i])[:200], grp[a2], grp[b2]))
        pairs.sort(key=lambda p: (p[0], p[1])); pairs = pairs[:400]
        if pairs: stat['studi_con_confronti'] += 1; stat['modo_' + modo] += 1
        out += [p[2:] for p in pairs]
    C = pd.DataFrame(out, columns=['study', 'modo', 'chiavi', 'tessuto', 'orientato', 'trattato', 'controllo', 'ids_t', 'ids_c'])
    return C, stat
if __name__ == '__main__':
    M = pd.read_parquet(D + 'meta.parquet')
    C, stat = costruisci(M); C['nt'] = C.ids_t.map(len); C['nc'] = C.ids_c.map(len)
    C.to_pickle(D + 'contrasts.pkl')
    print(dict(stat)); print('confronti', len(C), '| studi', C.study.nunique(), '| orientati (un lato e controllo)', int(C.orientato.sum()), '| tra tessuti', int(C.tessuto.sum()))
    print('per modo:', C.modo.value_counts().to_dict()); print('chiavi piu frequenti:', C.chiavi.value_counts().head(25).to_dict())
    for s in ['SRP019989', 'SRP068014', 'SRP145589', 'SRP215318', 'SRP187054', 'SRP126485']:
        print('\n', s); print(C[C.study == s][['chiavi', 'tessuto', 'orientato', 'trattato', 'controllo', 'nt', 'nc']].head(6).to_string())
