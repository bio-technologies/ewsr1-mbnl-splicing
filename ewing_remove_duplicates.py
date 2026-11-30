import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Candidate 2 (EWS-FLI1): removes the ASP14 experiment of SRP300739 (same six samples as SRP185614, deposited twice)
# and recomputes z per study and median S. Regenerates ew_result_dedup.json from ew_result.json (written by ewing_silencing_confirm.py).
import sys, json, numpy as np, pandas as pd
from scipy import stats
D = RADICE + ''; A = pd.DataFrame(json.load(open(D + 'ew_result.json'))['tabella'])
v = A[~((A.studio == 'SRP300739') & A.confronto.str.startswith('A673 (ASP14)'))].copy(); v['z'] = stats.norm.ppf(v.p_neg.clip(1e-12, 1 - 1e-12))
zs = v.groupby('studio').z.mean(); out = {'confronti': len(v), 'studi': int(v.studio.nunique()), 'z_studi': float(zs.sum() / np.sqrt(len(zs))), 'S_mediano': float(v.S.median()), 'tabella': v.to_dict('records')}
f = D + (sys.argv[1] if len(sys.argv) > 1 else 'ew_result_dedup.json'); json.dump(out, open(f, 'w'), indent=1, default=float)
print('confronti', out['confronti'], '| studi', out['studi'], '| negativi', int((v['T'] < 0).sum()), '| z per studio %.2f' % out['z_studi'], '| S mediano %.2f' % out['S_mediano'])
