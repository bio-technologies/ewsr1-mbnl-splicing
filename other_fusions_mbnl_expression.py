import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Descriptive: MBNL1/MBNL2 in the same experiments of candidate 4 (ARCHS4 v2.6).
import sys, re, numpy as np, pandas as pd, h5py
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8')
D=RADICE + ''; H5=DATI + 'archs4/human_gene_v2.6.h5'
G=pd.read_csv(D+'other_fusions/groups.csv'); G['gsm']=[(re.findall(r'GSM\d+',str(a)) or [None])[0] for a in G.alias]
GEN=['MBNL1','MBNL2','MKI67','CCNB1','PLK1','CDC20','AURKA']
with h5py.File(H5,'r') as f:
    gsm=f['meta/samples/geo_accession'][:].astype(str); sym=f['meta/genes/symbol'][:].astype(str)
    pos=pd.Series(np.arange(len(gsm)),index=gsm); G['in']=G.gsm.isin(pos.index)
    tutti=sorted(set(G[G['in']].gsm)); idx=np.sort(pos[tutti].values); m=f['data/expression']
    X=(m[:,idx].T if m.shape[0]==len(sym) else m[idx,:]).astype(np.int64); riga={g:i for i,g in enumerate(gsm[idx])}
E=pd.read_csv(D+'other_fusions/result.csv'); out=[]
for (tu,st,tp,cf),g in G.groupby(['tumore','studio','tipo','confronto'],sort=False):
    r=dict(tumore=tu,studio=st,tipo=tp,confronto=cf)
    if g['in'].all():
        a=X[[riga[x] for x in g[g.lato=='perdita'].gsm]].sum(0); b=X[[riga[x] for x in g[g.lato=='controllo'].gsm]].sum(0)
        for ge in GEN:
            j=np.where(sym==ge)[0]; j=j[np.argmax(X[:,j].sum(0))]; r[ge]=np.log2((a[j]/a.sum()*1e6+1)/(b[j]/b.sum()*1e6+1))
        r['div']=np.mean([r[x] for x in GEN[2:]])
    out.append(r)
R=pd.DataFrame(out).merge(E[['studio','confronto','T','S']],on=['studio','confronto'])
pd.set_option('display.width',220); print(R[['tumore','studio','tipo','confronto','MBNL1','MBNL2','div','T','S']].round(2).to_string(index=False)); R.to_csv(D+'other_fusions/mbnl.csv',index=False)
v=R.dropna(subset=['MBNL1','S']); print('confronti con tutto:',len(v))
for ge in ['MBNL1','MBNL2','div']: print(ge,'Spearman con S: %+.2f p %.3f'%spearmanr(v[ge],v.S))
