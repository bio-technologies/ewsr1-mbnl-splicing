import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Descriptive: MBNL1/MBNL2 in the same DSRCT experiments (ARCHS4 v2.6), next to the already measured T and S.
import sys, json, re, numpy as np, pandas as pd, h5py
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8')
D=RADICE + ''; H5=DATI + 'archs4/human_gene_v2.6.h5'
G=pd.read_csv(D+'dsrct/groups.csv'); A=pd.read_csv(D+'dsrct/alias.tsv',sep='\t',header=None,names=['run','alias','exp'])
A['gsm']=[next((m for m in re.findall(r'GSM\d+',str(a)+' '+str(e))),None) for a,e in zip(A.alias,A.exp)]
G=G.merge(A[['run','gsm']],on='run',how='left'); print('senza GSM:',G.gsm.isna().sum())
GEN=['MBNL1','MBNL2','MKI67','CCNB1','PLK1','CDC20','AURKA','WT1','MYBL2']
with h5py.File(H5,'r') as f:
    gsm=f['meta/samples/geo_accession'][:].astype(str); sym=f['meta/genes/symbol'][:].astype(str)
    pos=pd.Series(np.arange(len(gsm)),index=gsm); G['in']=G.gsm.isin(pos.index); print('in ARCHS4:',G.drop_duplicates('run')['in'].sum(),'su',G.run.nunique())
    tutti=sorted(set(G[G['in']].gsm)); idx=np.sort(pos[tutti].values); m=f['data/expression']
    X=(m[:,idx].T if m.shape[0]==len(sym) else m[idx,:]).astype(np.int64); riga={g:i for i,g in enumerate(gsm[idx])}
E=pd.DataFrame(json.load(open(D+'dsrct/result.json'))['tabella']); out=[]
for (st,tp,cf),g in G.groupby(['studio','tipo','confronto'],sort=False):
    if not g['in'].all(): out.append(dict(studio=st,tipo=tp,confronto=cf,nota='non in ARCHS4')); continue
    a=X[[riga[x] for x in g[g.lato=='perdita'].gsm]].sum(0); b=X[[riga[x] for x in g[g.lato=='controllo'].gsm]].sum(0)
    r=dict(studio=st,tipo=tp,confronto=cf)
    for ge in GEN:
        j=np.where(sym==ge)[0]; j=j[np.argmax(X[:,j].sum(0))]
        r[ge]=np.log2((a[j]/a.sum()*1e6+1)/(b[j]/b.sum()*1e6+1)); 
        if ge in('MBNL1','MBNL2','WT1'): r['cpm_'+ge]=round(b[j]/b.sum()*1e6,1)
    r['div']=np.mean([r[x] for x in GEN[2:7]]); out.append(r)
R=pd.DataFrame(out).merge(E[['studio','tipo','confronto','T','S']],on=['studio','tipo','confronto'])
pd.set_option('display.width',250); print(R.drop(columns=GEN[2:7],errors='ignore').round(2).to_string(index=False)); R.to_csv(D+'dsrct/mbnl.csv',index=False)
v=R.dropna(subset=['MBNL1'])
if len(v)>=5:
    for ge in ['MBNL1','MBNL2','div']: print(ge,'Spearman con S (tutti i confronti, perdita+inversa): %+.2f p %.3f'%spearmanr(v[ge],v.S))
