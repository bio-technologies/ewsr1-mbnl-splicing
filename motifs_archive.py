import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test MOT (rule in the work log, 20/11/2026): 4-letter words around the exons that shift.
import sys, struct, itertools, numpy as np, pandas as pd
from scipy import stats
sys.argv=[sys.argv[0],'x']; sys.stdout.reconfigure(encoding='utf-8'); D=RADICE + ''
class TwoBit:
    def __init__(s,p):
        s.f=open(p,'rb'); sig,ver,n,_=struct.unpack('<IIII',s.f.read(16)); s.ix={}
        for _ in range(n):
            l=s.f.read(1)[0]; nm=s.f.read(l).decode(); s.ix[nm]=struct.unpack('<I',s.f.read(4))[0]
        s.h={}
    def hdr(s,c):
        if c not in s.h:
            f=s.f; f.seek(s.ix[c]); size=struct.unpack('<I',f.read(4))[0]; nb=struct.unpack('<I',f.read(4))[0]; f.seek(8*nb,1); mb=struct.unpack('<I',f.read(4))[0]; f.seek(8*mb,1); f.read(4); s.h[c]=(size,f.tell())
        return s.h[c]
    def get(s,c,a,b):  # 0-based, half-open
        size,off=s.hdr(c); a=max(a,0); b=min(b,size); s.f.seek(off+a//4); raw=np.frombuffer(s.f.read((b+3)//4-a//4+1),dtype=np.uint8)
        v=np.stack([(raw>>6)&3,(raw>>4)&3,(raw>>2)&3,raw&3],1).ravel()[a%4:a%4+b-a]; return ''.join(np.array(list('TCAG'))[v])
tb=TwoBit(DATI + 'genomi/hg38.2bit'); comp=str.maketrans('ACGT','TGCA'); rc=lambda x:x.translate(comp)[::-1]
T=pd.read_parquet(D+'signature_all_exons.parquet').reset_index(drop=True)
assert tb.get('chr1',int(T.a[0])-1,int(T.a[0])+1) in ('GT','CT','GC','AC'), tb.get('chr1',int(T.a[0])-1,int(T.a[0])+1)
K=[''.join(p) for p in itertools.product('ACGT',repeat=4)]; ki={k:i for i,k in enumerate(K)}; Y=[ki[k] for k in ('TGCT','TGCC','CGCT','CGCC')]
def conta(sq):
    v=np.zeros(256); 
    for i in range(len(sq)-3):
        j=ki.get(sq[i:i+4]); 
        if j is not None: v[j]+=1
    return v*100/max(len(sq)-3,1)
REG=['monte','esone','valle']; M={r:np.zeros((len(T),256)) for r in REG}
for n,r in enumerate(T.itertuples()):
    a,b,c,d=int(r.a),int(r.b),int(r.c),int(r.d)   # introns a..b and c..d (1-based, inclusive); exon b+1..c-1
    left=tb.get(r.chr,b-220,b-20); ex=tb.get(r.chr,b,c-1); right=tb.get(r.chr,c-1+6,c-1+206)
    if r.strand=='-': left,ex,right=rc(right),rc(ex),rc(left); 
    if r.strand=='-': left=rc(tb.get(r.chr,c-1+20,c-1+220)); right=rc(tb.get(r.chr,b-206,b-6))
    M['monte'][n]=conta(left); M['esone'][n]=conta(ex); M['valle'][n]=conta(right)
# site check: AG before the exon, GT after
ag=np.mean([ (tb.get(r.chr,int(r.b)-2,int(r.b)) if r.strand=='+' else rc(tb.get(r.chr,int(r.c)-1,int(r.c)+1)))=='AG' for r in T.head(500).itertuples()]); print('esoni',len(T),'| AG al sito a monte nei primi 500: %.0f%%'%(100*ag))
def prova(su,giu,fermi,nome):
    out={}; print(f'\n== {nome}: su/attivati {int(su.sum())}, giu/repressi {int(giu.sum())}, fermi {int(fermi.sum())}')
    for vs,m in (('attivati',su),('repressi',giu)):
        for rg in REG:
            X=M[rg]; z=np.array([stats.mannwhitneyu(X[m,j],X[fermi,j],alternative='greater')[1] for j in range(256)]); yv=X[:,Y].sum(1)
            py=stats.mannwhitneyu(yv[m],yv[fermi],alternative='greater')[1]; ordn=np.argsort(z); rk=min(int(np.where(ordn==j)[0][0])+1 for j in Y)
            out[(vs,rg)]=(py,rk,yv[m].mean(),yv[fermi].mean()); print(f'  {vs:9s} {rg:6s}: YGCY {yv[m].mean():.2f} contro {yv[fermi].mean():.2f} per 100 basi, p {py:.4f}, migliore parola YGCY al posto {rk} su 256 | prime 8: '+' '.join(K[j] for j in ordn[:8]))
    return out
ok2=T[['dKD_293T','dKD_HeLa']].notna().all(axis=1).values; k=T.dKD.values
V=prova(ok2&(k<=-.08),ok2&(k>=.08),ok2&(np.abs(k)<.02),'VALIDITA (MBNL1+2 spenti)')
att=[('attivati','valle'),('repressi','monte'),('repressi','esone')]; val=[c for c in att if V[c][0]<.01]; print('coppie attese valide:',val)
# Ewing: ΔPSI in the 10 experiments (functions of test F)
import importlib.util,io,contextlib
src=open(D+'splicing_factor_imprints.py',encoding='utf-8').read().split("F = {'MBNL1+2 (riferimento)'")[0]; g={'__name__':'pf','__file__':D+'splicing_factor_imprints.py'}; sys.argv=['splicing_factor_imprints.py','valuta']; exec(compile(src,'pf','exec'),g)
Dl=np.array([g['delta'](c) for c in g['EW']]); n=np.isfinite(Dl).sum(0); me=np.nanmean(np.where(n>=4,Dl,np.nan),0); con=np.where(n>0,(np.sign(Dl)==np.sign(me)).sum(0)/np.maximum(n,1),0)
su=(n>=4)&(me>=.08)&(con>=.75); giu=(n>=4)&(me<=-.08)&(con>=.75); fe=(n>=4)&(np.abs(me)<.02)
E=prova(su,giu,fe,'EWING (gene di fusione spento)')
if not val: print('\nPROVA MOT: metodo NON VALIDO')
else:
    okk=[c for c in val if E[c][0]<.01/len(val) and E[c][1]<=13]; print('\nPROVA MOT:', 'SOSTENUTA in '+str(okk) if okk else 'NON SOSTENUTA', '| nelle coppie valide:',{c:(round(E[c][0],4),E[c][1]) for c in val})
pd.DataFrame({'media':me,'n':n,'conc':con}).to_csv(D+'motifs_archive_exons.csv')
