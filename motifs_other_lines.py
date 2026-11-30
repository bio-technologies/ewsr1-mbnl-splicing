import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test MOT2 (rule in the work log, 20/11/2026): MBNL signature outside A673, all exons from Logan.
import sys,json,itertools,numpy as np,pandas as pd
from scipy import stats
D=RADICE + ''; src=open(D+'motifs_archive.py',encoding='utf-8').read().split("def prova(")[0]; exec(src)
G=pd.read_csv(D+'ewing_groups.csv'); G=G[~G.confronto.str.startswith('A673')]
Q={r:json.load(open(D+f'logan_all_exons/{r}.json')) for r in set(G.run)}; print('campioni',len(Q),'| con errore',[r for r in Q if 'errore' in Q[r]])
def somma(rs): return sum(np.array(Q[r]['inc']) for r in rs), sum(np.array(Q[r]['sk']) for r in rs)
Dl=[]; nomi=[]
for (st,cf),g in G.groupby(['studio','confronto'],sort=False):
    (it,kt),(ic,kc)=somma(g.run[g.lato=='perdita']),somma(g.run[g.lato=='controllo']); ok=(it+kt>=10)&(ic+kc>=10); d=np.full(len(T),np.nan); d[ok]=it[ok]/(it[ok]+kt[ok])-ic[ok]/(ic[ok]+kc[ok]); Dl.append(d); nomi.append(f'{st} {cf[:18]}')
Dl=np.array(Dl); print('confronti',len(Dl),'| esoni valutabili per confronto',np.isfinite(Dl).sum(1).tolist())
# validity of the measurement: the 32 exons of the panel, old ΔPSI (logan/) versus new
P=pd.read_csv(D+'signature_panel.csv'); key={(r.chr,int(r.a),int(r.b),int(r.c),int(r.d)):i for i,r in enumerate(T.itertuples())}
pi=[key.get((r.chr,int(r.a),int(r.b),int(r.c),int(r.d))) for r in P.itertuples()]; print('esoni del pannello ritrovati nella tabella:',sum(x is not None for x in pi))
xs=[];ys=[]
for n,((st,cf),g) in enumerate(G.groupby(['studio','confronto'],sort=False)):
    def old(rs):
        I=np.zeros(len(P));S=np.zeros(len(P))
        for r in rs:
            q=json.load(open(D+f'logan/{r}.json'))
            for j in range(len(P)): I[j]+=q[str(j)][0]; S[j]+=q[str(j)][1]
        return I,S
    (it,kt),(ic,kc)=old(g.run[g.lato=='perdita']),old(g.run[g.lato=='controllo'])
    for j,i in enumerate(pi):
        if i is not None and it[j]+kt[j]>=10 and ic[j]+kc[j]>=10 and np.isfinite(Dl[n,i]): xs.append(it[j]/(it[j]+kt[j])-ic[j]/(ic[j]+kc[j])); ys.append(Dl[n,i])
rv=np.corrcoef(xs,ys)[0,1]; print(f'validita della misura: {len(xs)} coppie, Pearson {rv:.3f} ->','VALIDA' if rv>=.9 else 'NON VALIDA')
n=np.isfinite(Dl).sum(0); me=np.nanmean(np.where(n>=3,Dl,np.nan),0); con=np.where(n>0,(np.sign(Dl)==np.sign(me)).sum(0)/np.maximum(n,1),0)
su=(n>=3)&(me>=.08)&(con>=.75); giu=(n>=3)&(me<=-.08)&(con>=.75); fe=(n>=3)&(np.abs(me)<.02); k=T.dKD.values; ok2=T[['dKD_293T','dKD_HeLa']].notna().all(axis=1).values; risp=ok2&(np.abs(k)>=.05)
def t(m,rg,f=fe):
    v=M[rg][:,Y].sum(1); p=stats.mannwhitneyu(v[m],v[f],alternative='greater')[1] if m.sum()>=5 else np.nan
    z=np.array([stats.mannwhitneyu(M[rg][m,j],M[rg][f,j],alternative='greater')[1] for j in range(256)]) if m.sum()>=5 else np.ones(256); o=np.argsort(z)
    return v[m].mean(),v[f].mean(),p,min(int(np.where(o==j)[0][0])+1 for j in Y),' '.join(K[j] for j in o[:8])
print(f'esoni: su {su.sum()}, giu {giu.sum()}, fermi {fe.sum()}'); esito=[]
for nome,m,rg in (('giu, a monte',giu,'monte'),('su, a valle',su,'valle'),('(non attesa) giu, a valle',giu,'valle'),('(non attesa) su, a monte',su,'monte')):
    a,b,p,rk,top=t(m,rg); print(f'  {nome}: n {m.sum()} | YGCY {a:.2f} contro {b:.2f}, p {p:.4f}, migliore parola al posto {rk} | prime: {top}')
    if not nome.startswith('('): esito.append(m.sum()>=20 and p<.005 and rk<=13); a2,b2,p2,_,_=t(m&~risp,rg); print(f'      senza gli esoni che rispondono a MBNL spento (n {(m&~risp).sum()}): {a2:.2f} contro {b2:.2f}, p {p2:.4f}')
print('PROVA MOT2:', 'SOSTENUTA fuori da A673' if any(esito) else 'NON SOSTENUTA')
mm=np.isfinite(me)&ok2; print('tutti gli esoni: Spearman tra ΔPSI media e impronta di MBNL (dKD): %.3f (n %d; atteso negativo)'%(stats.spearmanr(me[mm],k[mm])[0],mm.sum()))
for i,nm in enumerate(nomi):
    d=Dl[i]; a=np.isfinite(d)&(d<=-.1); b=np.isfinite(d)&(d>=.1); f=np.isfinite(d)&(np.abs(d)<.02); r1=t(a,'monte',f); r2=t(b,'valle',f); m2=np.isfinite(d)&ok2
    print(f'  {nm}: giu/monte n {a.sum()} {r1[0]:.2f} vs {r1[1]:.2f} p {r1[2]:.3f} | su/valle n {b.sum()} {r2[0]:.2f} vs {r2[1]:.2f} p {r2[2]:.3f} | Spearman con dKD {stats.spearmanr(d[m2],k[m2])[0]:+.3f}')
pd.DataFrame({'media':me,'n':n,'conc':con}).to_csv(D+'motifs_other_lines_exons.csv')
