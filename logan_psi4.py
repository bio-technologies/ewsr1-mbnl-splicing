import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Like logan_psi2.py, for all the 5,652 cassette exons of signature_all_exons.parquet; sequences from a local hg38.2bit.
# Results in logan_all_exons/<run>.json: {'byte':..., 'inc':[...], 'sk':[...]} in the order of the table.
import sys, os, re, json, time, subprocess, pickle, numpy as np, pandas as pd, zstandard
D=RADICE + ''; D4=D+'logan_all_exons/'; K=31; A=16; os.makedirs(D4,exist_ok=True)
sys.path.insert(0,D); COMP=str.maketrans('ACGT','TGCA'); rc=lambda s:s.translate(COMP)[::-1]
def bersagli():
    f=D4+'targets.pkl'
    if os.path.exists(f): return pickle.load(open(f,'rb'))
    from twobit import TwoBit
    tb=TwoBit(DATI + 'genomi/hg38.2bit'); E=pd.read_parquet(D+'signature_all_exons.parquet').reset_index(drop=True); T=[]
    for r in E.itertuples():
        a,b,c,d=int(r.a),int(r.b),int(r.c),int(r.d); up=tb.get(r.chr,a-31,a-1); ca=tb.get(r.chr,b,c-1); dn=tb.get(r.chr,d,d+30); inc=up+ca+dn; sk=up+dn; L=len(ca)
        ki={inc[i:i+K] for i in range(len(inc)-K+1) if (i<30<i+K) or (i<30+L<i+K)}; ks={sk[i:i+K] for i in range(len(sk)-K+1) if i<30<i+K}; com=ki&ks
        T.append({'inc':sorted(x for x in ki-com if 'N' not in x),'sk':sorted(x for x in ks-com if 'N' not in x)})
    pickle.dump(T,open(f,'wb')); return T
TG=bersagli(); KM={}
for n,t in enumerate(TG):
    for j,typ in enumerate(('inc','sk')):
        for k in t[typ]:
            for s in {k,rc(k)}: KM.setdefault(s.encode(),[]).append(2*n+j)
NK=np.array([[max(len(t['inc']),1),max(len(t['sk']),1)] for t in TG],float)
LUT=np.full(256,4,np.uint8)
for i,ch in enumerate(b'ACGT'): LUT[ch]=i
def cod16(b):
    v=0
    for ch in b[:A]: v=(v<<2)|int(LUT[ch])
    return v
TAB=np.zeros(1<<29,np.uint8)
for k in KM: v=cod16(k); TAB[v>>3]|=np.uint8(1<<(v&7))
KA=re.compile(rb'ka:f:([0-9.]+)')
def scandisci(buf,acc):
    a=np.frombuffer(buf,np.uint8); c=LUT[a]; n=len(a)
    if n<K: return
    bad=(c>3).astype(np.int32); cs=np.concatenate(([0],np.cumsum(bad))); m=n-K+1; okw=(cs[K:K+m]-cs[:m])==0
    c32=(c&3).astype(np.uint32); km=np.zeros(n-A+1,np.uint32)
    for j in range(A): km=(km<<np.uint32(2))|c32[j:n-A+1+j]
    km=km[:m]; cand=np.flatnonzero((((TAB[km>>np.uint32(3)]>>(km&np.uint32(7)).astype(np.uint8))&1)>0)&okw)
    if len(cand)==0: return
    hd=np.flatnonzero(a==62); hit={}
    for p in cand:
        t=KM.get(buf[p:p+K])
        if t is None: continue
        h=hd[np.searchsorted(hd,p,'right')-1]; hit.setdefault(int(h),[]).extend(t)
    for h,ts in hit.items():
        mm=KA.search(buf,h,h+200); ka=float(mm.group(1)) if mm else 0.0
        for x in ts: acc[x]+=ka
def quantifica(run,forza=False):
    f=D4+f'{run}.json'
    if os.path.exists(f) and not forza and not _os.environ.get('FMS_FROM_SCRATCH'): return json.load(open(f))
    u = (lambda _p: ('file:///' + _p) if _os.path.exists(_p) else f'https://logan-pub.s3.amazonaws.com/u/{run}/{run}.unitigs.fa.zst')(DATI + f'logan/{run}.unitigs.fa.zst')   # file downloaded as is in dati/logan/, otherwise streamed from Logan
    err = '?'
    for tent in range(6):
        acc=np.zeros(2*len(TG)); tot=0
        pr=subprocess.Popen(['curl','-s','-f','--speed-limit','200000','--speed-time','40','--connect-timeout','30',u],stdout=subprocess.PIPE)
        try:
            rd=zstandard.ZstdDecompressor().stream_reader(pr.stdout); resto=b''
            while True:
                ch=rd.read(1<<24)
                if not ch: break
                buf=resto+ch; cut=buf.rfind(b'\n>')
                if cut<0: resto=buf; continue
                resto=buf[cut+1:]; scandisci(buf[:cut+1],acc); tot+=cut+1
            if resto: scandisci(resto,acc); tot+=len(resto)
            rc_=pr.wait()
            if rc_==0 and tot>0: break
            err=f'curl {rc_}'
        except Exception as e:
            err=str(e)[:80]
            try: pr.kill()
            except Exception: pass
        time.sleep(5+5*tent)
    else: return {'errore':err}
    v=acc.reshape(-1,2)/NK; out={'byte':tot,'inc':[round(x,3) for x in v[:,0]],'sk':[round(x,3) for x in v[:,1]]}
    json.dump(out,open(f+'.tmp','w')); os.replace(f+'.tmp',f); return out
if __name__=='__main__':
    print('eventi',len(TG),'| k-mer bersaglio',len(KM),flush=True)
    from concurrent.futures import ProcessPoolExecutor
    runs=sys.argv[2:] if sys.argv[1]=='corse' else list(pd.read_csv(sys.argv[2]).run)
    t1=time.time()
    with ProcessPoolExecutor(int(sys.argv[1]) if sys.argv[1].isdigit() else 1) as ex:
        for run,r in zip(runs,ex.map(quantifica,runs)):
            print(run, r if 'errore' in r else f"{r['byte']/1e6:.0f} MB, eventi con segnale {sum(1 for a,b in zip(r['inc'],r['sk']) if a+b>0)}, copertura>=10: {sum(1 for a,b in zip(r['inc'],r['sk']) if a+b>=10)}, {time.time()-t1:.0f} s",flush=True)
