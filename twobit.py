import struct, numpy as np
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
    def get(s,c,a,b):  # 0-based, end excluded
        size,off=s.hdr(c); a=max(a,0); b=min(b,size); s.f.seek(off+a//4); raw=np.frombuffer(s.f.read((b+3)//4-a//4+1),dtype=np.uint8)
        v=np.stack([(raw>>6)&3,(raw>>4)&3,(raw>>2)&3,raw&3],1).ravel()[a%4:a%4+b-a]; return ''.join(np.array(list('TCAG'))[v])
