import numpy as np, struct, mmap
class SPK:
    def __init__(s, path):
        f=open(path,'rb'); s.m=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
        rec=s.m[:1024]; s.e='<' if rec[88:96]==b'LTL-IEEE' else '>'
        nd,ni=struct.unpack(s.e+'ii',rec[8:16]); fward=struct.unpack(s.e+'i',rec[76:80])[0]
        s.segs={}; r=fward
        ss=nd+(ni+1)//2
        while r:
            b=s.m[(r-1)*1024:r*1024]; nxt,prev,n=struct.unpack(s.e+'ddd',b[:24])
            for k in range(int(n)):
                off=24+k*ss*8; dd=struct.unpack(s.e+'%dd'%nd,b[off:off+nd*8]); ii=struct.unpack(s.e+'%di'%ni,b[off+nd*8:off+nd*8+ni*4])
                tgt,ctr,frm,typ,a0,a1=ii; s.segs.setdefault(tgt,[]).append((dd[0],dd[1],ctr,typ,a0,a1))
            r=int(nxt)
    def arr(s,a0,a1): return np.frombuffer(s.m,dtype=s.e+'f8',count=a1-a0+1,offset=(a0-1)*8)
    def seg_state(s,seg,et):
        _,_,ctr,typ,a0,a1=seg; tail=s.arr(a1-3,a1); init,intl,rsize,n=tail; rsize=int(rsize)
        i=min(int((et-init)//intl),int(n)-1); rec=s.arr(a0+i*rsize,a0+(i+1)*rsize-1)
        mid,rad=rec[0],rec[1]; x=(et-mid)/rad; ncoef=(rsize-2)//(3 if typ==2 else 6)
        T=np.zeros(ncoef); T[0]=1; 
        if ncoef>1: T[1]=x
        for k in range(2,ncoef): T[k]=2*x*T[k-1]-T[k-2]
        c=rec[2:2+3*ncoef].reshape(3,ncoef); return c@T, ctr
    def pos(s,tgt,et):
        for seg in s.segs[tgt]:
            if seg[0]<=et<=seg[1]: return s.seg_state(seg,et)
        raise KeyError(tgt)
