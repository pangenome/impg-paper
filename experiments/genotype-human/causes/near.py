# reads on what tells a haplotype of the person apart from the most similar other haplotype of the panel, for every sample-region and whatever pair the program called
import numpy as np
def matrix(F,nd):   # haplotypes x nodes (or syncmers), copies
    ix={k:i for i,k in enumerate(nd)}; M=np.zeros((len(F),len(nd)),np.int32)
    for i,f in enumerate(F):
        for k,v in f.items():
            if k in ix: M[i,ix[k]]=v
    return M
def near(M,x,a,b):   # x reads per node, a and b rows of the two true haplotypes -> reads seen and expected on the extra copies, number of such nodes, depth of one copy
    T=M[a]+M[b]; dn=float(np.median(x[T>0]/T[T>0])) if (T>0).any() else 0.; seen=exp=0.; n=0
    for h,o in {(a,b),(b,a)}:
        d=(M[h]>M).sum(1); d[d==0]=2**31-1; j=int(d.argmin())
        if d[j]==2**31-1: continue
        e=M[h]>M[j]; seen+=float((x[e]-(M[j]+M[o])[e]*dn).sum()); exp+=float((M[h]-M[j])[e].sum()*dn); n+=int(e.sum())
    return seen,exp,n,dn
if __name__=='__main__':   # known answer: reads drawn at 15 x per copy give 1, no reads on the own nodes of the haplotype give 0
    g=np.random.default_rng(1); M=np.array([[1]*50+[1]*20+[0]*20,[1]*50+[0]*20+[1]*20,[1]*50+[0]*40]); x=g.poisson(15*(M[0]+M[2])).astype(float); s=near(M,x,0,2); print('all reads there',s,round(s[0]/s[1],2)); x[50:70]=0; s=near(M,x,0,2); print('own nodes without reads',s,round(s[0]/s[1],2))
