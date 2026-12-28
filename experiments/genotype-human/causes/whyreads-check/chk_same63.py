# Do other people with the same 63 bases lose the reads too? Every low and deciding syncmer of the class that the true pairs of at least 5 other people of the same test hold: counted/expected of the person and of the others. chk_same63.py JOBS
from chk_common import *; from concurrent.futures import ProcessPoolExecutor
def load(a):
    t,s=a; o={}
    for r,x in pickle.load(open(f'{O}/base/{t}/{s}.pkl','rb')).items():
        if x['status']=='ok': o[r]=(x['ids'],x['k'],x['N'],x['e'],x['P'] if x['P'] is not None else x['k'],bool(x['bad'] and x['missing']),x['bad'],x['own'])
    return t,s,o
if __name__=='__main__':
    for t in P4:
        R=collections.defaultdict(dict)
        with ProcessPoolExecutor(int(sys.argv[1])) as x:
            for _,s,o in x.map(load,[(t,f[:-4]) for f in os.listdir(f'{O}/base/{t}')]):
                for r,v in o.items(): R[r][s]=v
        A=np.zeros(8); C=np.zeros(8); nr=collections.Counter(); sh=[]
        for r,P in R.items():
            if not any(v[5] for v in P.values()): continue
            al=np.unique(np.concatenate([v[0] for v in P.values()])); S=sorted(P); X=np.full((len(S),len(al)),np.nan)
            for i,s in enumerate(S): v=P[s]; X[i,np.searchsorted(al,v[0])]=v[2]/(v[1]*v[3])
            n=(X==X).sum(0); tot=np.nansum(X,0)
            for i,s in enumerate(S):
                ids,k,N,e,Pc,cl,bad,own=P[s]
                if not cl: continue
                j=np.searchsorted(al,ids); xp=X[i,j]; m=n[j]-1; xo=(tot[j]-xp)/np.maximum(m,1); E=e*k; dec=Pc<k
                for z,B in((dec&(xp<.5),A),(dec&(xp>=.5),C)):
                    g=z&(m>=5); B+=np.array([z.sum(),g.sum(),(E*xp)[g].sum(),(E*xo)[g].sum(),E[g].sum(),(E*np.clip(1-xo,0,1-np.minimum(xp,1)))[g].sum(),(E*(1-xp))[g].sum(),(xo[g]<.5).sum()])
        print(f'{t}: low and deciding syncmers {int(A[0])}, with at least 5 other people {int(A[1])} | counted/expected the person {A[2]/A[4]:.3f}, the others {A[3]/A[4]:.3f} | the others are under half too at {100*A[7]/A[1]:.1f}% of them | of the reads that the person misses the others miss {100*A[5]/A[6]:.1f}% || control, other deciding syncmers {int(C[1])}: the person {C[2]/C[4]:.3f}, the others {C[3]/C[4]:.3f}, under half {100*C[7]/C[1]:.1f}%',flush=True)
