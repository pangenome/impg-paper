# very long panel sequences (over 2 x the median): how often the first pair holds one of them (and the person does not have it), with the rarity weights of impg and without weights (as COSIGT), same nodes and reads
import csv,collections,pickle,glob,gzip,math,statistics as st,sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor
src=open('maskall.py').read(); exec(src.split("if __name__=='__main__':")[0]); exec(open('where.py').read().split("t=sys.argv[1]")[0])
def job(a):
    p,al,r,rows=a; V,keep,wt=pickle.load(open(f'{W}/{p}.{al}/{r}.pkl','rb')); K=list(V); ix={k:i for i,k in enumerate(K)}; by=collections.defaultdict(list)
    for k in K:
        try: c,x,y=split(k); by[c].append((k,x,y))
        except ValueError: pass
    ln={l.split('\t')[1]:len(l.split('\t')[2].strip()) for l in open(f'{G[p]}/{al}/{r}/g.gfa') if l[0]=='S'}; size=[sum(ln[n]*c for n,c in V[k].items() if isinstance(n,str)) for k in K]; med=st.median(size); big={i for i,s in enumerate(size) if s>2*med}
    if not big: return []
    F=sorted(k for k in keep if isinstance(k,str)); M=np.array([[V[k][n] for n in F] for k in K],float); H=len(K); w=np.log(H/(M>0).sum(0)); out=[]
    for s,tr in rows:
        q={ix.get(find(V,x,by)) for x in tr}; pk=glob.glob(f'{P[p,al]}/{r}/{s}.pack.tsv*')
        if not pk or None in q or q&big: continue
        cov={l.split('\t')[0]:float(l.split('\t')[2])/ln[l.split('\t')[0]] for l in (gzip.open(pk[0],'rt') if pk[0].endswith('.gz') else open(pk[0])) if l[0]!='#'}; x=np.array([cov.get(n,0) for n in F]); o=[]
        for u in(w,np.ones(len(F))):
            g=(M*u)@M.T; n=np.sqrt(np.maximum(np.diag(g)[:,None]+np.diag(g)[None,:]+2*g,1e-300)); d=M@(u*x); c=(d[:,None]+d[None,:])/n; t=np.argwhere(c>=c.max()*(1-1e-10)); o.append(all(i in big or j in big for i,j in t))
        out.append((p,al,r,*o))
    return out
if __name__=='__main__':
    gene={}; J=collections.defaultdict(dict)
    for p in('cmrg-hgsvc','cmrg-hprc'):
        for g in T[p]:
            for f in glob.glob(g):
                for r in csv.DictReader(open(f),delimiter='\t'):
                    if nm(r['method']) in('FastGA','wfmash') and r['true_1'] not in('','NA') and r['true_2'] not in('','NA'): gene[r['region']]=r['gene']; J[p,r['region']][r['sample']]=(r['true_1'],r['true_2'])
    C=collections.defaultdict(lambda:[0,0,0])
    with ProcessPoolExecutor(24) as x:
        for v in x.map(job,[(p,al,r,list(d.items())) for (p,r),d in J.items() for al in('impgd','impgw')]):
            for p,al,r,a,b in v: c=C[p,al,r]; c[0]+=1; c[1]+=a; c[2]+=b
    T2=collections.defaultdict(lambda:[0,0,0])
    for (p,al,r),c in sorted(C.items()):
        for i in range(3): T2[p,al][i]+=c[i]
        if c[1] or c[2]: print(p,al,gene[r],'people without a very long sequence',c[0],'| very long one in the first pair, with rarity weights',c[1],'without weights',c[2])
    print({k:tuple(v) for k,v in T2.items()})
