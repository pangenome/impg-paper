# Known answer for whyreads_place.py and shares(): reads drawn from the two true sequences of real regions (15x each, 150 bases, pairs, 0.3% errors), with stretches of 150 bases that both haplotypes share where we remove 90% of the reads, give 90% of the reads as not recruited,
# add 6% scattered substitutions, add 3% insertions and deletions, put an error into both assemblies (5 bases, all reads agree on another base) or into one of the two assemblies (the reads agree with the other one).
# Regions: first those where the call of the person is wrong because reads miss, then others of the same class. whyreads_known.py PANEL PERSON REGIONS
from whyreads_common import *; import tempfile,shutil
src=open('whyreads_place.py').read(); exec(src[src.index('import subprocess'):src.index('def person(a):')])
p,s,nreg=sys.argv[1],sys.argv[2],int(sys.argv[3]); rng=np.random.default_rng(7); J=sets(p); cr={r for (r,q),v in J.items() if v[4].startswith('missing')}; rs=sorted((r for (r,q) in J if q==s and r in cr),key=lambda r:(not J[r,s][4].startswith('missing'),r))[:nreg]; A=np.frombuffer(b'ACGT',np.uint8); KN=('not recruited','no reads','subs','indel','agree','one assembly'); RES=collections.defaultdict(lambda:np.zeros(len(CAUSE)+1)); cnt=collections.Counter(); LN=150
for r,v,st_,d in load(p,s,[(r,J[r,s]) for r in rs]):
    S=[np.frombuffer(x.encode(),np.uint8).copy() for x in d['S']]; o1=len(S[0]); hp=(d['win']>=o1).astype(int); n0=np.bincount(d['wid'][hp==0],minlength=len(d['v'])); n1=np.bincount(d['wid'][hp==1],minlength=len(d['v'])); on=np.flatnonzero((n0==1)&(n1==1)); pa={}; pb={}
    for w0,i,h in zip(d['win'].tolist(),d['wid'].tolist(),hp.tolist()): (pb if h else pa)[i]=w0-(o1 if h else 0)
    sites=[(pa[i],pb[i]) for i in on if pa[i]+LN<=len(S[0]) and pb[i]+LN<=len(S[1]) and np.array_equal(S[0][pa[i]:pa[i]+LN],S[1][pb[i]:pb[i]+LN]) and min(pa[i],pb[i])>400 and pa[i]+600<len(S[0]) and pb[i]+600<len(S[1])]; sites.sort(); z={}; last=-10**9
    for k in KN:
        c=[x for x in sites if x[0]>last+800]
        if not c: break
        z[k]=c[min(len(c)-1,int(rng.integers(0,max(1,len(c)//8))))]; last=z[k][0]
    if len(z)<len(KN): continue
    G=[x.copy() for x in S]; at=lambda k,h,x:(x>=z[k][h])&(x<z[k][h]+LN)   # G: sequences of the cells (source of the reads), S: assemblies
    for k,hs in(('agree',(0,1)),('one assembly',(int(rng.integers(0,2)),))):
        for h in hs:
            for q in range(z[k][h]+15,z[k][h]+LN,30): S[h][q]=A[(np.searchsorted(A,S[h][q])+1)%4]
    reads=[]; extra=[]; qual={}; n=0
    for h,g in enumerate(G):
        for _ in range(int(len(g)*15/300)):
            a=int(rng.integers(-300,len(g))); ins=int(rng.normal(450,60)); n+=1
            for m,(b,rv) in enumerate(((a,False),(a+ins-150,True))):
                if b<0 or b+150>len(g): continue
                pos=np.arange(b,b+150)
                if at('no reads',h,pos).any() and rng.random()<.9: continue
                y=g[b:b+150].copy(); e=rng.random(150)<np.where(at('subs',h,pos),.06,.003); y[e]=A[(np.searchsorted(A,y[e])+rng.integers(1,4,e.sum()))%4]; o=[]
                for t_,c in zip(at('indel',h,pos).tolist(),y.tolist()):
                    if t_ and rng.random()<.03:
                        if rng.random()<.5: continue
                        o.append(int(rng.choice(A)))
                    o.append(c)
                y=bytes(o).decode(); y=rcs(y) if rv else y
                if at('not recruited',h,pos).any() and rng.random()<.9: extra.append((f'r{n}/{m+1}',y)); continue
                reads.append((f'r{n}/{m+1}',y)); qual[f'r{n}/{m+1}']=('?'*len(y),y)
    J_=''.join(x.tobytes().decode() for x in S); can={}; wid=[]; sq=[]
    for w0 in d['win'].tolist():
        q=J_[w0:w0+63]; q=min(q,rcs(q)); i=can.setdefault(q,len(can)); sq.append(q) if i==len(sq) else None; wid.append(i)
    wid=np.array(wid); kk=np.bincount(wid); N=np.zeros(len(sq),int); tb={}
    for i,y in enumerate(sq): tb[y]=i; tb[rcs(y)]=i
    for _,y in reads:
        for i in range(len(y)-62):
            m=tb.get(y[i:i+63])
            if m is not None: N[m]+=1
    e=np.median(N/kk); low=N/kk<.5*e; tmp=tempfile.mkdtemp(dir=W+'/tmp'); T_,_,_,_,km,info=place([x.tobytes().decode() for x in S],reads,qual,d['win'],wid,np.arange(len(sq)),low,tmp,extra=extra); shutil.rmtree(tmp); T_.update(low=low,k=kk,N=N,own=kk); T=np.stack([np.asarray(T_[c],np.float32) for c in WC])
    lw,M,X,*_=shares(T,e,km['pairs'],lost=T[I['lost']]); first={}
    for w0,i in zip(d['win'].tolist(),wid.tolist()): first.setdefault(i,(w0,0) if w0<o1 else (w0-o1,1))
    for i,m,x in zip(lw,M,X.T):
        q,h=first[i]; k=next((k for k in KN if q+63>z[k][h] and q<z[k][h]+LN),'outside of the stretches'); RES[k][:-1]+=x; RES[k][-1]+=m; cnt[k]+=1
    cnt['syncmers']+=len(sq); cnt['sample-regions']+=1
log(p,s,dict(cnt)); print('stretch\tlow_syncmers\tmissing_reads\t'+'\t'.join(CAUSE))
for k in(*KN,'outside of the stretches'): x=RES[k]; print(k,cnt[k],f'{x[-1]:.0f}',*[f'{y/max(x[-1],1e-9):.3f}' for y in x[:-1]],sep='\t')
