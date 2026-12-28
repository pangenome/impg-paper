# All pairs of a region scored again with the cosine of SYNG (own code: features = syncmers and neighbour pairs, weight = ln(haplotypes/carriers), masked syncmers left out) on changed counts.
# chk_score.py JOBS [TEST,...]   Counts: exact; fill = low syncmers of the true pair up to the expected reads; other = the same number of reads on other syncmers of the true pair; decoy = the same fill for wrong pairs of the panel (5 at random, and the best scored wrong pair of two other sequences);
# errors = exact + reads that minimap2 places there with differences; absent = exact + reads that it does not place; mask GRAPH = the syncmers on masked nodes of the graph left out, random GRAPH = as many at random.   output: score/TEST/REGION.pkl, then chk_qv.py
from chk_common import *; import zlib,random; from concurrent.futures import ProcessPoolExecutor
GR={'cmrg-hprc':M+'/genotype-human-new/cmrg-hprc/graphs','cmrg-hgsvc':M+'/genotype-human-new/cmrg-new/graphs','sv-hprc':M+'/genotype-human-new/sv-new/graphs','sv-hgsvc':M+'/genotype-human-sv/graphs'}
def node_mask(t,r,g,ws):   # share of the bases of every syncmer that lie on masked nodes, over its copies on the paths of the graph
    d=f'{GR[t]}/{g}/{r}'; f=f'{d}/view/{r}.gfa.gz' if g=='cosigt' else f'{d}/g.gfa'; k=f'{d}/paths/{r}.mask.tsv' if g=='cosigt' else f'{W0}/mask/{t}.{g}/{r}.pkl'
    if not os.path.exists(f) or not os.path.exists(k): return None
    ln={};P={}
    for l in (gzip.open(f,'rt') if g=='cosigt' else open(f)):
        if l[0]=='S': x=l.split('\t',3); ln[x[1]]=len(x[2].strip())
        elif l[0]=='P': x=l.split('\t'); P[x[1]]=[y[:-1] for y in x[2].split(',')]
    if g=='cosigt': nd=[x.replace('node.','') for x in gzip.open(f'{d}/paths/{r}.tsv.gz','rt').readline().rstrip('\n').split('\t')[1:]]; keep={n for n,x in zip(nd,open(k)) if x.strip()=='1'}; assert len(nd)==sum(1 for _ in open(k))
    else: keep=pickle.load(open(k,'rb'))[1]
    tot=collections.Counter();cut=collections.Counter()
    for n,p in P.items():
        try: c,a,b=iv(n)
        except ValueError: continue
        i=walk_of(ws,n)
        if i is None: continue
        L=np.array([ln[x] for x in p]); m=np.repeat(np.array([x not in keep for x in p]),L); cs=np.concatenate([[0],np.cumsum(m)]); y=ws[i][4]; h=(y>=a)&(y+63<=min(b,a+len(m))); u=y[h]-a
        for q,v in zip(np.abs(ws[i][3][h]).tolist(),(cs[u+63]-cs[u]).tolist()): tot[q]+=63; cut[q]+=v
    return {q:cut[q]/tot[q] for q in tot}
class Panel:
    def __init__(s,F,X,ok=None):
        H=len(F); car=collections.Counter(k for f in F for k in f); s.car=car; s.H=H; s.keys=[k for k in car if (ok(k) if ok else not(k in X if isinstance(k,int) else abs(k[0]) in X or abs(k[1]) in X))]; s.ix={k:i for i,k in enumerate(s.keys)}; s.w=np.log(H/np.array([car[k] for k in s.keys])); s.M=np.zeros((H,len(s.keys)))
        for i,f in enumerate(F):
            for k,v in f.items():
                j=s.ix.get(k)
                if j is not None: s.M[i,j]=v
        G=(s.M*s.w)@s.M.T; d=np.diag(G); s.n=np.sqrt(np.maximum(d[:,None]+d[None,:]+2*G,1e-300))
    def score(s,x): d=s.M@(s.w*x); return (d[:,None]+d[None,:])/s.n
    def pick(s,x,names,rule='syng',anchors=None):   # first pair with the order of impg for equal scores. SYNG: higher product, then the sequences in the order of their single score, number of syncmers, name. Graph: scores within 1e-10 by the names of the two paths joined with '$'
        d=s.M@(s.w*x); S=(d[:,None]+d[None,:])/s.n; m=S.max(); I,J=np.nonzero(np.triu(S>=m*(1-(1e-12 if rule=='syng' else 1e-10))))
        a_,b_=(I,J) if rule=='graph' else np.nonzero(np.triu(S>=m*(1-1e-10))); q_=np.random.default_rng(len(a_)).permutation(len(a_))[:200]; s.tie=(len(a_),list(zip(a_[q_].tolist(),b_[q_].tolist())))   # pairs with the best score, at most 200 of them drawn at random
        if rule=='graph': b=min(range(len(I)),key=lambda q:names[I[q]]+'$'+names[J[q]]); return int(I[b]),int(J[b])
        one=np.round(np.diag(S)/max(m,1e-300),12); rk={i:k for k,i in enumerate(sorted(range(s.H),key=lambda i:(-one[i],-anchors[i],names[i][0],names[i][1])))}; b=min(range(len(I)),key=lambda q:(-round((d[I[q]]+d[J[q]])/max(d.max(),1e-300),10),*sorted((rk[I[q]],rk[J[q]])))); return int(I[b]),int(J[b])
def region(a):
    t,r,rows=a; c=r.split('_')[0]; ws=panel_walks(T[t][0],c,{r})[r]; J=CALLS[t]; F=[]; out=[]
    for w in ws:
        q=w[3].tolist(); f=collections.Counter(map(abs,q)); f.update(min((x,y),(-y,-x)) for x,y in zip(q,q[1:])); F.append(f)
    G=None; names={}   # one name of the FASTA per walk
    for l in open(seqfiles(T[t][0])[r]+'.fai') if os.path.exists(seqfiles(T[t][0])[r]+'.fai') else (): 
        n=l.split('\t')[0]; i=walk_of(ws,n)
        if i is not None: names.setdefault(i,n)
    if not names:
        for n in fasta(seqfiles(T[t][0])[r]):
            i=walk_of(ws,n)
            if i is not None: names.setdefault(i,n)
    for s,g in rows:
        j=J[r,s]; N,E,X=counts(t,c,s,{r})[r]; o=dict(t=t,r=r,s=s,g=g,called=j['called'],ref=j['ref'],own=j['own'],first={}); out.append(o)
        if G is None:
            G=Panel(F,X); GX=X; pm={}; pms={}; SZ={}; S0=sorted(k for k in G.car if isinstance(k,int) and k not in X); V={}
            for gr in('impgd','impgw','cosigt'):
                m=node_mask(t,r,gr,ws)
                if m is not None: gone={k for k in S0 if m.get(k,0)>=.5}; rn=set(random.Random(zlib.crc32(r.encode())).sample(S0,len(gone))); V['mask '+gr]=Panel(F,X|gone); V['random '+gr]=Panel(F,X|rn); SZ[gr]=(len(S0),len(gone)); pm[gr]=gone; pms[gr]=m
        qi=[walk_of(ws,n) for n in j['ref']]; ci=[walk_of(ws,n) for n in j['called']]
        if None in qi or None in ci: o['status']='no candidate'; continue
        x0=np.array([N.get(k,0) if isinstance(k,int) else math.floor(E.get(k,0)+.5) for k in G.keys],float); ix=G.ix; K=collections.Counter(map(abs,np.concatenate([ws[i][3] for i in qi]).tolist())); C=collections.Counter(map(abs,np.concatenate([ws[i][3] for i in ci]).tolist())); use=[k for k in K if k in ix]; o['status']='ok'
        if not use: o['status']='no syncmer'; continue
        e=float(np.median([N.get(k,0)/K[k] for k in use]))
        def edges(h):   # expected reads of the neighbour pairs, in units of e
            f=collections.defaultdict(float)
            for i in h:
                w=ws[i][3].tolist(); y=ws[i][4].tolist()
                for u in range(len(w)-1): f[min((w[u],w[u+1]),(-w[u+1],-w[u]))]+=max(0,88-(y[u+1]-y[u]))/88
            return f
        def fill(h,frac=None):   # low syncmers of the pair h up to the expected reads (or up to frac[syncmer] reads), with their neighbour pairs
            k_=collections.Counter(map(abs,np.concatenate([ws[i][3] for i in h]).tolist())); x=x0.copy(); lo={q for q in k_ if q in ix and N.get(q,0)<.5*e*k_[q]}; n=0.; sh={}
            for q in lo: v=e*k_[q] if frac is None else min(e*k_[q],max(frac.get(q,N.get(q,0)),N.get(q,0))); sh[q]=v/(e*k_[q]); n+=v-N.get(q,0); x[ix[q]]=max(x[ix[q]],v)
            for q,v in edges(h).items():
                if q in ix and (abs(q[0]) in lo or abs(q[1]) in lo): x[ix[q]]=max(x[ix[q]],min(sh.get(abs(q[0]),1),sh.get(abs(q[1]),1))*e*v)
            return x,n,len(lo)
        wn=[(w[0],w[1]) for w in ws]; an=[len(w[3]) for w in ws]
        o['tie']={}
        def top(P,x,h=None): S=P.score(x); return P.pick(x,wn,'syng',an),(None if h is None else bool(S[h[0],h[1]]>=S.max()*(1-1e-10)))
        S=G.score(x0); o['called_first']=top(G,x0,ci)[1]; o['ref_first']=top(G,x0,qi)[1]; o['first']['exact']=top(G,x0)[0]; o['same_call']=sorted(o['first']['exact'])==sorted(ci); o['rank']=int((S[np.triu_indices(len(ws))]>S[qi[0],qi[1]]*(1+1e-10)).sum()); o['e']=e
        lo=[k for k in use if N.get(k,0)<.5*e*K[k]]; o['decl']=(len(lo),sum(K[k]>C[k] for k in lo)); 
        o['msize']=SZ; ls_=set(lo)
        for gr,z in pm.items(): d_=[k for k in lo if K[k]>C[k]]; h_=[k for k in use if K[k]>C[k] and k not in ls_]; o.setdefault('masked',{})[gr]=(len(d_),sum(k in z for k in d_),sum(pms[gr].get(k,0) for k in d_),len(h_),sum(k in z for k in h_),sum(pms[gr].get(k,0) for k in h_),sum(N.get(k,0) for k in (*d_,*h_) if k not in z),e*sum(K[k] for k in (*d_,*h_) if k not in z))
        top(G,x0); o['tie']['exact']=G.tie; x,n,m=fill(qi); o['first']['fill'],o['fill_ref']=top(G,x,qi); o['tie']['fill']=G.tie; o['fill_n']=(n,m)
        rg=np.random.default_rng(zlib.crc32(f'{r}{s}'.encode())); hi=[k for k in use if k not in set(lo)]
        if hi and lo:   # the same reads on other syncmers of the true pair
            x=x0.copy(); f=collections.defaultdict(float)
            for k,u in zip(lo,rg.choice(len(hi),len(lo),replace=len(hi)<len(lo)).tolist()): q=hi[u]; d=e*K[k]-N.get(k,0); x[ix[q]]+=d; f[q]+=d/(e*K[q])
            for q,v in edges(qi).items():
                if q in ix and(abs(q[0]) in f or abs(q[1]) in f): x[ix[q]]+=max(f.get(abs(q[0]),0),f.get(abs(q[1]),0))*e*v
            o['first']['other'],_=top(G,x)
        D_=[]; U=[i for i in names if i not in qi and i not in ci]   # wrong pairs of the panel, filled up with the same rule
        for u in range(5): h=rg.choice(U,2).tolist(); x,n,m=fill(h); D_.append((tuple(h),top(G,x,h)[1],n,m))
        S2=S.copy(); bad=np.ones(S.shape,bool); bad[qi,:]=bad[:,qi]=False; bad[ci,:]=bad[:,ci]=False; S2[~bad]=-1; h=list(map(int,np.unravel_index(S2.argmax(),S.shape))); x,n,m=fill(h); D_.append((tuple(h),top(G,x,h)[1],n,m)); o['decoy']=D_
        A=ALN.get((t,s,r))
        if A is not None and A.get('PU'):   # reads placed there with differences, reads not placed there (clipped ends count as placed)
            k,U_=A['low'][0],A['low'][6]; E_=e*k; pl=np.minimum(E_,U_/A['PU']*e); nn=A['low'][1]; pl=np.maximum(pl,nn); o['first']['errors']=top(G,fill(qi,dict(zip(A['ids'].tolist(),pl.tolist())))[0])[0]; o['first']['absent']=top(G,fill(qi,dict(zip(A['ids'].tolist(),(nn+E_-pl).tolist())))[0])[0]
        B=(G.M>0)*1.; # a score where a missing read does not count against a pair: reads on the features that at least one of the two sequences has
        for nme,w in(('explained',G.w),('explained, no weight',np.ones(len(G.w)))): v=w*x0; a=B@v; Z=a[:,None]+a[None,:]-(B*v)@B.T; o['first'][nme]=tuple(int(q) for q in np.unravel_index(Z.argmax(),Z.shape))
        for nme in('explained',): v=G.w*x0; a=B@v; Z=a[:,None]+a[None,:]-(B*v)@B.T; a_,b_=np.nonzero(np.triu(Z>=Z.max()*(1-1e-10))); q_=np.random.default_rng(len(a_)).permutation(len(a_))[:200]; o['tie'][nme]=(len(a_),list(zip(a_[q_].tolist(),b_[q_].tolist())))
        for w,P in V.items():
            if P.keys: o['first'][w]=top(P,np.array([N.get(k,0) if isinstance(k,int) else math.floor(E.get(k,0)+.5) for k in P.keys],float))[0]; o['tie'][w]=P.tie
            else: o['first'][w]=None
        o['tie']={w:(n,[(names.get(i),names.get(j_)) for i,j_ in v]) for w,(n,v) in o['tie'].items()}
        o['first']={w:None if h is None else tuple(names.get(i) for i in h) for w,h in o['first'].items()}; o['decoy']=[(tuple(names.get(i) for i in h),*z) for h,*z in D_]
    os.makedirs(f'{O}/score/{t}',exist_ok=True); return t,r,out
if __name__=='__main__':
    ts=sys.argv[2].split(',') if len(sys.argv)>2 else P4; CALLS={t:calls(t) for t in ts}; A=[]; ALN={}; only=set(sys.argv[3].split(',')) if len(sys.argv)>3 else None
    for t in ts:
        for f in glob.glob(f'{O}/align/{t}/*.pkl'):
            s=f.split('/')[-1].split('.')[0]
            for r,o in pickle.load(open(f,'rb')).items():
                if o['status']=='ok' and 'PU' in o: ALN[t,s,r]=dict(PU=o['PU'],low=o['low'],ids=o['ids'])
        J=collections.defaultdict(list)
        for f in os.listdir(f'{O}/base/{t}'):
            s=f[:-4]
            for (t2,r),v in pickle.load(open(f'{O}/scan/{s}.pkl','rb')).items():
                if t2==t: J[r].append((s,'reads missing' if v['bad'] and v['cls'] else 'other cause' if v['bad'] else 'right'))
        rg=np.random.default_rng(23)
        for r,v in sorted(J.items()):
            if only and r not in only: continue
            w=[x for x in v if x[1]!='right']; g=[x for x in v if x[1]=='right']; m=sum(x[1]=='reads missing' for x in w); w+=[g[i] for i in rg.permutation(len(g))[:m]]; A+=[(t,r,w[i:i+15]) for i in range(0,len(w),15)]
    A.sort(key=lambda a:-(int(a[1].split('_')[2])-int(a[1].split('_')[1]))*len(a[2])); R=collections.defaultdict(list); say('parts',len(A),'sample-regions',sum(len(a[2]) for a in A),'with alignments',len(ALN))
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,r,o in x.map(region,A): R[t]+=o
    for t,o in R.items():
        pickle.dump(o,open(f'{O}/score/{t}{".test" if only else ""}.pkl','wb')); ok=[y for y in o if y['status']=='ok']; say(t,len(o),dict(collections.Counter((y['g'],y['status']) for y in o)),'called pair first again',sum(y['called_first'] for y in ok),'same pair with the order of SYNG for equal scores',sum(y['same_call'] for y in ok),'of',len(ok))
