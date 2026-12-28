# Do the graphs see the places where SYNG misses the reads? We put the 63 bases of the low and deciding syncmers of the true pair (whyreads_place.py) on the nodes of the graph, for every sample-region of the class "reads missing", and split these bases by what the node can do in the comparison of the true pair with the pair that SYNG called:
# the mask leaves the node out (low complexity by panplexity, or a mean number of copies per sequence that is an outlier of the region, told apart with the tables of COSIGT), weight 0 (every sequence of the panel has the node, the weight of impg is the logarithm of sequences / sequences with the node, COSIGT has no weights), as many copies in both pairs, more copies in the called pair, more copies in the true pair with half or more of the expected reads, and with under half (stored counts of the benchmark, not on disk for COSIGT).
# Control: the other deciding syncmers of the same people, which get their reads. First line: how many of the low and deciding syncmers have weight 0 in SYNG itself. whyreads_blind.py TEST JOBS [impgd|impgw|cosigt]   output: blind.TEST.GRAPH.pkl, table on the screen
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor
src=open(W+'/whyreads_decide.py').read(); i=src.index('PW={'); exec(src[i:src.index('\n',i)])
CT=('left out by the mask','weight 0','as many copies in both pairs','more copies in the called pair','more in the true pair, half or more of the expected reads','more in the true pair, under half','more in the true pair, reads not stored','left out by the mask only for its number of copies')
ONLY={}
def load_graph(t,r,al):   # nodes of every path, kept nodes, length of the nodes, nodes in their order on the path
    ln={}; P={}; d=f'{GD[t]}/graphs/{al}/{r}'
    for l in (gzip.open(f'{d}/view/{r}.gfa.gz','rt') if al=='cosigt' else open(d+'/g.gfa')):
        f=l.rstrip('\n').split('\t')
        if l[0]=='S': ln[f[1]]=len(f[2])
        elif l[0]=='P': P[f[1]]=[x[:-1] for x in f[2].split(',')]
    if al=='cosigt': nd=[x[5:] for x in gzip.open(f'{d}/paths/{r}.tsv.gz','rt').readline().rstrip('\n').split('\t')[1:]]; keep={n for n,x in zip(nd,open(f'{d}/paths/{r}.mask.tsv')) if int(x)==1}; ONLY[r]={x['node'] for x in csv.DictReader(open(f'{d}/paths/{r}_node_masks.tsv'),delimiter='\t') if x['panplexity_mask']=='1' and x['final_mask']=='0'}
    else: keep=pickle.load(open(f'{W0}/mask/{t}.{al}/{r}.pkl','rb'))[1]
    Q={}
    for n in P:
        try: Q[n]=split(n)
        except ValueError: pass
    return ln,P,Q,keep
def one(a):
    t,r,al,rows=a; ln,P,Q,keep=load_graph(t,r,al); H=len(Q); F={n:collections.Counter(P[n]) for n in Q}; car=collections.Counter(x for c in F.values() for x in c); z=np.load(f'{W}/walk/{t}/{r}.npz',allow_pickle=True); nm=[(x[0],int(x[1]),int(x[2])) for x in z['names']]; off=z['off']; o=[]
    cs=collections.Counter(x for i in range(len(nm)) for x in set(np.abs(z['ids'][off[i]:off[i+1]]).tolist())); pn=list(Q)
    def ov(m,n): c0,a0,b0=split(n); y=[(min(b0,e)-max(a0,b),i) for i,(m0,b,e) in enumerate(m) if m0==c0]; return max(y)[1] if y and max(y)[0]>0 else None
    for s,(pr,tr,own,bad,cls),low,dec,mis in rows:
        q=[ov([Q[n] for n in pn],n) for n in(*pr,*tr)]
        if None in q: o.append((r,s,None)); continue
        kc,kt=(F[pn[q[0]]]+F[pn[q[1]]],F[pn[q[2]]]+F[pn[q[3]]]); C=None
        if al!='cosigt':
            pk=glob.glob(f'{dict(impgd=PK,impgw=PW)[al][t]}/{r}/{s}.pack.tsv*')
            if not pk: o.append((r,s,None)); continue
            C={}
            for l in (gzip.open(pk[0],'rt') if pk[0].endswith('.gz') else open(pk[0])):
                if l[0]!='#': f=l.split('\t'); C[f[0]]=float(f[2])/ln[f[0]]
            y=np.array([(C.get(n,0)/v,ln[n]*v) for n,v in kt.items() if n in keep and ln[n]>=30]).reshape(-1,2)
            if not len(y): o.append((r,s,None)); continue
            i=np.argsort(y[:,0]); e=y[i,0][np.searchsorted(np.cumsum(y[i,1]),y[:,1].sum()/2)]
        g=lambda n: (7 if n in ONLY.get(r,()) else 0) if n not in keep else 1 if al!='cosigt' and car[n]==H else 2 if kt[n]==kc[n] else 3 if kt[n]<kc[n] else 6 if C is None else 4 if C.get(n,0)>=.5*e*kt[n] else 5
        B=np.zeros((2,len(CT))); out=0
        for i,x in zip(q[2:],tr):
            n=pn[i]; j=ov(nm,x); c0,a0,b0=split(x); a1,b1=Q[n][1:]; w=np.abs(z['ids'][off[j]:off[j+1]]); y=z['pos'][off[j]:off[j+1]]; h=(y>=max(a0,a1))&(y+63<=min(b0,b1)); out+=int((~h).sum()); K=np.repeat(np.array([g(m) for m in P[n]],np.int8),[ln[m] for m in P[n]])
            for u,S in enumerate((low,dec)):
                p=y[h&np.isin(w,S)]-a1
                if len(p): B[u]+=np.bincount(K[(p[:,None]+np.arange(63)).ravel()],minlength=len(CT))/63
        o.append((r,s,(B,len(low),sum(cs[x]==len(nm) for x in low.tolist()),float(mis.sum()),float(mis[[cs[x]==len(nm) for x in low.tolist()]].sum()) if len(low) else 0.)))
    return o
def place(p):   # low and deciding syncmers, the other deciding ones, missing reads of the low ones
    o={}
    for r,v in pickle.load(open(p,'rb')).items():
        if v[0]!='ok' or not v[2].startswith('missing'): continue
        T=v[4]; k=T[I['k']]; low=T[0]>0; d=(v[6]<k)&(v[6].min()>=0); o[r,os.path.basename(p)[:-4]]=(v[5][d&low],v[5][d&~low],(v[3]*k-T[I['N']])[d&low])
    return o
if __name__=='__main__':
    t=sys.argv[1]; al=sys.argv[3] if len(sys.argv)>3 else 'impgd'; J=sets(t); Y={}; R=[]; B=collections.defaultdict(list); nme={'impgd':'FastGA','impgw':'wfmash','cosigt':'COSIGT'}[al]
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for o in x.map(place,sorted(glob.glob(f'{W}/place/{t}/*.pkl'))): Y.update(o)
        [B[r].append((s,v,*Y[r,s])) for (r,s),v in sorted(J.items()) if v[4].startswith('missing') and (r,s) in Y]
        for o in x.map(one,[(t,r,al,v) for r,v in B.items()]): R+=o
    pickle.dump(R,open(f'{W}/blind.{t}.{al}.pkl','wb')); ok=[(r,s,v) for r,s,v in R if v is not None]; Q=pickle.load(open(W+'/others.pkl','rb')); log(t,nme,'sample-regions',len(R),'with both inputs',len(ok)); n,n0,m,m0=(sum(v[i] for _,_,v in ok) for i in(1,2,3,4))
    print(f'{t} | SYNG: low and deciding syncmers {n}, in every sequence of the panel (weight 0) {n0} ({100*n0/n:.1f}%), of the missing reads {100*m0/m:.1f}%')
    for w,y in(('all',ok),(nme+' right',[x for x in ok if Q[t,nme,x[1],x[0]]==2]),(nme+' wrong',[x for x in ok if Q[t,nme,x[1],x[0]]!=2])):
        for u,z in enumerate(('low and deciding','other deciding')):
            v=sum(x[2][0][u] for x in y); print(f'{t} | {nme} | {w}: {len(y)} sample-regions | {z} syncmers, copies on the paths {v.sum():.0f} | bases on nodes: '+', '.join(f'{c} {100*x/max(v.sum(),1e-9):.1f}%' for c,x in zip(CT,v) if not(al=='cosigt' and c in CT[4:6]+('weight 0',)) and not(al!='cosigt' and c in CT[6:])))
