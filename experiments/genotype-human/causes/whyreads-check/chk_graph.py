# Do inexact reads help? The best alignment of every recruited read on the sequences of the panel (bwa mem output kept by the first reader in why-reads/graph/TEST/best: read, sequence, start, end, differences + clipped bases) counted with our own code: on the nodes of the FastGA graph (cosine of impg, node weight ln(H/carriers), masked nodes left out)
# and on the syncmers and neighbour pairs of SYNG. 'graph stored' = the node counts of the benchmark (check of our code). chk_graph.py JOBS [TEST,...] [REGION,...]   output: score/TEST.graph.pkl, then chk_qv.py
from chk_common import *; from concurrent.futures import ProcessPoolExecutor; from chk_score import GR,Panel
WF=W0+'/why-reads'; NM=os.environ.get('NOMASK')=='1'   # NOMASK=1: the same without the mask of the graph, output score/TEST.nomask.pkl
PK={'cmrg-hgsvc':M+'/genotype-human-cross/cmrg-hgsvc/out/tux09/run/impgd','cmrg-hprc':M+'/genotype-human-full38/tux09/run/impgd','sv-hprc':M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgd','sv-hgsvc':M+'/genotype-human-sv/out/tux09/run/impgd'}
def region(a):
    t,r,rows=a; c=r.split('_')[0]; ws=panel_walks(T[t][0],c,{r})[r]; F=[]; out=[]; names={}
    for w in ws: q=w[3].tolist(); f=collections.Counter(map(abs,q)); f.update(min((x,y),(-y,-x)) for x,y in zip(q,q[1:])); F.append(f)
    for l in open(seqfiles(T[t][0])[r]+'.fai') if os.path.exists(seqfiles(T[t][0])[r]+'.fai') else [n+'\t' for n in fasta(seqfiles(T[t][0])[r])]:
        n=l.split('\t')[0]; i=walk_of(ws,n)
        if i is not None: names.setdefault(i,n)
    ln={};P={};PO={}
    for l in open(f'{GR[t]}/impgd/{r}/g.gfa'):
        if l[0]=='S': x=l.split('\t',3); ln[x[1]]=len(x[2].strip())
        elif l[0]=='P':
            x=l.split('\t')
            try: iv(x[1]); PO[x[1]]=x[2].split(','); P[x[1]]=[y[:-1] for y in PO[x[1]]]
            except ValueError: pass
    f=f'{W0}/mask/{t}.impgd/{r}.pkl'; V,keep,_=pickle.load(open(f,'rb')) if os.path.exists(f) else (None,None,None); keep={k for c in V.values() for k in c} if NM and V is not None else keep; pn=[n for n in P if V is None or n in V]; pi={n:i for i,n in enumerate(pn)}   # V: nodes and edges of every path, keep: the ones that the mask leaves in
    GP=None if keep is None else Panel([V[n] for n in pn],(),lambda k:k in keep); num={x:i for i,x in enumerate(ln)}; L=np.array([ln[x] for x in ln],float); cs=[np.concatenate([[0],np.cumsum([ln[x] for x in P[n]])]) for n in pn]; nd=[np.array([num[x] for x in P[n]]) for n in pn]
    ed={k:i for i,k in enumerate(k for k in (GP.keys if GP is not None else ()) if not isinstance(k,str))}; fl={'+':'-','-':'+'}; en=[]
    for n in pn: w=[(y[:-1],y[-1]) for y in PO[n]]; en.append(np.array([ed.get(min((x,y),((y[0],fl[y[1]]),(x[0],fl[x[1]]))),-1) for x,y in zip(w,w[1:])],int))
    GS=None; b0=lambda n:n.split('(')[0]
    for s,g in rows:
        j=CALLS[t][r,s]; N,E,X=counts(t,c,s,{r})[r]
        if GS is None:
            GS=Panel(F,X); ix=GS.ix; fx=[np.array([ix.get(k,-1) for k in np.abs(w[3]).tolist()]) for w in ws]; ex=[np.array([ix.get(min((x,y),(-y,-x)),-1) for x,y in zip(w[3].tolist(),w[3].tolist()[1:])],int) for w in ws]
        o=dict(t=t,r=r,s=s,g=g,called=j['called'],ref=j['ref'],own=j['own'],first={},status='ok'); out.append(o); A=collections.defaultdict(list); nr=0
        for l in open(f'{WF}/graph/{t}/best/{r}.{s}.tsv'): x=l.split('\t'); A[x[1]].append((int(x[2]),int(x[3]),int(x[4]))); nr+=1
        o['reads']=nr; EC={}
        for w,lim in(('all',10**9),('9',9),('exact',0)):
            cov=np.zeros(len(L)); ec=np.zeros(max(1,len(ed))); xs=np.zeros(len(GS.keys))
            for n,v in A.items():
                v=np.array(v); v=v[v[:,2]<=lim]
                if not len(v): continue
                i=pi.get(n)
                if i is not None: d=np.bincount(v[:,0],minlength=cs[i][-1]+1)-np.bincount(np.minimum(v[:,1],cs[i][-1]),minlength=cs[i][-1]+1); b=np.concatenate([[0],np.cumsum(np.cumsum(d)[:-1])]); np.add.at(cov,nd[i],b[cs[i][1:]]-b[cs[i][:-1]]); q=cs[i][1:-1]; m=en[i]>=0; k=np.searchsorted(np.sort(v[:,0]),q,'left')-np.searchsorted(np.sort(v[:,1]),q,'right'); np.add.at(ec,en[i][m],k[m])   # edge: alignments that start before and end after the border of the two nodes
                h=walk_of(ws,n)
                if h is None: continue
                y=ws[h][4]; a0=iv(n)[1]; p0=np.searchsorted(y,v[:,0]+a0); p1=np.searchsorted(y,v[:,1]+a0-63,'right')
                for k,z in((0,fx[h]),(1,ex[h])):
                    u=p1-k>p0
                    if u.any() and len(z): q=np.cumsum(np.bincount(p0[u],minlength=len(z)+1)-np.bincount(p1[u]-k,minlength=len(z)+1))[:len(z)]; m=(z>=0)&(q>0); np.add.at(xs,z[m],q[m])
            best=lambda G,x,nm:tuple(nm(i) for i in (G.pick(x,pn,'graph') if G is GP else G.pick(x,[(w_[0],w_[1]) for w_ in ws],'syng',[len(w_[3]) for w_ in ws])))
            o['first']['aligned '+w]=best(GS,xs,names.get); o.setdefault('tie',{})['aligned '+w]=(GS.tie[0],[(names.get(i),names.get(q)) for i,q in GS.tie[1]])
            val=lambda c,e:np.array([c[num[k]]/L[num[k]] if isinstance(k,str) else e[ed[k]] for k in GP.keys]); EC[w]=ec
            if GP is not None and GP.keys: o['first']['graph '+w]=tuple(map(b0,best(GP,val(cov,ec),lambda i:pn[i]))); o['tie']['graph '+w]=(GP.tie[0],[(b0(pn[i]),b0(pn[q])) for i,q in GP.tie[1]])
        pk=glob.glob(f'{PK[t]}/{r}/{s}.pack.tsv*')
        if pk and GP is not None and GP.keys:
            x=np.zeros(len(L))
            for l in (gzip.open(pk[0],'rt') if pk[0].endswith('.gz') else open(pk[0])):
                if l[0]!='#': y=l.split('\t'); x[num[y[0]]]=float(y[2])
            o['first']['graph stored']=tuple(map(b0,best(GP,val(x,EC['all']),lambda i:pn[i]))); o['tie']['graph stored']=(GP.tie[0],[(b0(pn[i]),b0(pn[q])) for i,q in GP.tie[1]])   # node counts of the benchmark, edges counted here
    return t,out
class Gone(set):   # node names are strings: Panel tests a pair of numbers for the neighbour pairs of SYNG
    pass
if __name__=='__main__':
    ts=sys.argv[2].split(',') if len(sys.argv)>2 else P4; only=set(sys.argv[3].split(',')) if len(sys.argv)>3 else None; CALLS={t:calls(t) for t in ts}; A=[]; R=collections.defaultdict(list)
    for t in ts:
        C={}; J=collections.defaultdict(list)
        for f in os.listdir(f'{O}/base/{t}'):
            for (t2,r),v in pickle.load(open(f'{O}/scan/{f[:-4]}.pkl','rb')).items():
                if t2==t: C[r,f[:-4]]='reads missing' if v['bad'] and v['cls'] else 'other cause' if v['bad'] else 'right'
        for f in os.listdir(f'{WF}/graph/{t}/best'):
            r,s=f[:-4].split('.')
            if (r,s) in C and (only is None or r in only): J[r].append((s,C[r,s]))
        A+=[(t,r,v[i:i+10]) for r,v in sorted(J.items()) for i in range(0,len(v),10)]
    A.sort(key=lambda a:-(int(a[1].split('_')[2])-int(a[1].split('_')[1]))*len(a[2])); say('parts',len(A),'sample-regions',sum(len(a[2]) for a in A))
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,o in x.map(region,A): R[t]+=o
    for t,o in R.items(): pickle.dump(o,open(f'{O}/score/{t}.{"nomask" if NM else "graph"}{".test" if only else ""}.pkl','wb')); say(t,len(o),dict(collections.Counter(y['g'] for y in o)))
