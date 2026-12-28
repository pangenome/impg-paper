# Do inexact reads help COSIGT? Its own graph and mask, plain cosine, all paths of the graph as candidates, and the best alignment of every read (as chk_graph.py, moved to the paths of the COSIGT graph by contig coordinates): exact reads, up to 9 differences or clipped bases, all. chk_cosigt.py JOBS [TEST,...] [REGION,...]   output: score/TEST.cosigt.pkl, then chk_qv.py
from chk_common import *; from concurrent.futures import ProcessPoolExecutor; from chk_score import GR,Panel
WF=W0+'/why-reads'; NM=os.environ.get('NOMASK')=='1'   # NOMASK=1: the same without the mask, output score/TEST.cosigt-nomask.pkl
class Plain(Panel):
    def __init__(s,M): s.H=len(M); s.M=M; s.w=np.ones(M.shape[1]); g=M@M.T; d=np.diag(g); s.n=np.sqrt(np.maximum(d[:,None]+d[None,:]+2*g,1e-300))
def region(a):
    t,r,rows=a; c=r.split('_')[0]; ws=panel_walks(T[t][0],c,{r})[r]; out=[]; pan={}; d=f'{GR[t]}/cosigt/{r}'
    for l in open(seqfiles(T[t][0])[r]+'.fai') if os.path.exists(seqfiles(T[t][0])[r]+'.fai') else [n+'\t' for n in fasta(seqfiles(T[t][0])[r])]:
        n=l.split('\t')[0]; i=walk_of(ws,n)
        if i is not None: pan.setdefault(i,n)
    Z=[l.rstrip('\n').split('\t') for l in gzip.open(f'{d}/paths/{r}.tsv.gz','rt')]; nd=[x.replace('node.','') for x in Z[0][1:]]; pn=[z[0] for z in Z[1:]]; M=np.array([z[1:] for z in Z[1:]],float); keep=np.array([x.strip()=='1' for x in open(f'{d}/paths/{r}.mask.tsv')]); assert len(keep)==len(nd); keep=np.ones(len(nd),bool) if NM else keep
    num={x:i for i,x in enumerate(nd)}; L=np.zeros(len(nd)); P={}
    for l in gzip.open(f'{d}/view/{r}.gfa.gz','rt'):
        if l[0]=='S': x=l.split('\t',3); L[num[x[1]]]=len(x[2].strip())
        elif l[0]=='P': x=l.split('\t'); P[x[1]]=np.array([num[y[:-1]] for y in x[2].split(',')])
    ok=keep.any(); G=Plain(M[:,keep]) if ok else None; pi=[(iv(n),P[n],np.concatenate([[0],np.cumsum(L[P[n]])]).astype(int)) for n in pn if n in P]
    for s,g in rows:
        j=CALLS[t][r,s]; o=dict(t=t,r=r,s=s,g=g,called=j['called'],ref=j['ref'],own=j['own'],first={},tie={},status='ok' if ok else 'mask leaves no node'); out.append(o)
        if not ok: continue
        A=collections.defaultdict(list)
        for l in open(f'{WF}/graph/{t}/best/{r}.{s}.tsv'): x=l.split('\t'); c0,a0,_=iv(x[1]); A[c0].append((int(x[2])+a0,int(x[3])+a0,int(x[4])))
        A={k:np.array(v) for k,v in A.items()}; o['lost']=sum(len(v) for v in A.values())
        for w,lim in(('all',10**9),('9',9),('exact',0)):
            cov=np.zeros(len(nd)); seen=0
            for (c0,a0,b0),st,cs in pi:
                v=A.get(c0)
                if v is None: continue
                v=v[(v[:,2]<=lim)&(v[:,0]>=a0)&(v[:,0]<b0)]; seen+=len(v); n=cs[-1]; q=np.bincount(np.minimum(v[:,0]-a0,n),minlength=n+1)-np.bincount(np.minimum(v[:,1]-a0,n),minlength=n+1); y=np.concatenate([[0],np.cumsum(np.cumsum(q)[:-1])]); np.add.at(cov,st,y[cs[1:]]-y[cs[:-1]])
            if w=='all': o['lost']-=seen
            h=G.pick((cov/np.maximum(L,1))[keep],pn,'graph'); m=[walk_of(ws,pn[i]) for i in h]; o['first']['cosigt '+w]=tuple(None if i is None else pan.get(i) for i in m)
    return t,out
if __name__=='__main__':
    ts=sys.argv[2].split(',') if len(sys.argv)>2 else P4[:3]; only=set(sys.argv[3].split(',')) if len(sys.argv)>3 else None; CALLS={t:calls(t) for t in ts}; A=[]; R=collections.defaultdict(list)
    for t in ts:
        J=collections.defaultdict(list); C={}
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
    Q=pickle.load(open(O+'/others.pkl','rb'))
    for t,o in R.items():
        pickle.dump(o,open(f'{O}/score/{t}.cosigt{"-nomask" if NM else ""}{"-test" if only else ""}.pkl','wb')); z=[y for y in o if y['status']=='ok' and (t,'COSIGT',y['s'],y['r']) in Q]; f=lambda h:sorted(str(x).split('(')[0] for x in h); say(t,len(o),dict(collections.Counter((y['g'],y['status']) for y in o)),'the pair of COSIGT in the benchmark again with all reads',sum(f(y['first']['cosigt all'])==f(Q[t,'COSIGT',y['s'],y['r']][1]) for y in z),'of',len(z),'alignments outside of the paths of the graph',sum(y.get('lost',0) for y in o))
