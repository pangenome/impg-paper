# The mask of the graphs, and a score without a penalty for missing reads, on SYNG over EVERY scored sample-region: pair as SYNG counts, with the syncmers on masked nodes of the FastGA (or wfmash) graph left out, with as many left out at random, and with the score 'explained' of chk_score.py (sum of the weighted reads on the syncmers and neighbour pairs that at least one of the two sequences has). chk_mask_all.py JOBS TEST,...   output: score/TEST.every.pkl, then chk_qv.py
from chk_common import *; import random,zlib; from concurrent.futures import ProcessPoolExecutor; from chk_score import node_mask,Panel
def job(a):
    t,c,rs=a; J=CALLS[t]; W=panel_walks(T[t][0],c,set(rs)); by=collections.defaultdict(set); out=[]
    for r in rs:
        for s in P_[t][r]: by[s].add(r)
    CN={s:counts(t,c,s,v) for s,v in by.items()}; SF=seqfiles(T[t][0])
    for r in rs:
        ws=W[r]; F=[]; names={}
        for w in ws: q=w[3].tolist(); f=collections.Counter(map(abs,q)); f.update(min((x,y),(-y,-x)) for x,y in zip(q,q[1:])); F.append(f)
        for n in ([l.split('\t')[0] for l in open(SF[r]+'.fai')] if os.path.exists(SF[r]+'.fai') else fasta(SF[r])):
            i=walk_of(ws,n)
            if i is not None: names.setdefault(i,n)
        V=None; wn=[(w[0],w[1]) for w in ws]; an=[len(w[3]) for w in ws]
        for s in P_[t][r]:
            j=J[r,s]; o=dict(t=t,r=r,s=s,g='wrong' if j['bad'] else 'right',called=j['called'],ref=j['ref'],own=j['own'],first={}); out.append(o)
            if r not in CN[s]: o['status']='no dump'; continue
            N,E,X=CN[s][r]
            if V is None:
                V={'exact':Panel(F,X)}; S0=sorted(k for k in V['exact'].car if isinstance(k,int) and k not in X)
                for g in('impgd','impgw'):
                    m=node_mask(t,r,g,ws)
                    if m is not None: gone={k for k in S0 if m.get(k,0)>=.5}; V['mask '+g]=Panel(F,X|gone); V['random '+g]=Panel(F,X|set(random.Random(zlib.crc32(r.encode())).sample(S0,len(gone))))
            o['status']='ok'
            for w,P in V.items():
                x=np.array([N.get(k,0) if isinstance(k,int) else math.floor(E.get(k,0)+.5) for k in P.keys],float)
                if not P.keys or not (P.w*x).any(): o['first'][w]=None; continue
                h=tuple(names.get(i) for i in P.pick(x,wn,'syng',an)); o['first'][w]=h
                if w=='exact': B=(P.M>0)*1.; v=P.w*x; a=B@v; Z=np.round((a[:,None]+a[None,:]-(B*v)@B.T)/a.max(),12); o['first']['explained']=tuple(names.get(int(i)) for i in np.unravel_index(Z.argmax(),Z.shape))
        for s in P_[t][r]: CN[s].pop(r,None)
    return t,out
if __name__=='__main__':
    ts=sys.argv[2].split(','); CALLS={t:calls(t) for t in ts}; P_={}; A=[]; R=collections.defaultdict(list)
    for t in ts:
        P_[t]=collections.defaultdict(list); [P_[t][r].append(s) for r,s in sorted(CALLS[t])]; C=collections.defaultdict(list); [C[r.split('_')[0]].append(r) for r in sorted(P_[t])]; A+=[(t,c,v[i:i+6]) for c,v in C.items() for i in range(0,len(v),6)]
    A.sort(key=lambda a:-sum(int(r.split('_')[2])-int(r.split('_')[1]) for r in a[2])); say('parts',len(A))
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,o in x.map(job,A): R[t]+=o
    b0=lambda h:sorted(x.split('(')[0] for x in h)
    for t,o in R.items(): pickle.dump(o,open(f'{O}/score/{t}.every.pkl','wb')); ok=[y for y in o if y['status']=='ok']; say(t,len(o),dict(collections.Counter(y['status'] for y in o)),'same pair as SYNG',sum(y['first']['exact'] is not None and None not in y['first']['exact'] and b0(y['first']['exact'])==b0(y['called']) for y in ok),'of',len(ok),'no pair',{w:sum(y['first'].get(w) is None for y in ok) for w in('exact','mask impgd','random impgd','mask impgw','random impgw')})
