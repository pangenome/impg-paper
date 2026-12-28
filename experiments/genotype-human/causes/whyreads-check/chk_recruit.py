# What would a recruitment that takes every read bring? The low syncmers of the true pair get the count of their exact 63 bases in the whole read set (over all copies in the person's assembly, times the copies in the true pair, chk_kmers.py), never fewer than SYNG counted, and every pair is scored again. Counts of the syncmers of other sequences stay, so this is the most that the recruitment can bring.
# chk_recruit.py JOBS [TEST,...] [REGION,...]   output: score/TEST.readset.pkl, then chk_qv.py
from chk_common import *; from concurrent.futures import ProcessPoolExecutor; from chk_score import Panel
def region(a):
    t,r,rows=a; c=r.split('_')[0]; ws=panel_walks(T[t][0],c,{r})[r]; F=[]; out=[]; names={}; G=None
    for w in ws: q=w[3].tolist(); f=collections.Counter(map(abs,q)); f.update(min((x,y),(-y,-x)) for x,y in zip(q,q[1:])); F.append(f)
    for l in open(seqfiles(T[t][0])[r]+'.fai') if os.path.exists(seqfiles(T[t][0])[r]+'.fai') else [n+'\t' for n in fasta(seqfiles(T[t][0])[r])]:
        n=l.split('\t')[0]; i=walk_of(ws,n)
        if i is not None: names.setdefault(i,n)
    wn=[(w[0],w[1]) for w in ws]; an=[len(w[3]) for w in ws]
    for s,g,ids,low,sh in rows:
        j=CALLS[t][r,s]; N,E,X=counts(t,c,s,{r})[r]; o=dict(t=t,r=r,s=s,g=g,called=j['called'],ref=j['ref'],own=j['own'],first={},tie={}); out.append(o); G=G or Panel(F,X); ix=G.ix; qi=[walk_of(ws,n) for n in j['ref']]; ci=[walk_of(ws,n) for n in j['called']]
        if None in qi or None in ci: o['status']='no candidate'; continue
        K=collections.Counter(map(abs,np.concatenate([ws[i][3] for i in qi]).tolist())); use=[k for k in K if k in ix]; o['status']='ok' if use else 'no syncmer'
        if not use: continue
        e=float(np.median([N.get(k,0)/K[k] for k in use])); x=np.array([N.get(k,0) if isinstance(k,int) else math.floor(E.get(k,0)+.5) for k in G.keys],float); o['first']['exact']=G.pick(x,wn,'syng',an); W={int(i):float(v) for i,l,v in zip(ids,low,sh) if l and np.isfinite(v)}; f={}; n=0.; still=0
        for k,v in W.items():
            if k in ix and k in K: v=min(1.,max(v,N.get(k,0)/max(e*K[k],1e-9))); f[k]=v; n+=v*e*K[k]-N.get(k,0); x[ix[k]]=max(x[ix[k]],v*e*K[k]); still+=v<.5
        for i in qi:   # neighbour pairs: the same share as the lower of the two syncmers
            w=ws[i][3].tolist(); y=ws[i][4].tolist(); z=collections.defaultdict(float)
            for u in range(len(w)-1): z[min((w[u],w[u+1]),(-w[u+1],-w[u]))]+=max(0,88-(y[u+1]-y[u]))/88
            for q,v in z.items():
                if q in ix and(abs(q[0]) in f or abs(q[1]) in f): x[ix[q]]=max(x[ix[q]],min(f.get(abs(q[0]),1),f.get(abs(q[1]),1))*e*v)
        o['first']['read set']=G.pick(x,wn,'syng',an); o['add']=(n,len(f),still); o['first']={w:tuple(names.get(i) for i in h) for w,h in o['first'].items()}
    return t,out
if __name__=='__main__':
    ts=sys.argv[2].split(',') if len(sys.argv)>2 else P4; only=set(sys.argv[3].split(',')) if len(sys.argv)>3 else None; CALLS={t:calls(t) for t in ts}; J=collections.defaultdict(list); R=collections.defaultdict(list); want={(o['t'],o['r'],o['s']):o['g'] for t in ts for o in pickle.load(open(f'{O}/score/{t}.pkl','rb'))}
    for f in sorted(os.listdir(O+'/kmers')):
        if f.endswith('.pkl'):
            for o in pickle.load(open(f'{O}/kmers/{f}','rb')):
                k=(o['t'],o['r'],o['s'])
                if k in want and (only is None or o['r'] in only): J[k[:2]].append((o['s'],want[k],o['ids'],o['low'],o['all'][4]))
    A=[(t,r,v[i:i+12]) for (t,r),v in J.items() for i in range(0,len(v),12)]; A.sort(key=lambda a:-(int(a[1].split('_')[2])-int(a[1].split('_')[1]))*len(a[2])); say('parts',len(A),'sample-regions',sum(len(a[2]) for a in A),'of',len(want))
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,o in x.map(region,A): R[t]+=o
    for t,o in R.items():
        pickle.dump(o,open(f'{O}/score/{t}.readset{"-test" if only else ""}.pkl','wb'))
        for g in sorted({y['g'] for y in o}): v=np.array([y['add'] for y in o if y['g']==g and 'add' in y]); say(t,g,len(v),dict(collections.Counter(y['status'] for y in o if y['g']==g)),f'reads added {v[:,0].sum():.0f}, low syncmers {v[:,1].sum():.0f}, still under half of the expected {v[:,2].sum():.0f} ({100*v[:,2].sum()/max(1,v[:,1].sum()):.1f}%)')
