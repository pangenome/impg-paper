# Targets of the scans of whole read sets and whole assemblies, one file per person over all the tests: the 63 bases of every syncmer of the true pair (never seen outside of the region by the panel) and the 31-mers of the low ones and of the 87 bases on both sides of them.
# whyreads_targets.py JOBS [PERSON,...]   output: target/PERSON.npz (rows: test, syncmer, SYNG number, copies in the true pair, reads, low, twice the reads per copy, copies in the person's own two sequences, region, regions, r31 + off: the 31-mers of every region) + .k63 .k31 .here (binary, for whyreads_scan.cpp)
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor
FL=87
def c63(q):   # canonical code of 63 bases, two integers
    u=C2[np.frombuffer(q.encode(),np.uint8)]
    if (u==4).any(): return None
    f=0; v=0
    for x in u.tolist(): f=f<<2|x
    for x in u[::-1].tolist(): v=v<<2|(3-x)
    m=min(f,v); return m>>64,m&0xffffffffffffffff
def person(a):
    s,tests=a; ix={}; rows=[]; low31={}; by=collections.defaultdict(set); n=collections.Counter()
    for t,v in tests:
        here=collections.Counter()
        for r,(pr,tr,own,bad,cls),st_,d in load(t,s,v):
            n[t,st_]+=1
            if d is None: continue
            own_=seqs(OWN[t],r,own) if t in OWN else d['S']; mk=np.zeros(sum(map(len,d['S']))+1,np.int64); w=d['win'][d['low'][d['wid']]]; np.add.at(mk,np.maximum(w-FL,0),1); np.add.at(mk,np.minimum(w+63+FL-30,len(mk)-1),-1); mk=np.cumsum(mk)>0; o=0; l31=[]
            for x in d['S']: y=codes(x,31); l31.append(y[mk[o:o+len(y)]]); o+=len(x)   # 31-mers of the low syncmers and of the 87 bases on both sides: every read of 150 bases that covers a low syncmer and has 31 bases without a difference holds one of them
            l31=np.unique(np.concatenate(l31)); l31=l31[l31>=0]; by[r].update(l31.tolist()); c=np.sort(np.concatenate([codes(x,31) for x in own_]) if own_ else np.zeros(0,np.int64)); here.update(dict(zip(l31.tolist(),(np.searchsorted(c,l31,'right')-np.searchsorted(c,l31,'left')).tolist())))   # copies of these 31-mers in the person's own two sequences of the regions
            o63=collections.Counter(x[i:i+63] for x in own_ or () for i in range(len(x)-62))
            for i,q in enumerate(d['sq']):
                c=c63(q)
                if c is None: n[t,'N in syncmer']+=1; continue
                j=ix.setdefault(c,len(ix)); rows.append((TESTS.index(t),j,int(d['v'][i]),int(d['k'][i]),int(d['N'][i]),bool(d['low'][i]),round(float(d['e']*2)),o63[q]+(o63[y] if (y:=rcs(q))!=q else 0),r))
        for x,y in here.items(): low31[x]=max(low31.get(x,0),y)
    K=np.array(list(ix),dtype=np.uint64); L=np.array(sorted(low31),np.uint64); np.array([low31[int(x)] for x in L],np.int32).tofile(f'{W}/target/{s}.here'); K.tofile(f'{W}/target/{s}.k63'); L.tofile(f'{W}/target/{s}.k31')
    rg=sorted({x[8] for x in rows}); ri={x:i for i,x in enumerate(rg)}; y=[np.searchsorted(L,np.array(sorted(by[r]),np.uint64)) for r in rg]   # 31-mers of every region
    np.savez(f'{W}/target/{s}.npz',rows=np.array([(*x[:8],ri[x[8]]) for x in rows],np.int64),regions=np.array(rg),r31=np.concatenate(y).astype(np.int32),off=np.cumsum([0]+[len(x) for x in y])); return s,len(K),len(L),len(rows),dict(n)
if __name__=='__main__':
    P=set(sys.argv[2].split(',')) if len(sys.argv)>2 else None; os.makedirs(W+'/target',exist_ok=True); A=collections.defaultdict(list)
    for t in TESTS:
        J=sets(t); wrong={k[0] for k,v in J.items() if v[4].startswith('missing')}; B=collections.defaultdict(list); [B[s].append((r,v)) for (r,s),v in J.items() if r in wrong and (P is None or s in P) and (t!='sv-new' or v[3])]   # sv-new: wrong sample-regions only, its regions hold 5.9 Gb of true pairs
        for s,v in B.items(): A[s].append((t,v))
    log('targets: people',len(A)); T=collections.Counter()
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for s,a,b,c,n in x.map(person,A.items()): log(s,'different syncmers',a,'31-mers of low syncmers',b,'rows',c,n); T.update(n)
    log('end',{str(k):v for k,v in T.items()}); open(W+'/targets.done','w').write('0\n')
