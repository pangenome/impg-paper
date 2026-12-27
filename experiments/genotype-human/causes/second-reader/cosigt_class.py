# COSIGT: do the called and the true pair of a wrong sample-region differ only in nodes that COSIGT's own mask removes? COSIGT's path table and final mask of its own graphs
import csv,collections,gzip,sys,os
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9); csv_max=0; M='/moosefs/guarracino/impg-paper/genotype-human-new/'; O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; NW='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/'
G={'cmrg-hprc':M+'cmrg-hprc/graphs/cosigt','cmrg-hgsvc':M+'cmrg-new/graphs/cosigt','cmrg-new':M+'cmrg-new/graphs/cosigt'}
def job(a):
    t,r,rows=a; p=f'{G[t]}/{r}/paths/{r}'
    if not os.path.exists(p+'.tsv.gz'): return t,r,None,0,0,0
    P={}
    with gzip.open(p+'.tsv.gz','rt') as f:
        next(f)
        for l in f: x=l.rstrip('\n').split('\t'); P[x[0]]=list(map(int,x[1:]))
    m=[l.rstrip('\n').split('\t') for l in open(p+'_node_masks.tsv')][1:]; ln=[int(l.split('\t')[1]) for l in open(f'{G[t]}/{r}/view/{r}.node.length.tsv')]; fin=[int(x[3]) for x in m]; n=len(m); assert len(ln)==n and all(len(v)==n for v in P.values()),(r,len(ln),n)
    sm=[l.rstrip('\n').split('\t') for l in open(p+'_mask_summary.tsv')][1:]; b0=sum(l for l,x in zip(ln,m) if x[1]=='0'); ok=int(sm[0][1])==b0   # 0 = masked
    o=[]
    for s,pr,tr,bad in rows:
        if any(x not in P for x in(*pr,*tr)): o.append((s,bad,'name not in the graph')); continue
        A=[x+y for x,y in zip(P[pr[0]],P[pr[1]])]; B=[x+y for x,y in zip(P[tr[0]],P[tr[1]])]; d=[i for i in range(n) if A[i]!=B[i]]; o.append((s,bad,'same' if not d else 'masked' if not any(fin[i] for i in d) else 'visible'))
    return t,r,o,ok,n,sum(1-x for x in fin)
if __name__=='__main__':
    best=collections.defaultdict(list); J=collections.defaultdict(list)
    for r in csv.DictReader(open(f'{NW}cmrg-new.best.tsv'),delimiter='\t'):
        if r['status']=='ok': best[r['sample'],r['region']].append((r['best'],float(r['QV_best'])))
    for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
        if x['program']!='COSIGT' or x['test'] not in G or x['status']!='ok': continue
        q=[float(x['QV_1']),float(x['QV_2'])]; tr=(x['true_1'],x['true_2']); bad=min(q)<=33
        if x['test']=='cmrg-new': b=best[x['sample'],x['region']]; tr=(b[0][0],b[1][0]); bad=sum(v>33 for _,v in b)>sum(v>33 for v in q)
        J[x['test'],x['region']].append((x['sample'],(x['pred_1'],x['pred_2']),tr,bad))
    C=collections.defaultdict(collections.Counter); K=collections.Counter()
    with ProcessPoolExecutor(4) as x:
        for t,r,o,ok,n,mk in x.map(job,[(t,r,v) for (t,r),v in J.items()],chunksize=4):
            if o is None: K[t,'no graph']+=1; continue
            K[t,'regions']+=1; K[t,'mask bases as in the summary (0 = masked)']+=ok; K[t,'nodes']+=n; K[t,'masked nodes']+=mk
            for s,bad,c in o: C[t,'wrong' if bad else 'right'][c]+=1
    print(dict(K)); [print(*k,dict(v),'sum',sum(v.values())) for k,v in sorted(C.items())]
