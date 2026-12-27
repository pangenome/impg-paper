# can read alignments see the wrong calls of Locityper 1.8.2? 31-mers (both strands together) that the true pair has and the called pair has not (reads that fit nowhere: alignments see it),
# that only the called pair has (no read is there: only the read depth sees it) and with another number of copies in the two pairs (only the read depth sees it). Usage: lockmer.py TEST PROCESSES
import csv,collections,gzip,os,sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9); D='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'; DB='/moosefs/guarracino/impg-paper/genotype-human-locityper/cmrg-hprc/db.1.8.2--hd612981_0/loci/'; K=31
E=np.full(256,4,np.uint8); E[[65,67,71,84]]=range(4)
def kmers(s):
    v=E[np.frombuffer(s.upper().encode(),np.uint8)]; n=len(v)-K+1; f=np.zeros(n,np.uint64); r=f.copy(); bad=np.zeros(n,bool)
    for i in range(K): x=v[i:i+n].astype(np.uint64); bad|=x>3; f=(f<<np.uint64(2))|(x&np.uint64(3)); r|=(np.uint64(3)-(x&np.uint64(3)))<<np.uint64(2*i)
    return np.unique(np.minimum(f,r)[~bad],return_counts=True)
def diff(a,b):   # a and b lists of two haplotypes -> k-mers only in a, only in b, in both with other copies
    def add(p): k=np.concatenate([x[0] for x in p]); c=np.concatenate([x[1] for x in p]); u,i=np.unique(k,return_inverse=True); return u,np.bincount(i,c)
    (u,c),(w,d)=add(a),add(b); i,x,y=np.intersect1d(u,w,return_indices=True); return len(u)-len(i),len(w)-len(i),int((c[x]!=d[y]).sum())
def rd(f,p):
    o={}
    for r in csv.DictReader(open(f),delimiter='\t'):
        if r['method'].startswith(p) and not r['status'].startswith('truth_') and r['pred_1'] and r['pred_2']: o[r['sample'],r['region']]=(sum(r[k] not in('','NA') and float(r[k])>33 for k in('QV_1','QV_2')),r['pred_1'],r['pred_2'],r['true_1'],r['true_2'])
    return o
def region(a):
    r,rows=a; H={}; n=None
    for l in gzip.open(f'{DB}{r}/haplotypes.fa.gz','rt'):
        if l[0]=='>': n=l[1:].split()[0]; H[n]=[]
        else: H[n].append(l.strip())
    f=f'{DB}{r}/discarded_haplotypes.txt'   # equal sequences: the database keeps the first name
    for l in open(f) if os.path.exists(f) else ():
        a,b=l.strip().split(' = ')
        for x in b.split(', '): H[x]=H[a]
    c={}; g=lambda x: c.setdefault(x,None) or c.update({x:kmers(''.join(H[x]))}) or c[x]
    return [(k,diff([g(t1),g(t2)],[g(p1),g(p2)]) if all(x in H for x in(p1,p2,t1,t2)) else None) for k,(p1,p2,t1,t2) in rows]
if __name__=='__main__':
    print('coverage','calls','count','the true pair has k-mers that the called pair has not','only the called pair has other k-mers','only the number of copies differs','same k-mers','median k-mers only in the true pair','median k-mers only in the called pair','not in the database',sep='\t')
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for t in sys.argv[1:2]:
            a=rd((D if t=='cmrg-hprc' else D+'new/')+f'{t}.loc.1.8.2--hd612981_0.score.tsv','loc.1.8.2'); b=rd(D+f'new/signals/{t}.loc.skew-0.999.score.tsv','loc.skew-0.999'); J=collections.defaultdict(list)
            G={'wrong with alignments only, right with the default':[k for k in a if k in b and a[k][0]==2>b[k][0]],'wrong with the default, right with alignments only':[k for k in a if k in b and a[k][0]<2==b[k][0]]}
            for n,w in zip(G,(b,a)):
                for k in G[n]: J[k[1]].append(((n,k[0]),w[k][1:]))
            o=collections.defaultdict(list); miss=collections.Counter()
            for y in x.map(region,J.items()):
                for (n,s),v in y:
                    if v is None: miss[n]+=1
                    else: o[n].append(v)
            for n in G:
                v=o[n]; q=lambda i:sorted(z[i] for z in v)[len(v)//2]
                print({'cmrg-hprc':'30X'}.get(t,t[5:]),n,len(G[n]),sum(z[0]>0 for z in v),sum(z[0]==0<z[1] for z in v),sum(z[0]==z[1]==0<z[2] for z in v),sum(z==(0,0,0) for z in v),q(0),q(1),miss[n],sep='\t',flush=True)
