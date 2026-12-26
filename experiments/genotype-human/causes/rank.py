# COSIGT, cmrg-hgsvc: where is the true pair in the ranking of all pairs when the call is wrong, and how far in score
import csv,collections,gzip,statistics as st,sys
from concurrent.futures import ProcessPoolExecutor
O='/moosefs/guarracino/impg-paper/genotype-human-cross/cmrg-hgsvc/out/tux08/run/cosigt'
F={r['region']:float(r['length']) for r in csv.DictReader(open('feat.hgsvc.cmrg.tsv'),delimiter='\t')}
s=lambda n:n.split('(')[0]
def one(r):
    g=r['region']; T={frozenset((s(r['true_1']),s(r['true_2'])))}; ok=sum(float(r['QV_'+i])>33 for i in '12'); top=None; n=0; near=0
    for l in gzip.open(f"{O}/{g}/{r['sample']}/{g}/{g}.sorted_combos.tsv.gz",'rt'):
        x=l.rstrip('\n').split('\t')
        try: v=float(x[-1])
        except ValueError: continue
        n+=1; top=v if top is None else top; near+=top-v<1e-4
        if frozenset((s(x[0]),s(x[1]))) in T: return g,ok,n,top-v,top,near
    return g,ok,None,None,top,n
if __name__=='__main__':
    rows=[r for r in csv.DictReader(open('../cmrg-hgsvc.cosigt.score.tsv'),delimiter='\t') if r['method']=='cosigt.fair' and r['status']=='ok' and r['true_1'] not in('','NA') and r['true_2'] not in('','NA')]
    if len(sys.argv)>1: rows=rows[:int(sys.argv[1])]
    G=collections.defaultdict(list)
    with ProcessPoolExecutor(40) as p:
        for x in p.map(one,rows,chunksize=8): L=F[x[0]]; G[next(c for c in(12000,20000,50000,10**9) if L<c),x[1]==2].append(x)
    for k in sorted(G):
        v=G[k]; w=[x for x in v if x[2]]; q=lambda f:f"{100*sum(f(x) for x in w)/len(w):.1f}%"
        print(f"length <{k[0]}, {'right' if k[1] else 'wrong'} calls {len(v)}, true pair absent {len(v)-len(w)}: true pair first {q(lambda x:x[2]==1)}, in the first 10 {q(lambda x:x[2]<=10)}, first 100 {q(lambda x:x[2]<=100)} | score gap <1e-4 {q(lambda x:x[3]<1e-4)}, <1e-3 {q(lambda x:x[3]<1e-3)}, <1e-2 {q(lambda x:x[3]<1e-2)}, median gap {st.median(x[3] for x in w):.5f}, median top score {st.median(x[4] for x in w):.4f}")
