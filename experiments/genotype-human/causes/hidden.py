# COSIGT graphs of the HGSVC panel, cmrg-hgsvc: can the graph vector tell the wrong called pair from the true pair, with all nodes and with the nodes left after the mask?
import csv,collections,gzip,statistics as st
import numpy as np
from concurrent.futures import ProcessPoolExecutor
P='/moosefs/guarracino/impg-paper/genotype-human-new/cmrg-new/graphs/cosigt'
F={r['region']:float(r['length']) for r in csv.DictReader(open('feat.hgsvc.cmrg.tsv'),delimiter='\t')}; s=lambda n:n.split('(')[0]
def reg(a):
    r,rows=a; V={}
    for i,l in enumerate(gzip.open(f'{P}/{r}/paths/{r}.tsv.gz','rt')):
        if i: x=l.rstrip('\n').split('\t'); V[x[0]]=np.array(x[1:],dtype=np.int32)
    keep=np.array([int(x) for x in open(f'{P}/{r}/paths/{r}.mask.tsv')])==1; pan=np.array([int(x) for x in open(f'{P}/{r}/panplexity/{r}.mask.tsv')])==1
    L=np.array([int(l.split('\t')[1]) for l in open(f'{P}/{r}/view/{r}.node.length.tsv')]); n=len(next(iter(V.values()))); assert n==len(keep)==len(pan)==len(L),(r,n,len(keep),len(pan),len(L))
    M=np.array(list(V.values())); var=(M!=M[0]).any(0)
    o=[]
    for m,ok,p,t in rows:
        if any(s(x) not in V for x in (*p,*t)): o.append((m,ok,'not in the graph')); continue
        d=V[s(p[0])]+V[s(p[1])]-V[s(t[0])]-V[s(t[1])]; c='same vector with all nodes' if not d.any() else 'differs only in masked nodes' if not d[keep].any() else 'differs in kept nodes'
        if sorted(map(s,p))==sorted(map(s,t)): c='true pair'
        o.append((m,ok,c))
    return r,o,dict(nodes=n,kept=int(keep.sum()),pan_kept=int(pan.sum()),bp=int(L.sum()),bp_kept=int(L[keep].sum()),var=int(var.sum()),var_kept=int((var&keep).sum()),d_all=len({v.tobytes() for v in V.values()}),d_kept=len({v[keep].tobytes() for v in V.values()}),n=len(V))
if __name__=='__main__':
    R=collections.defaultdict(list); M={'cosigt.fair':'COSIGT','loc.1.8.2--hd612981_0':'Locityper','graph.x.fastga':'FastGA'}
    for f in('cosigt','loc.1.8.2--hd612981_0','fastga'):
        for r in csv.DictReader(open(f'../cmrg-hgsvc.{f}.score.tsv'),delimiter='\t'):
            if r['method'] in M and r['status']=='ok' and r['true_1'] not in('','NA') and r['true_2'] not in('','NA'): R[r['region']].append((M[r['method']],float(r['QV_1'])>33 and float(r['QV_2'])>33,(r['pred_1'],r['pred_2']),(r['true_1'],r['true_2'])))
    T=collections.defaultdict(collections.Counter); I={}
    with ProcessPoolExecutor(40) as p:
        for r,o,i in p.map(reg,R.items()):
            I[r]=i
            for m,ok,c in o: T[m,next(x for x in(12000,20000,50000,10**9) if F[r]<x),'right' if ok else 'wrong'][c]+=1
    for k in sorted(T): n=sum(T[k].values()); print(*k,n,', '.join(f'{c} {v} ({100*v/n:.1f}%)' for c,v in T[k].most_common()))
    with open('hidden.tsv','w') as f:
        H=list(next(iter(I.values()))); print('region','length',*H,sep='\t',file=f)
        for r,i in I.items(): print(r,F[r],*i.values(),sep='\t',file=f)
    for c in(12000,20000,50000,10**9):
        v=[i for r,i in I.items() if next(x for x in(12000,20000,50000,10**9) if F[r]<x)==c]; q=lambda f:f'{st.median(f(i) for i in v):.2f}'
        print(f"length <{c}: regions {len(v)}, median share of variable nodes kept {q(lambda i:i['var_kept']/max(1,i['var']))}, of bp kept {q(lambda i:i['bp_kept']/i['bp'])}, variable nodes kept {q(lambda i:i['var_kept'])} of {q(lambda i:i['var'])}, distinct vectors {q(lambda i:i['d_all'])} -> {q(lambda i:i['d_kept'])} of {q(lambda i:i['n'])} paths")
