# how the candidates of the three inputs and the sequences of the QV matrices match
import sys, numpy as np, collections
sys.path.insert(0,'/moosefs/guarracino/impg-paper/genotype-above-2x/scripts'); import harness as h
G=h.G; t='cmrg-hprc'; C=collections.Counter(); ex=collections.defaultdict(list)
for r in h.regions(t):
    n={i:[str(x) for x in np.load(f'{G}/feat/{i}/{t}/{r}.npz')['names']] for i in ('impgd','impgw','syng')}; m=h.mat('cmrg-hprc',r)
    C['regions']+=1; C['same names d w']+=n['impgd']==n['impgw']; C['graph cand']+=len(n['impgd']); C['syng cand']+=len(n['syng']); C['qv seqs']+=len(m.names)
    C['graph names = qv names']+=set(n['impgd'])==set(m.names)
    g=[h.split(x) for x in n['impgd']]; s=[h.split(x) for x in n['syng']]
    sg=[max(((min(b,y)-max(a,x),i) for i,(c2,x,y) in enumerate(g) if c2==c),default=(0,None)) for c,a,b in s]
    un=[i for i,(o,j) in enumerate(sg) if j is None or o<=0]; C['syng cand without graph cand']+=len(un)
    if un: ex['syng without graph'].append((r,len(un),len(n['syng']),len(n['impgd'])))
    k=collections.Counter(j for o,j in sg if o>0); C['graph cand with 1 syng']+=sum(v==1 for v in k.values()); C['graph cand with >1 syng']+=sum(v>1 for v in k.values()); z=len(g)-len(k); C['graph cand without syng']+=z
    if z: ex['graph without syng'].append((r,z,len(n['syng']),len(n['impgd'])))
    q=[m.ix(x) for x in n['impgd']]; C['graph cand without qv']+=sum(x is None for x in q); C['graph cand not 1:1 qv']+=len(set(q))!=len(q)
    q=[m.ix(x) for x in n['syng']]; C['syng cand without qv']+=sum(x is None for x in q)
    C['qv seqs not a graph cand']+=len(set(range(len(m.names)))-{m.ix(x) for x in n['impgd']})
    f=[min((b-a),0)+(o/max(b-a,g[j][2]-g[j][1])) for (o,j),(c,a,b) in zip(sg,s) if j is not None and o>0]; C['overlap under 0.9 of the longer']+=sum(x<.9 for x in f)
for k,v in C.items(): print(k,v,sep='\t')
for k,v in ex.items(): print(k,len(v),v[:12])
