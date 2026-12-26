# SYNG before and after the label correction, 34 new people: totals, classes of regions, changed haplotypes, largest changes, regions that changed without a U label
import csv,collections,os
rel={'HG01891','HG03453'}; W={r['region']:r for r in csv.DictReader(open('why.tsv'),delimiter='\t')}
def load(p,m,al=False): return {(r['sample'],r['region']):r for r in csv.DictReader(open(p),delimiter='\t') if r['method']==m and (al or r['sample'] not in rel)}
O=load('cmrg-new.syng.score.tsv','syng.x'); N=load('unassigned/cmrg-new.syng.score.tsv','syng.x'); L=load('cmrg-new.loc.1.8.2--hd612981_0.score.tsv','loc.1.8.2--hd612981_0'); F=load('cmrg-new.fastga.score.tsv','graph.x.fastga'); C=load('cmrg-new.cosigt.score.tsv','cosigt.fair')
hq=lambda r: sum(float(r[q])>33 for q in ('QV_1','QV_2')) if r and r['status']=='ok' else 0
B={(r['sample'],r['region']) for r in csv.DictReader(open('cmrg-new.best.tsv'),delimiter='\t') if r['status']=='ok' and r['sample'] not in rel}
cl=lambda r: 'U label twice' if int(W[r]['U_keys']) else 'real duplication' if W[r]['keys_with_two_copies'] else 'no label twice'
g=collections.defaultdict(collections.Counter)
for k in B:
    for c in (cl(k[1]),'all'):
        v=g[c]; v['reg',k[1]]=1; v['n']+=2
        for m,T in (('before',O),('after',N),('Locityper',L),('FastGA',F),('COSIGT',C)): v[m]+=hq(T.get(k))
for c,v in g.items(): print(c,'regions',sum(1 for x in v if isinstance(x,tuple)),'haplotypes',v['n'],*[f'{m} {v[m]} ({100*v[m]/v["n"]:.2f}%)' for m in ('before','after','Locityper','FastGA','COSIGT')])
d=collections.Counter(); up=dn=0; pc=collections.Counter(); st=collections.Counter()
for k in B:
    x=hq(N.get(k))-hq(O.get(k)); d[k[1]]+=x; up+=max(x,0); dn+=max(-x,0)
    st[(O[k]['status'],N[k]['status'])]+=1
    if (O[k]['pred_1'],O[k]['pred_2'])!=(N[k]['pred_1'],N[k]['pred_2']): pc[cl(k[1])]+=1
print('sample-regions up/down (haplotypes)',up,dn,'| calls changed by class',dict(pc),'| status',dict(st))
r=sorted(d.items(),key=lambda x:x[1]); G={k[1]:O[k]['gene'] for k in B}
lo=lambda q:sum(hq(L.get(k)) for k in B if k[1]==q)
f=lambda T,q:sum(hq(T.get(k)) for k in B if k[1]==q)
print('largest gains',[(G[q],q,f(O,q),f(N,q),lo(q)) for q,x in r[::-1][:15]]); print('largest losses',[(G[q],q,x,f(O,q),f(N,q),lo(q),cl(q)) for q,x in r[:12] if x<0])
print('regions up',sum(x>0 for x in d.values()),'down',sum(x<0 for x in d.values()),'equal',sum(x==0 for x in d.values()))
for q in ('chr16_31088411_31106221','chr16_46689018_46699019','chr16_81081641_81096825'): print(G[q],f(O,q),f(N,q),lo(q))
