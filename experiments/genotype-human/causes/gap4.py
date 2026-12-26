# regions where one label of the panel (sample#haplotype) holds two or more complete copies, against the others: SYNG, SYNG without the filter (when scored), Locityper, FastGA, wfmash, COSIGT
import csv,collections,os,sys
rel={'HG01891','HG03453'}
W={r['region']:r for r in csv.DictReader(open('why.tsv'),delimiter='\t')}
def load(t,m,d='.'):
    p=f'{d}/cmrg-new.{t}.score.tsv'
    return {(r['sample'],r['region']):sum(float(r[q])>33 for q in ('QV_1','QV_2')) for r in csv.DictReader(open(p),delimiter='\t') if r['method']==m and r['sample'] not in rel and r['status']=='ok'} if os.path.exists(p) else {}
T={'SYNG':load('syng','syng.x'),'Locityper':load('loc.1.8.2--hd612981_0','loc.1.8.2--hd612981_0'),'FastGA':load('fastga','graph.x.fastga'),'wfmash':load('wfmash','graph.x.wfmash'),'COSIGT':load('cosigt','cosigt.fair')}
K=load('syng','syng.x','keep'); done={k[1] for k in K}
g=collections.defaultdict(set)
for k in T['SYNG']:
    w=W[k[1]]; g['one label twice, U' if int(w['U_keys']) else 'one label twice, real duplication' if w['keys_with_two_copies'] else 'no label twice'].add(k[1])
for n,R in sorted(g.items()):
    for t,Q in (('all',R),('scored without filter',R&done)):
        ks=[k for k in T['SYNG'] if k[1] in Q]; h=2*len(ks)
        if not h: continue
        d=dict(T); 
        if t!='all': d['SYNG no filter']=K
        print(n,'|',t,'| regions',len(Q),'haplotypes',h,*[f'{m} {sum(v.get(k,0) for k in ks)} ({100*sum(v.get(k,0) for k in ks)/h:.1f}%)' for m,v in d.items()])
print('labels with two copies, regions:',collections.Counter(x for r in W.values() for x in r['keys_with_two_copies'].split(',') if x).most_common(12))
if K:
    d=collections.Counter()
    for k in K: d[k[1]]+=K[k]-T['SYNG'].get(k,0)
    print('largest changes without the filter:',[(r,v,W[r]['keys_with_two_copies'][:40]) for r,v in sorted(d.items(),key=lambda x:-abs(x[1]))[:16]])
