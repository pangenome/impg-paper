# sample-regions of the 14 worse CMRG regions where the corrected SYNG loses haplotypes: do the new calls include sequences labelled U, and how close are the scores
import csv,collections,re
def load(p,m):
    return {(r['sample'],r['region']):r for r in csv.DictReader(open(p),delimiter='\t') if r['method']==m}
O=load('../cmrg-hgsvc.syng.score.tsv','syng.x'); N=load('un64/cmrg-hgsvc.syng.score.tsv','syng.x')
h=lambda r:sum(r[q] not in ('','NA') and float(r[q])>33 for q in ('QV_1','QV_2')) if r['status']=='ok' else 0
W={r['region']:r for r in csv.DictReader(open('why.tsv'),delimiter='\t')}
A=collections.Counter(); R=collections.defaultdict(list)
for k in N:
    if k not in O or h(N[k])>=h(O[k]): continue
    n=N[k]; o=O[k]; new=[n['pred_'+i] for i in '12']; old=[o['pred_'+i] for i in '12']
    u=any('#U#' in x for x in new if x not in old); A['loss rows']+=1; A['new call has a U sequence' if u else 'new call without U']+=1; A['region with doubled U' if int(W[k[1]]['U_keys']) else 'other region']+=1
    R[k[1]].append((k[0],old,new,[o['QV_1'],o['QV_2']],[n['QV_1'],n['QV_2']],[n['true_1'],n['true_2']],u))
print(dict(A)); print(list(next(iter(N.values())).keys()))
for r,v in sorted(R.items(),key=lambda x:-len(x[1]))[:6]:
    print('==',r,N[v[0][0],r]['gene'],'rows',len(v),'with U',sum(x[-1] for x in v),'U_keys',W[r]['U_keys'])
    for x in v[:4]: print('  ',*x[:-1])
    print('  picked new:',collections.Counter(s for x in v for s in x[2] if s not in x[1]).most_common(4))
