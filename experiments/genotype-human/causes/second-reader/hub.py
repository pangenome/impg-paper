# PKN3, DRD4, ORC6: which sequences are called wrongly how often, per program and test, from the score files (own table qv.tsv)
import csv,collections
csv.field_size_limit(10**9); O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; C=collections.defaultdict(collections.Counter); P=collections.defaultdict(set)
for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
    if x['gene'] not in('PKN3','DRD4','ORC6') or x['program'] in('SYNGold',) or x['test'] not in('cmrg-hprc','cmrg-hgsvc') or x['status']!='ok': continue
    for p,q in((x['pred_1'],x['QV_1']),(x['pred_2'],x['QV_2'])):
        if float(q)<=33: k=p.rsplit(':',1)[0].rsplit('#',1)[0]; C[x['gene'],x['test'],x['program']][k]+=1; P[x['gene'],x['test'],x['program'],k].add(x['sample'])
for k in sorted(C): print(*k,'wrong haplotypes',sum(C[k].values()),'| most often',[(n,c,f'{len(P[(*k,n)])} people') for n,c in C[k].most_common(3)])
