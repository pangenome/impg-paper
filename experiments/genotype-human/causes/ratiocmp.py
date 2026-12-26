import csv,sys,collections
def load(p):
    d={}
    for r in csv.DictReader(open(p),delimiter='\t'):
        if r['status'].startswith('truth_'): continue
        d[(r['sample'],r['region'])]=(r['status'],[float(r[k]) if r[k] not in ('','NA','.') else -1 for k in ('QV_1','QV_2')],r)
    return d
good=lambda q:sum(x>33 for x in q)
base,new=map(load,sys.argv[1:3])
print('sample-regions',len(base),len(new),'same keys',base.keys()==new.keys())
print('good haplotypes',sum(good(v[1]) for v in base.values()),sum(good(v[1]) for v in new.values()))
b=w=ch=0; per=collections.Counter()
for k in base:
    d=good(new[k][1])-good(base[k][1])
    b+=d>0; w+=d<0; per[k[1]]+=d
    ch+=(base[k][2]['pred_1'],base[k][2]['pred_2'])!=(new[k][2]['pred_1'],new[k][2]['pred_2'])
print('sample-regions better',b,'worse',w,'changed call',ch,'of',len(base))
print('regions better',sum(v>0 for v in per.values()),'worse',sum(v<0 for v in per.values()),'equal',sum(v==0 for v in per.values()))
g=next((c for c in base[next(iter(base))][2] if c=='gene'),None); gene={k[1]:v[2].get('gene','') for k,v in base.items()}
s=sorted(per.items(),key=lambda x:x[1]); print('most lost',[(gene[r] or r,v) for r,v in s[:6]]); print('most gained',[(gene[r] or r,v) for r,v in s[-6:][::-1]])
