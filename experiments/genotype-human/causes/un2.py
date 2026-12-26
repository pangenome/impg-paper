import csv,collections
rel={'HG01891','HG03453'}; W={r['region']:r for r in csv.DictReader(open('why.tsv'),delimiter='\t')}
def load(p,m): return {(r['sample'],r['region']):r for r in csv.DictReader(open(p),delimiter='\t') if r['method']==m and r['sample'] not in rel and r['status']=='ok'}
O=load('cmrg-new.syng.score.tsv','syng.x'); N=load('unassigned/cmrg-new.syng.score.tsv','syng.x')
c=collections.Counter(k[1] for k in O if (O[k]['pred_1'],O[k]['pred_2'])!=(N[k]['pred_1'],N[k]['pred_2']) and not int(W[k[1]]['U_keys']))
# U contigs hit by the region (any length) in those regions
hits=collections.defaultdict(list)
for q in {x.split('_')[0] for x in c}|{'chr12','chr19','chr20'}:
    for l in open(f'one/q.{q}.bed'):
        f=l.split('\t')
        if '#U#' in f[0]: hits[f[3]].append((f[0],int(f[2])-int(f[1])))
for r,v in c.most_common():
    a,b=map(int,r.split('_')[1:]); k=collections.defaultdict(list)
    for n,l in hits[r]: k['#'.join(n.split('#')[:2])].append(round(l/(b-a),2))
    print(O[[x for x in O if x[1]==r][0]]['gene'],r,'calls changed',v,'| U labels hit twice or more (share of the region per hit)',{x:sorted(y)[::-1][:4] for x,y in k.items() if len(y)>1})
for r in ('chr12_132710539_132723521','chr19_912504_924160'):
    print('--',r,W[r]['keys_with_two_copies']); new=collections.Counter()
    for k in sorted(O):
        if k[1]==r:
            o,n=O[k],N[k]
            for i in '12':
                if (float(o['QV_'+i])>33)!=(float(n['QV_'+i])>33): new[n['pred_'+i].split(':')[0],'gain' if float(n['QV_'+i])>33 else 'loss',n['QV_'+i],o['QV_'+i]]+=1
    print(new.most_common(12))
