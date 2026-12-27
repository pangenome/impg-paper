import csv,collections,glob
csv.field_size_limit(10**9); O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'
Q=collections.defaultdict(lambda:[0,0]); L={}; gene={}; pred=collections.defaultdict(collections.Counter); wrong=collections.Counter(); people=collections.Counter()
for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
    r=x['region']; gene[r]=x['gene']; a,b=r.split('_')[-2:]; L[r]=int(b)-int(a); q=[v not in('','NA') and float(v)>33 for v in(x['QV_1'],x['QV_2'])]; z=Q[x['test'],x['program'],r]; z[0]+=sum(q); z[1]+=2; people[x['test'],x['program'],r]+=1; wrong[x['test'],x['program'],r]+=not all(q)
    if not all(q): pred[x['test'],x['program'],r].update({p.rsplit(':',1)[0].rsplit('#',1)[0] for p,k in((x['pred_1'],q[0]),(x['pred_2'],q[1])) if not k})
R=[r for t,p,r in Q if t=='cmrg-hprc' and p=='COSIGT']
for p in('FastGA','wfmash','COSIGT','SYNG'):
    tot=sum(Q['cmrg-hprc','Locityper',r][0]-Q['cmrg-hprc',p,r][0] for r in R); o=[]
    for lo,hi in((0,12000),(12000,30000),(30000,100000),(100000,10**9)):
        S=[r for r in R if lo<=L[r]<hi]; d=sum(Q['cmrg-hprc','Locityper',r][0]-Q['cmrg-hprc',p,r][0] for r in S); n=sum(Q['cmrg-hprc',p,r][1] for r in S); o.append(f'{lo//1000}-{hi//1000 if hi<10**9 else "end"} kb: {len(S)} regions, loss {d} ({100*d/tot:.0f}%), {100*d/n:.1f} of 100 haplotypes')
    print(p,'loss against Locityper',tot,'|',' | '.join(o))
g=next(r for r in gene if r=='chr16_81081641_81096825'); print('GCSH',gene[g],'63 people SYNG wrong',wrong['cmrg-hgsvc','SYNG',g],'of',people['cmrg-hgsvc','SYNG',g])
c=collections.Counter()
for f in glob.glob(O+'syng_my.cmrg-hgsvc.*.tsv'):
    for l in open(f):
        y=l.rstrip('\n').split('\t')
        if y[0]==g and y[2]=='True': c['own control: at least half of the reads' if float(y[11])>0 and float(y[10])/float(y[11])>=.5 else 'under half']+=1
print('GCSH, own control with the depth of all kept syncmers (columns seen, expected):',dict(c))
for nm in('PKN3','DRD4','ORC6'):
    for r in [r for r in gene if gene[r]==nm]:
        for t in('cmrg-hprc','cmrg-hgsvc','cmrg-new'):
            print(nm,r,t,{p:(wrong[t,p,r],people[t,p,r],pred[t,p,r].most_common(2)) for p in('FastGA','wfmash','COSIGT','SYNG')})
