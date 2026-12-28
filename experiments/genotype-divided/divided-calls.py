# Calls of BBF (4 read sets): are divided haplotypes wrong more often than whole ones, and does the score favour them? contigs = every contig written
import csv,sys
from collections import defaultdict,Counter
C,W=sys.argv[1:]
def rows(p):
    R=defaultdict(lambda:defaultdict(list))
    for r in csv.DictReader(open(p+'/rows.tsv'),delimiter='\t'): R[r['sample'],r['window']][r['phase']].append(r)
    return R
ok=lambda v: any(all(r[c]=='True' for r in v) for c in ('ok_true1','ok_true2'))
ID=defaultdict(dict)
for r in csv.DictReader(open(f'{C}/yeast/contigs.25k/score/identity.tsv'),delimiter='\t'):
    if r['true_haplotype'].startswith('BBF'): ID[r['window']][r['true_haplotype']]=r
A,H=rows(f'{W}/25k/score'),rows(f'{C}/yeast/contigs.25k/score')
size=lambda w:(lambda x:int(x[1])-int(x[0]))(w.split(':')[1].split('-'))
D=defaultdict(set)   # window: haplotypes that are divided there, from every read set
for q,P in H.items():
    for v in P.values():
        if len(v)>1: D[q[1]].add(v[0]['haplotype'])
n=Counter(); m=Counter()
for q,P in H.items():
    if not q[0].startswith('sim.') or size(q[1])<10000: continue
    for v in P.values(): n['divided' if len(v)>1 else 'whole','right' if ok(v) else 'wrong']+=1
    if len({h for h in D[q[1]]}):
        m['windows with a divided haplotype, read sets']+=1
        for name,R in (('paper',A),('contigs',H)):
            m[name,'both right']+= len(R[q])==2 and all(ok(v) for v in R[q].values())
            for v in R[q].values(): m[name,'divided haplotype called' if v[0]['haplotype'] in D[q[1]] else 'whole haplotype called','right' if ok(v) else 'wrong']+=1
print('calls of windows of 10 kb or more, BBF, 4 read sets',dict(n)); [print('  ',k,m[k]) for k in sorted(m,key=str)]
# how often a divided haplotype is the best one or within 0.001 of it, over the windows of 10 kb or more
b=Counter()
for w,hs in D.items():
    if size(w)<10000: continue
    for T,r in ID[w].items():
        for h in hs: b['divided, within 0.001 of the best' if float(r['best'])-float(r[h])<=0.001 else 'divided, not']+=1
        for h in ('ABA#0','AIC#0','AIS#1','AIS#2','CIH#1','CIH#2','S288C#0'):
            if h not in hs and r.get(h) not in (None,'','NA'): b['whole, within 0.001 of the best' if float(r['best'])-float(r[h])<=0.001 else 'whole, not']+=1
print(dict(b),'windows',sum(size(w)>=10000 for w in D))
