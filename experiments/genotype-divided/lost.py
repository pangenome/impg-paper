import csv,sys
from collections import defaultdict,Counter
C,W=sys.argv[1:]
def rows(p):
    R=defaultdict(dict)
    for r in csv.DictReader(open(p+'/rows.tsv'),delimiter='\t'): R[r['sample'],r['window']][r['phase']]=r['haplotype']
    return {k:tuple(sorted(v.values())) for k,v in R.items()}
A,B,H=rows(f'{W}/25k/score'),rows(f'{C}/yeast/base.25k/score'),rows(f'{C}/yeast/half.25k/score')
ID=defaultdict(dict)
for r in csv.DictReader(open(f'{C}/yeast/half.25k/score/identity.tsv'),delimiter='\t'):
    if r['true_haplotype'].startswith('BBF'): ID[r['window']][r['true_haplotype']]=r
top=defaultdict(list)
for s in ('sim.2','sim.5','sim.10','sim.30'):
    for l in open(s+'.top.tsv'):
        if l[0]=='#': continue
        x=l.rstrip('\n').split('\t'); top[s,f'{x[2]}:{x[3]}-{x[4]}'].append((float(x[7]),tuple(sorted('#'.join(y.split('#')[:2]) for y in x[9].split(','))),x[10],x[12]))
n=Counter(); bp=Counter()
for l in open('lost.tsv'):
    s,w,a,b=l.rstrip().split('\t'); q=(s,w); t=top.get(q,[]); a,b=int(a),int(b)
    if a-b<1000: n['below 1 kb']+=1; bp['below 1 kb']+=a-b; continue
    f=lambda p: next(((i+1,round(x[0],4),x[3]) for i,x in enumerate(t) if x[1]==p),None)
    ra,rh=f(A.get(q)),f(H.get(q)); new=set(B.get(q,()))-set(A.get(q,()))
    div=any(';' in y and '#'.join(y.split('#')[:2]) in new for x in t for y in x[2].split(','))
    k=('divided' if div else 'whole', 'called pair scores higher' if ra and rh and rh[1]>ra[1] else 'equal score' if ra and rh and rh[1]==ra[1] else 'right pair scores higher (stitching)' if ra and rh else 'not listed')
    n[k]+=1; bp[k]+=a-b
    idn={T:{h:r[h] for h in sorted(set(A.get(q,()))|set(B.get(q,())))}|{'best':r['best']} for T,r in ID[w].items()}
    print(s,w.split('#')[-1],a-b,'| right',*A.get(q,()),ra,'| called',*B.get(q,()),rh,'|',idn)
for k in sorted(n,key=str): print(k,n[k],bp[k])
