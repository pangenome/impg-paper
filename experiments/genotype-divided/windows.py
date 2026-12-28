# Windows of BBF (4 read sets, -d 25k) that are right with only one of two versions. Usage: windows.py CONTIGS_DIR V1 V2
import csv,sys
from collections import defaultdict
C,V1,V2=sys.argv[1:]
def rows(v):
    R=defaultdict(lambda:defaultdict(list))
    for r in csv.DictReader(open(f'{C}/yeast/{v}.25k/score/rows.tsv'),delimiter='\t'): R[r['sample'],r['window']][r['phase']].append(r)
    return R
ok=lambda v: any(all(r[c]=='True' for r in v) for c in ('ok_true1','ok_true2')); both=lambda P: len(P)==2 and all(ok(v) for v in P.values())
def cov(P): return min((sum(int(b)-int(a) for r in v for x in r['covered'].split(',') if x for a,b in [x.split('-')]) for v in P.values()),default=0)
A,B=rows(V1),rows(V2); D=defaultdict(dict); n=defaultdict(lambda:[0,0])
for q in A.keys()|B.keys():
    if not q[0].startswith('sim.'): continue
    a,b=both(A[q]),both(B[q])
    if a!=b: k=1 if b else -1; D[q[1]][q[0]]=k*max(cov(A[q]),cov(B[q])); n[q[0]][k<0]+=1
print('windows won, lost by read set',dict(n)); print('windows that change',len(D))
for w,x in sorted(D.items(),key=lambda t:-abs(sum(t[1].values()))): print(w,x,V1,'calls',{q:'/'.join(sorted({r['haplotype'] for v in A[q,w].values() for r in v})) for q in x},V2,'calls',{q:'/'.join(sorted({r['haplotype'] for v in B[q,w].values() for r in v})) for q in x})
