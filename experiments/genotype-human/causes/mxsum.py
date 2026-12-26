# every wrong sample-region of every program by cause, and how many haplotypes (QV > 33) Locityper 1.8.2 and COSIGT have right there and the program has not
import csv,collections,glob,statistics as st,sys
csv.field_size_limit(10**9); exec(open('where.py').read().split("t=sys.argv[1]")[0]); TS=['cmrg-hprc','cmrg-5X','cmrg-2X','cmrg-1X','cmrg-hgsvc','sv-hgsvc','sv-hprc','cmrg-new','sv-new']
R={}
for f in glob.glob('mx.*.tsv'):
    _,al,p=f[:-4].split('.')
    for l in open(f):
        x=l.rstrip('\n').split('\t')
        if al=='SYNG': r,s,b,k,*v=x; t=p
        else: t,r,s,k,*v=x
        c=k
        if k=='visible':
            a,b,c1,d=map(float,v[:4]); m=b>0 and a/b<.5; e=d>0 and c1/d>=.5; c='missing and extra reads' if m and e else 'missing reads' if m else 'extra reads' if e else 'reads favour the true pair'
        R[al,t,s,r]=c
from concurrent.futures import ProcessPoolExecutor
SY={'cmrg-hgsvc':'un64/cmrg-hgsvc.syng.score.tsv','sv-hgsvc':'un64/sv-hgsvc.syng.score.tsv','cmrg-new':'unassigned/cmrg-new.syng.score.tsv'}   # calls after the label correction, as mxsyng.py
def rd(a):
    t,f,only=a; o={}
    for r in csv.DictReader(open(f),delimiter='\t'):
        n=nm(r['method'])
        if n is None or (only and n!='SYNG') or r['status'].startswith('truth_') or r['true_1'] in('','NA') or 'did not finish' in r['status']: continue
        o.setdefault((t,n,r['sample'],r['region']),sum(r[k] not in('','NA') and float(r[k])>33 for k in('QV_1','QV_2')))
    return o
Q={}
with ProcessPoolExecutor(16) as x:
    for o in x.map(rd,[(t,f,True) for t,f in SY.items()]+[(t,f,False) for t in TS for g in T[t] for f in sorted(glob.glob(g))]):
        for k,v in o.items(): Q.setdefault(k,v)
print(sorted({k[1] for k in Q}))
loc=next((n for n in {k[1] for k in Q} if '1.8.2' in n or n=='Locityper'),None); O=['masked','weight0','same','no candidate','no pack or candidate','call not found','missing reads','missing and extra reads','extra reads','reads favour the true pair']
for al in('FastGA','wfmash','SYNG'):
    for t in TS:
        C=collections.Counter(); L=collections.Counter(); K=collections.Counter()
        for (a,b,s,r),c in R.items():
            if (a,b)!=(al,t): continue
            C[c]+=1; me=Q.get((t,al,s,r),0); L[c]+=max(0,Q.get((t,loc,s,r),0)-me); K[c]+=max(0,Q.get((t,'COSIGT',s,r),0)-me)
        if C: print(flush=True,*[al,t,'wrong',sum(C.values()),'| '+', '.join(f'{c} {C[c]} (L {L[c]}, C {K[c]})' for c in O if C[c])])
