# why impg loses against a rival: type of the wrong call on every sample-region where the rival has more haplotypes over QV 33, next to all sample-regions. whycls.py TEST
import csv,collections,glob,sys,statistics as st
exec(open('where.py').read().split("t=sys.argv[1]")[0])
t=sys.argv[1]; C=collections.defaultdict(dict); hq=lambda x:x not in('','NA') and float(x)>33
ln=lambda n:(lambda a:abs(int(a[1])-int(a[0])))(n.split('(')[0].rsplit(':',1)[1].split('-')) if ':' in n else None
for g in T[t]:
    for f in sorted(glob.glob(g)):
        for r in csv.DictReader(open(f),delimiter='\t'):
            n=nm(r['method'])
            if n and r['sample'] not in rel.get(t,()) and r['true_1'] not in('','NA') and r['true_2'] not in('','NA') and r['status']=='ok': C[n][r['sample'],r['region']]=r
B={}
if t.endswith('new'):
    for r in csv.DictReader(open(f'{t}.best.tsv'),delimiter='\t'):
        if r['status']=='ok': B.setdefault((r['sample'],r['region']),[]).append(float(r['QV_best']))
def cls(a,b):
    p=[a['pred_1'],a['pred_2']]; q=[b['pred_1'],b['pred_2']]; o=[]
    o.append('same sequence twice' if p[0]==p[1] and q[0]!=q[1] else 'two sequences')
    bad=[i for i in '12' if not hq(a['QV_'+i])]; d=[abs(ln(a['pred_'+i])-ln(a['true_'+i])) for i in bad if ln(a['pred_'+i]) and ln(a['true_'+i])]
    m=max(d) if d else 0; o.append('length off by 50+' if m>=50 else 'length off by 1-49' if m else 'same length')
    w=min(float(a['QV_'+i]) if a['QV_'+i] not in('','NA') else 0 for i in bad); o.append('QV>25' if w>25 else 'QV 17-25' if w>17 else 'QV<=17'); return o
print('##',t)
for A in('FastGA','wfmash','SYNG'):
    for R in('Locityper','COSIGT'):
        c=collections.Counter(); n=0; net=0
        for k in C[A].keys()&C[R].keys():
            a,b=C[A][k],C[R][k]; x=sum(hq(b['QV_'+i]) for i in '12')-sum(hq(a['QV_'+i]) for i in '12'); net+=x
            if x>0: n+=1; c.update(cls(a,b))
        print(f"{A} vs {R}: net {net}, sample-regions lost {n}: "+', '.join(f"{k} {v} ({100*v/n:.0f}%)" for k,v in sorted(c.items())) if n else '')
