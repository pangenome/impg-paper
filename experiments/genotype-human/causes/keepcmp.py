# regions still masked after the correction: scores without the mask (keep/), where that run exists
import csv,glob,collections,re
S=set(l.split()[1] for l in open('masked.list'))
rel={'HG01891','HG03453'}
def load(fs,m):
    return {(r['sample'],r['region']):sum(r[q] not in ('','NA') and float(r[q])>33 for q in ('QV_1','QV_2')) if r['status']=='ok' else 0 for f in fs for r in csv.DictReader(open(f),delimiter='\t') if r['method']==m and r['sample'] not in rel}
K=load(glob.glob('keep/*.score.tsv'),'syng.x'); A=load(['unassigned/cmrg-new.syng.score.tsv'],'syng.x'); L=load(['cmrg-new.loc.1.8.2--hd612981_0.score.tsv'],'loc.1.8.2--hd612981_0')
c=collections.Counter(); P=collections.defaultdict(collections.Counter)
for k in K:
    if k not in A or k not in L: continue
    g='still masked' if k[1] in S else 'others'; P[g].update(n=2,corrected=A[k],nomask=K[k],Locityper=L[k]); c[g,k[1]]+=1
for g,v in P.items(): print(g,'regions',sum(x[0]==g for x in c),dict(v))
