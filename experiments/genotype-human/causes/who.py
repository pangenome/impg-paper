# which sequences are called in a region, per tool, wrong haplotypes only, and what the features say
import csv,collections,glob,sys
exec(open('where.py').read().split("t=sys.argv[1]")[0]); t,R=sys.argv[1:3]; P=collections.defaultdict(collections.Counter); Q=collections.defaultdict(list); N=collections.Counter(); T1=collections.defaultdict(collections.Counter); done=set()
for g in T[t]:
    for f in sorted(glob.glob(g)):
        for r in csv.DictReader(open(f),delimiter='\t'):
            n=nm(r['method'])
            if not n or r['region']!=R or r['sample'] in rel.get(t,()) or (n,r['sample']) in done or r['status']!='ok': continue
            done.add((n,r['sample']))
            for i in '12':
                q=float(r['QV_'+i]); N[n]+=1; Q[n].append(q); P[n][r['pred_'+i].split('(')[0],'ok' if q>33 else 'wrong']+=1
for n in P: 
    w={k:v for (k,s),v in P[n].items() if s=='wrong'}; q=sorted(Q[n]); print(n,'haplotypes',N[n],'wrong',sum(w.values()),'QV median',q[len(q)//2],'top wrong',sorted(w.items(),key=lambda x:-x[1])[:4])
