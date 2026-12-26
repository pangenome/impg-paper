# by region length: exact calls (0 edits), calls over QV 33, edits of the calls that are not exact. exact.py TEST FEATURES
import csv,collections,glob,sys,statistics as st
exec(open('where.py').read().split("t=sys.argv[1]")[0])
t,ff=sys.argv[1:3]; F={r['region']:float(r['length']) for r in csv.DictReader(open(ff),delimiter='\t')}
ln=lambda n:(lambda a:abs(int(a[1])-int(a[0])))(n.split('(')[0].rsplit(':',1)[1].split('-'))
E=collections.defaultdict(lambda:collections.defaultdict(list)); done=set()
for g in T[t]:
    for f in sorted(glob.glob(g)):
        for r in csv.DictReader(open(f),delimiter='\t'):
            n=nm(r['method']); k=(n,r['sample'],r['region'])
            if not n or k in done or r['sample'] in rel.get(t,()) or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
            done.add(k); L=F[r['region']]; c=next((x for x in(12000,20000,50000,200000) if L<x),10**9)
            for i in '12':
                q=float(r['QV_'+i]) if r['status']=='ok' and r['QV_'+i] not in('','NA') else 0; E[c][n].append((q,ln(r['true_'+i])*10**(-q/10)-.5))
print('##',t)
for c in sorted(E):
    print(f'length <{c}: '+'; '.join(f"{m} exact {100*sum(e<.5 for _,e in v)/len(v):.1f}% QV>33 {100*sum(q>33 for q,_ in v)/len(v):.1f}% <=5 edits {100*sum(e<5.5 for _,e in v)/len(v):.1f}% <=20 edits {100*sum(e<20.5 for _,e in v)/len(v):.1f}% median edits of the others {st.median([e for _,e in v if e>=.5] or [0]):.0f}" for m,v in ((m,E[c][m]) for m in('COSIGT','Locityper','FastGA','wfmash','SYNG') if m in E[c])))
