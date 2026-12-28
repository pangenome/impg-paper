# Do the exact reads that SYNG counts already favour the true pair when a missing read does not count against a pair? Sum of reads on syncmers that only one of the two pairs has (or has more often). chk_vote.py JOBS
from chk_common import *; from concurrent.futures import ProcessPoolExecutor
def job(a):
    t,s=a; o=[]
    for r,x in pickle.load(open(f'{O}/base/{t}/{s}.pkl','rb')).items():
        if 'vote' in x: o.append((t,r,s,'reads missing' if x['bad'] and x['missing'] else 'other cause' if x['bad'] else 'right',*x['vote'],x['differ']))
    return o
Q=pickle.load(open(O+'/others.pkl','rb')); A=[(t,f[:-4]) for t in P4 for f in os.listdir(f'{O}/base/{t}')]; R=[]
with ProcessPoolExecutor(int(sys.argv[1])) as x: [R.extend(v) for v in x.map(job,A,chunksize=2)]
pickle.dump(R,open(O+'/vote.pkl','wb')); tot=collections.Counter()
for t in P4:
    for g in('reads missing','other cause','right'):
        v=[x for x in R if x[0]==t and x[3]==g and x[7]>0]; a=[x for x in v if x[4]>x[5]]; b=[x for x in v if x[6]>0]; eq=[x for x in v if x[4]==x[5]]; L=lambda z:sum(Q.get((t,'Locityper',x[2],x[1]),(0,))[0]==2 for x in z); lost=[x for x in v if not x[4]>x[5]]
        print(t,g,f'{len(v)} with two pairs that differ | more exact reads on what the true pair has more often than on what the called pair has more often: {len(a)} ({100*len(a)/max(1,len(v)):.1f}%), equal {len(eq)}, with each syncmer weighted by the difference in copies {len(b)} ({100*len(b)/max(1,len(v)):.1f}%) | Locityper right: {L(a)} of {len(a)} where the exact reads favour the true pair, {L(lost)} of {len(lost)} where not'); tot[g,'n']+=len(v); tot[g,'a']+=len(a); tot[g,'b']+=len(b); tot[g,'La']+=L(a); tot[g,'Ln']+=L(lost)
print(dict(tot))
