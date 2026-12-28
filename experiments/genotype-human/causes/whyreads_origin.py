# Where do the reads lie in the CRAM (GRCh38) that the recruitment did not take? Reads over the low syncmers that were not recruited (whyreads_lost.py), without those of another place of the assembly (whyreads_whole.py), by place of their alignment.
# "In the region" = the alignment starts in the region or up to 150 bases before it. The recruitment reads the BAM that we realigned as COSIGT does, not the CRAM. whyreads_origin.py JOBS   output: origin.txt, one line per test and group
from whyreads_lost import *; from whyreads_sum import SET,grp
N={'chr21_43034066_43189189':'CBS','chr22_15326560_15928214':'POTEH'}
def person(a):
    t,s=a; J=sets(t); WH=pickle.load(open(f'{W}/whole/{s}.{SET[t]}.pkl','rb')); L=pickle.load(open(f'{W}/lost/{t}/{s}.pkl','rb')); P=pickle.load(open(f'{W}/place/{t}/{s}.pkl','rb')); c=collections.Counter()
    for r,v in L.items():
        if v[5] is None or P[r][0]!='ok': c[t,'no reads or not scored',False,'','']+=1; continue
        _,ln,_,pq,og,h=v[5]; called,cp=P[r][6],P[r][4][I['k']]; dec=np.zeros(len(ln),bool)
        if called.min()>=0: dec[pq[0][(called<cp)[pq[1]]]]=True
        for o,f,d in zip(og,WH[t,r][1]>=10,dec): c[t,grp(J[r,s][4],J[r,s][3]),bool(d),N.get(r,'other regions'),'another place of the assembly' if f else o]+=1
    return a,c
if __name__=='__main__':
    A=collections.Counter()
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for a,c in x.map(person,[(t,os.path.basename(p)[:-4]) for t in TESTS[:4] for p in sorted(glob.glob(f'{W}/lost/{t}/*.pkl'))]): log(*a,'reads',sum(c.values())); A.update(c)
    for t in TESTS[:4]:
        log(t,'sample-regions without such a read or not scored',A[t,'no reads or not scored',False,'',''])
        for g in('wrong, reads missing','right'):
            for d,nm in((False,'low syncmers'),(True,'low and deciding syncmers')):
                for q in(None,'CBS','POTEH'):
                    z=collections.Counter(); [z.update({k[4]:v}) for k,v in A.items() if k[0]==t and k[1]==g and (k[2] or not d) and q in(None,k[3])]; f=z.pop('another place of the assembly',0); n=sum(z.values())
                    if n: print(f"{t} | {g} | {nm}{' | only '+q if q else ''} | reads of the place that were not recruited {n} (left out, they fit another place of the assembly better: {f}) | in the CRAM: "+', '.join(f'{o} {v} ({100*v/n:.1f}%)' for o,v in z.most_common()))
    log('end')
