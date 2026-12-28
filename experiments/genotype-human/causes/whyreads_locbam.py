# Does Locityper see the reads that our recruitment did not take? It chooses its reads by their k-mers from a BAM (100-locityper.sh reads) that also has the pairs of a background region and of every contig under 10 Mb. Reads over the low syncmers that were not recruited (whyreads_lost.py), without those of another place
# (whyreads_whole.py), looked up by their bases in that BAM. Test cmrg-hprc (38 people). whyreads_locbam.py JOBS   output: locbam.pkl and one line per group
import subprocess; from whyreads_lost import *; from whyreads_sum import SET,grp
B=M+'/genotype-human-locityper/cmrg-hprc/reads'
def person(s):
    t='cmrg-hprc'; J=sets(t); WH=pickle.load(open(f'{W}/whole/{s}.{SET[t]}.pkl','rb')); L=pickle.load(open(f'{W}/lost/{t}/{s}.pkl','rb')); P=pickle.load(open(f'{W}/place/{t}/{s}.pkl','rb')); q=[]
    for r,v in L.items():
        if v[5] is None: continue
        if P[r][0]!='ok': continue
        _,ln,_,pq,og,h=v[5]; called,cp=P[r][6],P[r][4][I['k']]; dec=np.zeros(len(ln),bool)
        if called.min()>=0: dec[pq[0][(called<cp)[pq[1]]]]=True
        g=grp(J[r,s][4],J[r,s][3]); q+=[(g,o,int(x),bool(d)) for o,x,f,d in zip(og,h.tolist(),WH[t,r][1]>=10,dec) if not f]
    want={x[2] for x in q}; hit=set(); n=0; p=subprocess.Popen(['samtools','view','-F','0x900',f'{B}/{s}/realigned.bam'],stdout=subprocess.PIPE,text=True)
    for l in p.stdout:
        n+=1; y=h8(l.split('\t',10)[9])
        if y in want: hit.add(y)
    assert p.wait()==0; return s,n,collections.Counter((g,d,o,x in hit) for g,o,x,d in q)
if __name__=='__main__':
    P=sorted(os.path.basename(p)[:-4] for p in glob.glob(W+'/lost/cmrg-hprc/*.pkl')); A=collections.Counter()
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for s,n,a in x.map(person,P): log(s,'reads in the BAM',n,'searched',sum(a.values()),'found',sum(v for k,v in a.items() if k[3])); A.update(a)
    pickle.dump(A,open(W+'/locbam.pkl','wb'))
    for g in('wrong, reads missing','wrong, other cause','right'):
        for d,nm in((None,'low syncmers'),(True,'low and deciding syncmers')):
            z=collections.defaultdict(lambda:[0,0]); [(z[k[2]].__setitem__(int(k[3]),z[k[2]][int(k[3])]+v)) for k,v in A.items() if k[0]==g and (d is None or k[1])]; a=sum(v[0]+v[1] for v in z.values()); b=sum(v[1] for v in z.values()); print(f'cmrg-hprc | {g} | {nm} | reads of the place that were not recruited {a}, in the BAM of Locityper {b} ({100*b/max(a,1):.1f}%) | by place in the CRAM: '+', '.join(f'{o} {v[1]} of {sum(v)}' for o,v in sorted(z.items(),key=lambda y:-sum(y[1]))))
    log('end')
