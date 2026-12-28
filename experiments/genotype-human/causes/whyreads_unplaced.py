# Recruited reads that bwa mem cannot place on the two true sequences (score under 30, options of whyreads_place.py): where would they lie? The mate that is placed and the median insert of the sample-region give the place.
# Count of these reads over the 63 bases of every syncmer of the true pair, against the expected reads. Also the share of the placed reads that hold a 31-mer that the person's assembly has only in the region: whyreads_lost.py can find a read that was not recruited only by such a 31-mer.
# And the DNA fragments that contain the 63 bases while their two reads lie on both sides of them: they show whether the DNA of the place is in the library where the reads miss (low syncmers with under half of the expected placed reads), against the expected number (median of all the syncmers of the true pair).
# Sample-regions as whyreads_align.py. whyreads_unplaced.py TEST JOBS   output: unplaced.TEST.pkl and one line per group
from whyreads_align import *; from whyreads_place import align,quals
def one(a):
    t,r,_,rows=a; o=[]
    for s,x in rows:
        for r_,(pr,tr,own,bad,cls),st_,d in load(t,s,[(r,x)]):
            if d is None: continue
            seen=set(); reads=[]
            for u in recruited(t,s,r):
                for h,y in fasta(u):
                    if (h,y) not in seen: seen.add((h,y)); reads.append((h,y))
            base=lambda h:h[:-2] if h[-2:] in('/1','/2') else h; mate={}; i=0
            while i<len(reads):
                n=2 if i+1<len(reads) and base(reads[i][0])==base(reads[i+1][0]) and reads[i][0]!=reads[i+1][0] else 1
                if n==2: mate[i]=i+1; mate[i+1]=i
                i+=n
            k31=np.fromfile(f'{W}/target/{s}.k31',np.uint64).astype(np.int64); uq=k31[np.fromfile(f'{W}/target/{s}.flag',np.uint8)>0]; c=codes('N'.join(y for _,y in reads),31); ow=np.repeat(np.arange(len(reads)),[len(y)+1 for _,y in reads])[:len(c)]; hs=np.bincount(ow[(c>=0)&(uq[np.minimum(np.searchsorted(uq,c),len(uq)-1)]==c)],minlength=len(reads))>0
            tmp=tempfile.mkdtemp(dir=W+'/tmp'); off=np.cumsum([0]+[len(x) for x in d['S']]); L=off[-1]; A={}
            for i,h,rv,p,cg,b in align(tmp,d['S'],reads):
                if h<0: A[i]=None; continue
                q=[(int(n),c) for n,c in CG.findall(cg)]; a0=p+off[h]; e0=a0+sum(n for n,c in q if c in 'MD'); A[i]=(h,rv,max(a0-(q[0][0] if q[0][1]=='S' else 0),off[h]),min(e0+(q[-1][0] if q[-1][1]=='S' else 0),off[h+1]))
            shutil.rmtree(tmp); ins=[]; cut=sum(i<j and (i not in A or j not in A) for i,j in mate.items()); PA=[(A[i],A[j]) if not A[i][1] else (A[j],A[i]) for i,j in mate.items() if i<j and A.get(i) and A.get(j) and A[i][0]==A[j][0] and A[i][1]!=A[j][1]]   # cut: bwa reads batches of 10 million bases, at the border of two batches a pair can be split and one of its reads has no number of its own
            ins=[b[3]-f[2] for f,b in PA if 0<b[3]-f[2]<2000]
            if not ins: continue
            FM=np.zeros(L+1)
            for f,b in PA:
                    if 0<b[3]-f[2]<2000 and b[2]>max(f[3]-62,f[2]): FM[max(f[3]-62,f[2])]+=1; FM[b[2]]-=1   # windows of 63 bases inside of the fragment that neither read covers
            I0=int(np.median(ins)); w=d['win']; low=d['low'][d['wid']]; dec=low&(d['called']<d['k'])[d['wid']]&(d['called'].min()>=0); O=np.zeros(L+1); U=np.zeros(L+1); H_=np.zeros(L+1); none=0; bad_=[]; Q=quals(t,s,r)
            for i,x in A.items():
                if x:
                    O[x[2]]+=1; O[max(x[3]-62,x[2])]-=1
                    if hs[i]: H_[x[2]]+=1; H_[max(x[3]-62,x[2])]-=1
                    continue
                q=Q.get(reads[i][0]); m=A.get(mate.get(i)); n=len(reads[i][1])
                if q and q[0].strip('!'): bad_.append(np.mean(np.frombuffer(q[0].encode(),np.uint8)<=45))
                if not m: none+=1; continue
                a0=max(m[2]+I0-n if not m[1] else m[3]-I0,off[m[0]]); e0=min(a0+n,off[m[0]+1])
                if e0-62>a0: U[a0]+=1; U[e0-62]-=1
            O,U,H_,FM=[np.cumsum(y)[:L] for y in(O,U,H_,FM)]; ms=np.median(O[w]); mf=np.median(FM[w]); few=low&(O[w]<.5*ms); o.append((grp(cls,bad),[(z.sum()*ms,O[w[z]].sum(),U[w[z]].sum(),H_[w[z]].sum()) for z in(dec,low,~low)],[(z.sum()*mf,FM[w[z]].sum(),z.sum()*ms,O[w[z]].sum()) for z in(few&dec,few,~low)],len(A),sum(x is None for x in A.values()),none,sum(bad_),len(bad_),cut))
    return o
if __name__=='__main__':
    t=sys.argv[1]; A,n=chosen(t); A=[(t,r,p,v[i:i+3]) for t,r,p,v in A for i in range(0,len(v),3)]; log('unplaced',t,n); R=[]
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for o in x.map(one,A): R+=o
    pickle.dump(R,open(f'{W}/unplaced.{t}.pkl','wb'))
    for g in('wrong, reads missing','wrong, other cause','right'):
        z=[x for x in R if x[0]==g]
        if not z: continue
        c=np.array([x[3:] for x in z],float).sum(0); s=np.array([x[1] for x in z]).sum(0); fm=np.array([x[2] for x in z]).sum(0)
        print(f'{t} | {g} | sample-regions {len(z)} | recruited reads {c[0]:.0f}, not placed {c[1]:.0f}, their mate neither {c[2]:.0f}, pairs left out because bwa split them {c[5]:.0f}, share of their bases with quality up to 12 {c[3]/max(c[4],1):.2f} | placed over expected, not placed but put there by the mate over expected, share of the placed reads with a 31-mer only of the region: '+', '.join(f'{a} syncmers {y[1]/max(y[0],1):.3f} {y[2]/max(y[0],1):.3f} {y[3]/max(y[1],1):.3f}' for a,y in zip(('low and deciding','low','other'),s)))
        print(f'{t} | {g} | places with under half of the expected placed reads: reads over the expected, DNA fragments that contain the 63 bases with their two reads outside over the expected: '+', '.join(f'{a} syncmers {y[3]/max(y[2],1):.3f} {y[1]/max(y[0],1):.3f}' for a,y in zip(('low and deciding','low','(control) all other'),fm)))
    log('end')
