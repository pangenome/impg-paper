# Do whole reads that may have differences tell the true pair from the pair that SYNG called? We align the recruited reads of every wrong sample-region of the class "reads missing" to the two true and to the two called sequences (bwa mem 0.7.18 -p -c 500, best alignment of a read, score 0 when it has none)
# and sum the score with the true pair minus the score with the called pair over the reads: above 0 = the reads favour the true pair. Reads by the differences and clipped bases of their better alignment of the two: none, 1 to 4, 5 to 9 (limits of Locityper for 150 bases), 10 or more.
# Control: the same sum where another program (both haplotypes with QV over 33, others.pkl) is right and where it is wrong. whyreads_vote.py TEST JOBS   output: vote.TEST.pkl and the table on the screen (JOBS 0: only the table, from the stored vote.TEST.pkl)
from whyreads_align import *
CL=('no difference','1 to 4','5 to 9','10 or more'); PG=('Locityper','Locityper, alignments only','Locityper, read depth only','COSIGT','FastGA','wfmash')
def one(a):
    t,r,rows=a; o=[]; tmp=tempfile.mkdtemp(dir=W+'/tmp'); base=lambda h:h[:-2] if h[-2:] in('/1','/2') else h
    for s,(pr,tr,own,bad,cls) in rows:
        S,C=seqs(PANEL.get(t,t),r,tr),seqs(PANEL.get(t,t),r,pr)
        if S is None or C is None: o.append((r,s,None)); continue
        seen=set(); rd=[]; i=0
        for u in recruited(t,s,r):
            for h,y in fasta(u):
                if (h,y) not in seen: seen.add((h,y)); rd.append((h,y))
        with open(tmp+'/q.fa','w') as w:
            while i<len(rd): n=2 if i+1<len(rd) and base(rd[i][0])==base(rd[i+1][0]) and rd[i][0]!=rd[i+1][0] else 1; [w.write(f'>{i}\n{rd[i+j][1]}\n') for j in range(n)]; i+=n
        M_=[]
        for nm,q in(('t',S),('c',C)):
            with open(f'{tmp}/{nm}.fa','w') as w: [w.write(f'>{i}\n{y}\n') for i,y in enumerate(q)]
            x=subprocess.run([W+'/bwa','index','-p',f'{tmp}/{nm}',f'{tmp}/{nm}.fa'],capture_output=True); assert x.returncode==0,x.stderr[-300:]; M_.append(mem(f'{tmp}/{nm}',tmp+'/q.fa',len(rd))[0])
        A,B=M_; d=np.maximum(A[:,0],0)-np.maximum(B[:,0],0); e=np.minimum(np.where(A[:,0]>=0,A[:,4],10**6),np.where(B[:,0]>=0,B[:,4],10**6)); g=e<10**6; c=np.digitize(e[g],[1,5,10]); d=d[g]
        o.append((r,s,np.stack([np.bincount(c,minlength=4),np.bincount(c,weights=d,minlength=4),np.bincount(c[d>0],minlength=4),np.bincount(c[d<0],minlength=4)])))
    shutil.rmtree(tmp); return o
if __name__=='__main__':
    t=sys.argv[1]; J=sets(t); B=collections.defaultdict(list); [B[r].append((s,v)) for (r,s),v in sorted(J.items()) if v[4].startswith('missing')]; A=[(t,r,v[i:i+4]) for r,v in B.items() for i in range(0,len(v),4)]; A.sort(key=lambda x:-len(x[2])*os.path.getsize(f'{W}/seq/{PANEL.get(t,t)}/{x[1]}.fa')); log('vote',t,'parts',len(A),'sample-regions',sum(map(len,B.values()))); R=[]
    if sys.argv[2]=='0': R=pickle.load(open(f'{W}/vote.{t}.pkl','rb'))
    else:
        with ProcessPoolExecutor(int(sys.argv[2])) as x:
            for o in x.map(one,A): R+=o
        pickle.dump(R,open(f'{W}/vote.{t}.pkl','wb'))
    ok=[x for x in R if x[2] is not None]; Q=pickle.load(open(W+'/others.pkl','rb')); V=np.array([x[2] for x in ok]); a=V[:,1].sum(1); n=len(ok); log('end',t,'sample-regions',len(R),'without a called or true sequence',len(R)-n)
    f=lambda x:f'{int((x>0).sum())} of {len(x)} ({100*(x>0).mean():.1f}%)' if len(x) else '-'
    print(f'{t} | the reads favour the true pair in {f(a)} | only the reads without a difference {f(V[:,1,0])}, only the reads with 1 to 4 differences {f(V[:,1,1])}, 5 to 9 {f(V[:,1,2])}, 10 or more {f(V[:,1,3])}, all with a difference {f(V[:,1,1:].sum(1))}, up to 9 {f(V[:,1,:3].sum(1))}')
    print(f'{t} | reads that score better with the true pair, with the called pair, sum of the score difference: '+', '.join(f'{c} {V[:,2,i].sum():.0f} {V[:,3,i].sum():.0f} {V[:,1,i].sum():.0f}' for i,c in enumerate(CL))+(f' | part of the sum from reads with differences {100*V[:,1,1:].sum()/V[:,1].sum():.1f}%' if V[:,1].sum()>0 else ' | the sum over all sample-regions favours the called pair'))
    for p in PG:
        y=np.array([Q.get((t,p,x[1],x[0]),-1) for x in ok]); g=y==2; b=(y>=0)&~g; print(f'{t} | {p} | not run in this test') if (y<0).all() else print(f'{t} | {p} | right in {g.sum()}: the reads favour the true pair in {f(a[g])}, median sum {np.median(a[g]) if g.any() else np.nan:.0f} | wrong in {b.sum()}: {f(a[b])}, median sum {np.median(a[b]) if b.any() else np.nan:.0f} | no row {int((y<0).sum())}')
    big={'cmrg':'chr21_43034066_43189189','sv':'chr22_15326560_15928214'}[t.split('-')[0]]; n4=('Locityper','COSIGT','FastGA','wfmash')   # the region with the most missing reads (CBS, POTEH) apart
    for nm,z in((f'only {big}',[x for x in R if x[0]==big]),(f'without {big}',[x for x in R if x[0]!=big])):
        y=np.array([x[2][1] for x in z if x[2] is not None]); w=np.array([[Q.get((t,p,x[1],x[0]),-1)==2 for p in n4] for x in z]); print(f'{t} | {nm} | sample-regions {len(z)} | the reads favour the true pair in {f(y.sum(1))}, only the reads without a difference {f(y[:,0])} | both haplotypes good: '+', '.join(f'{p} {c}' for p,c in zip(n4,w.sum(0)))+f', none of the four {int((~w.any(1)).sum())}')
    open(f'{W}/vote.{t}.done','w').write('0\n')
