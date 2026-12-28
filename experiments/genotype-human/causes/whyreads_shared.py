# "Not recruited" or "no reads" at the places that the rest of the person's assembly repeats. whyreads_lost.py knows a read that the recruitment did not take by a 31-mer that only the region has. A low syncmer without such a 31-mer within 87 bases (here: shared) has none, so whyreads_sum.py puts all its reads that are not there under "no reads".
# Here we count three 31-mers of each of them (bases 1, 17 and 33) in the whole read set and in the recruited reads. F = reads of the whole read set over the expected ones (copies in the person's whole assembly x reads per copy), R = recruited reads over the expected ones (copies in the region x reads per copy), both at most 1 and the median of the three 31-mers. Not recruited = F - R.
# Reads per copy: median of the person over 31-mers of other syncmers of the same regions that only the region has. Control: other syncmers of the same regions with 31-mers that the assembly also has elsewhere, F must be about 1. Reads of the whole read set: all the reads that the CRAM has at any place of GRCh38 (alternate, decoy and HLA sequences too) that holds one of the 31-mers. Check: full scans of three people.
# Low and deciding syncmers of every placed sample-region. whyreads_shared.py targets|places|count|full|table JOBS [PERSON,...], after targets: whyreads_scan.sh shared PERSON 1   output: shared/PERSON.pkl ((test, region) -> syncmers, reads not recruited over the expected, NaN = cannot tell), table on the screen
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor; import subprocess
B=W+'/shared'; REF=H+'/download/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa'; OF=[0,16,32]; CMAX=100; SET={t:'hprc' if t in('cmrg-hprc','sv-hprc','cmrg-new') else 'hgsvc' for t in TESTS}
def targets(a):
    s,JT=a; rng=np.random.default_rng(1); X=[]; KS=[]; IN=[]
    for t,J in JT:
        LO=pickle.load(open(f'{W}/lost/{t}/{s}.pkl','rb')); Q={}
        for r,v in pickle.load(open(f'{W}/place/{t}/{s}.pkl','rb')).items():
            if v[0]!='ok' or r not in LO: continue
            T,ids,called=v[4],v[5],v[6]; low=T[0]>0; dk=low&(called<T[I['k']])&(called.min()>=0)&(LO[r][2]==0)
            if dk.any(): Q[r]=(ids,dk,low)
        for r,(pr,tr,own,_,_),st,d in load(t,s,[(r,J[r]) for r in Q]):
            ids,dk,low=Q[r]; assert st=='ok' and (d['v']==ids).all(); o=np.flatnonzero(~low); S=seqs(OWN[t],r,own) if t in OWN else d['S']; c=np.sort(np.concatenate([codes(x,31) for x in S])) if S else np.zeros(0,np.int64)
            for i in np.concatenate([np.flatnonzero(dk),rng.choice(o,min(len(o),3*int(dk.sum())),replace=False)]):
                q=codes(d['sq'][i],31)[OF]
                if q.min()>=0: X.append((TESTS.index(t),r,int(i),bool(dk[i]))); KS.append(q); IN.append(np.searchsorted(c,q,'right')-np.searchsorted(c,q,'left'))
    KS=np.array(KS,np.int64).reshape(-1,3); L=np.unique(KS); L.astype(np.uint64).tofile(f'{B}/{s}.k31'); np.zeros(0,np.uint64).tofile(f'{B}/{s}.k63'); np.ones(len(L),np.uint8).tofile(f'{B}/{s}.flag'); pickle.dump((X,np.searchsorted(L,KS),np.array(IN,int).reshape(-1,3)),open(f'{B}/{s}.rows','wb')); return s,sum(x[3] for x in X),len(X),len(L)
def copies(s,st):   # copies in the whole assembly, contigs without a haplotype too
    f=f'{B}/{s}.{st}.c31'
    if not os.path.exists(f): return None
    c=np.fromfile(f,np.uint32).astype(int); u=f'{B}/{s}.unassigned.c31'; return c+np.fromfile(u,np.uint32) if st=='hgsvc' and os.path.exists(u) else c
def places(a):
    nm,ln,of,lb,lw,U=a; f=open(REF,'rb'); f.seek(of); y=f.read(ln+(ln-1)//lb*(lw-lb)).replace(b'\n',b'').upper(); assert len(y)==ln,(nm,ln,len(y)); o=[]
    for i in range(0,ln,1<<23): c=codes(y[i:i+(1<<23)+30].decode(),31); j=np.minimum(np.searchsorted(U,c),len(U)-1); o.append(np.flatnonzero(U[j]==c)+i)
    p=np.concatenate(o); g=np.split(p,np.flatnonzero(np.diff(p)>430)+1) if len(p) else []; return [(nm,max(int(x[0])-200,0),int(x[-1])+231) for x in g],len(p)
def cram(s):
    if s=='NA24385': return M+'/genotype-human-sv/reads/NA24385/realigned.bam'
    f=f'{M}/genotype-human-sv/cram/{s}.final.cram'; return f if os.path.exists(f) else f'{M}/genotype-human-cross/cram/{s}.final.cram'
def count(a):
    s,full=a; from whyreads_place import fasta; o=f'{B}/{s}.'+('full' if full else 'part')
    with open(o+'.log','w') as e:
        p=None if full else subprocess.Popen(['samtools','view','-u','-M','-L',B+'/places.bed','-T',REF,cram(s)],stdout=subprocess.PIPE,stderr=e); q=subprocess.run([W+'/whyreads_scan','reads','2' if full else '1',f'{B}/{s}',o,cram(s) if full else '-',REF],stdin=p.stdout if p else None,stderr=e); assert q.returncode==0 and (p is None or p.wait()==0),(s,'scan failed, see',o+'.log')
    if full: return s,0
    X,_,_=pickle.load(open(f'{B}/{s}.rows','rb')); L=np.fromfile(f'{B}/{s}.k31',np.uint64).astype(np.int64); Rc={}
    for t,r in sorted({x[:2] for x in X}):   # recruited reads that hold each 31-mer
        seen=set(); [seen.add(x) for u in recruited(TESTS[t],s,r) for x in fasta(u)]; y=[b for _,b in seen]; c=codes('N'.join(y),31); w=np.repeat(np.arange(len(y)),[len(b)+1 for b in y])[:len(c)]; j=np.minimum(np.searchsorted(L,c),len(L)-1); g=L[j]==c; Rc[t,r]=np.bincount(np.unique(w[g]*len(L)+j[g])%len(L),minlength=len(L)).astype(np.int32)
    pickle.dump(Rc,open(f'{B}/{s}.rec','wb')); return s,len(Rc)
def ratios(s,x='part'):
    X,KI,IN=pickle.load(open(f'{B}/{s}.rows','rb')); n=np.fromfile(f'{B}/{s}.{x}.c31',np.uint32).astype(float); Rc=pickle.load(open(f'{B}/{s}.rec','rb')); C=np.zeros(KI.shape)
    for st in('hprc','hgsvc'):
        c=copies(s,st); g=np.array([SET[TESTS[x[0]]]==st for x in X],bool)
        if g.any(): assert c is not None,(s,st); C[g]=c[KI[g]]
    use=(C>0)&(C<=CMAX)&(IN>0); N=n[KI]; dk=np.array([x[3] for x in X],bool); one=use&(C==IN)&~dk[:,None]; d=np.median(N[one]/C[one]) if one.any() else np.nan; rec=np.array([Rc[x[:2]][i] for x,i in zip(X,KI)]).reshape(-1,3).astype(float)
    with np.errstate(all='ignore'): F=np.where(use,N/(C*d),np.nan); R=np.where(use,rec/(IN*d),np.nan)
    ok=use.any(1); f=np.full(len(X),np.nan); q=f.copy(); f[ok]=np.nanmedian(F[ok],1); q[ok]=np.nanmedian(R[ok],1); return X,dk,f,q,(C>IN).all(1),d,int(one.sum()),KI,use
if __name__=='__main__':
    md,J_=sys.argv[1],int(sys.argv[2]); P=sys.argv[3].split(',') if len(sys.argv)>3 else open(W+'/people.txt').read().split(); os.makedirs(B,exist_ok=True); log(md,'people',len(P))
    with ProcessPoolExecutor(J_) as x:
        if md=='targets':
            A=collections.defaultdict(list)
            for t in TESTS:
                Z=collections.defaultdict(dict); [Z[s].__setitem__(r,v) for (r,s),v in sets(t).items()]; [A[s].append((t,v)) for s,v in Z.items() if s in P and os.path.exists(f'{W}/place/{t}/{s}.pkl') and os.path.exists(f'{W}/lost/{t}/{s}.pkl')]
            for s,a,b,c in x.map(targets,A.items()): log(s,'shared low and deciding syncmers',a,'with the controls',b,'different 31-mers',c)
        elif md=='places':
            U=set()
            for s in P:
                L=np.fromfile(f'{B}/{s}.k31',np.uint64).astype(np.int64); g=np.zeros(len(L),bool)
                for st in('hprc','hgsvc'): c=copies(s,st); g|=(c>0)&(c<=CMAX) if c is not None else False
                g.astype(np.uint8).tofile(f'{B}/{s}.flag'); U.update(L[g].tolist())
            U=np.array(sorted(U),np.int64); A=[(f[0],*map(int,f[1:5]),U) for f in(l.split('\t') for l in open(REF+'.fai'))]; A.sort(key=lambda a:-a[1]); R=[]; n=0
            for o,c in x.map(places,A): R+=o; n+=c
            open(B+'/places.bed','w').write(''.join(f'{a}\t{b}\t{c}\n' for a,b,c in sorted(R))); log('31-mers',len(U),'copies in GRCh38',n,'places',len(R),'bases',sum(c-b for _,b,c in R))
        elif md in('count','full'):
            for s,n in x.map(count,[(s,md=='full') for s in P]): log(s,'done, sample-regions',n)
        else:
            if P[0]!='all' and len(sys.argv)>3:   # check of the places against the whole read set
                for s in P: L=np.fromfile(f'{B}/{s}.flag',np.uint8)>0; a,b=(np.fromfile(f'{B}/{s}.{y}.c31',np.uint32)[L].astype(int) for y in('part','full')); print(f'{s} | 31-mers {L.sum()}, reads that hold one, whole read set {b.sum()}, places of GRCh38 {a.sum()} ({100*a.sum()/b.sum():.2f}%), 31-mers with under 90% of the reads {100*(a<.9*b).mean():.2f}%'); fa,fb=ratios(s)[2],ratios(s,'full')[2]; dk=ratios(s)[1]; g=dk&~np.isnan(fa); print(f'{s} | shared low and deciding syncmers {g.sum()}, mean F (at most 1) with the places {np.minimum(fa[g],1).mean():.3f}, with the whole read set {np.minimum(fb[g],1).mean():.3f}')
                sys.exit()
            S_=[]
            for s,o in zip(P,x.map(ratios,P)):
                X,dk,f,q,sh,d,m,_,_=o; out=collections.defaultdict(lambda:[[],[]])
                for i in np.flatnonzero(dk): y=out[TESTS[X[i][0]],X[i][1]]; y[0].append(X[i][2]); y[1].append(max(min(f[i],1)-min(q[i],1),0) if f[i]==f[i] else np.nan)
                pickle.dump({k:(np.array(a),np.array(b)) for k,(a,b) in out.items()},open(f'{B}/{s}.pkl','wb')); S_+=[(TESTS[X[i][0]],X[i][1],s,'shared, low and deciding' if dk[i] else '(control) other syncmers, 31-mers also elsewhere' if sh[i] else '(control) other syncmers, 31-mers only in the region',f[i],q[i]) for i in range(len(X))]; log(s,'reads per copy of a 31-mer',round(float(d),2),'from',m,'31-mers')
            for t in TESTS:
                for g in('shared, low and deciding','(control) other syncmers, 31-mers also elsewhere','(control) other syncmers, 31-mers only in the region'):
                    z=np.array([x[4:] for x in S_ if x[0]==t and x[3]==g],float).reshape(-1,2); k=~np.isnan(z[:,0]); y=np.minimum(z[k],1); print(f'{t} | {g} | syncmers {len(z)}, cannot tell {int((~k).sum())} | mean F {y[:,0].mean():.3f}, mean R {y[:,1].mean():.3f}, median F and R without the limit of 1 {np.median(z[k][:,0]):.3f} {np.median(z[k][:,1]):.3f} | not recruited (mean of F - R) {np.maximum(y[:,0]-y[:,1],0).mean():.3f}, in no read {1-y[:,0].mean():.3f}') if k.any() else print(t,'|',g,'| none')
    log('end')
