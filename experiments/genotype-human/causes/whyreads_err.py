# What kind of differences do the reads have over the low syncmers? Rate per base, strand, position in the read, base quality, kind and sequence context, against the other syncmers of the same people. whyreads_err.py TEST JOBS   output: err.TEST.pkl and the tables on the screen
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor; from whyreads_sum import grp,chance,ctx,CTX; from scipy.stats import fisher_exact
def sub(T):   # tandem repeats by GC (under 50%, 50 to 65%, 65 to 80%, 80% or more) x period (2 to 9, 10 to 24, 25 to 60, 61 to 100 bases), -1 = no tandem repeat
    c=ctx(T); g=np.digitize(T[I['GC']],[.5,.65,.8]); p=np.digitize(T[I['period']],[10,25,61]); return np.where(c==0,g*4+p,-1)
def person(p):
    s=os.path.basename(p)[:-4]; A=collections.defaultdict(lambda:0.); Y={}
    for r,v in pickle.load(open(p,'rb')).items():
        if v[0]!='ok': continue
        _,bad,cls,e,T,ids,called,(BT,FB),ID,BA,km,info=v; g=grp(cls,bad); k=T[I['k']]; low=T[0]>0; dec=(called<k)&(called.min()>=0); c=ctx(T); E=e*k; N=T[I['N']]
        for q,x in(('BT',BT),('FB',FB),('ID',ID),('BA',BA),('n',1)): A[g,q]=A[g,q]+x
        for nm,m in(('all',np.ones(len(k),bool)),('deciding',dec)):
            A[g,'ctx',nm]=A[g,'ctx',nm]+np.stack([np.bincount(c[m],weights=x[m],minlength=6) for x in(np.ones(len(k)),low,E,N,np.where(low,E-N,0),T[I['S']],T[I['exact']],T[I['events']])])
            u=sub(T); u_=m&(u>=0); A[g,'sub',nm]=A[g,'sub',nm]+np.stack([np.bincount(u[u_],weights=x[u_],minlength=16) for x in(np.ones(len(k)),low,E,N,np.where(low,E-N,0),T[I['S']],T[I['exact']],T[I['events']])])
            for l,x in((1,low&m),(0,~low&m)): A[g,'str',nm,l]=A[g,'str',nm,l]+np.array([T[I[q]][x].sum() for q in('S_fw','exact_fw','S_rv','exact_rv','S_G','exact_G','S_C','exact_C')])
        # one strand only: syncmers with at least 5 reads on both strands and errors in at least a fourth of the reads, share of reads without a difference on one strand against the other, against reads dealt out to the strands at random
        a,b,x,y=[T[I[q]] for q in('S_fw','exact_fw','S_rv','exact_rv')]; u=(a>=5)&(x>=5)&((b+y)<.75*(a+x)); rng=np.random.default_rng(len(k)); 
        for l in(1,0):
            w=np.flatnonzero(u&(low==l)&((b+y)>0))
            if len(w)>300: w=rng.choice(w,300,replace=False)
            if len(w):
                f=lambda b1:np.abs(b1/a[w]-(b[w]+y[w]-b1)/x[w]); h=rng.hypergeometric((b+y)[w].astype(int),(a+x-b-y)[w].astype(int),a[w].astype(int)); A[g,'one strand',l]=A[g,'one strand',l]+np.array([len(w),f(b[w]).sum(),f(h).sum(),(f(b[w])>=.5).sum(),(f(h)>=.5).sum()],float)
        n2=a+x; v_=n2>=6   # reads on the weaker strand, against a binomial draw
        for l in(1,0):
            w=np.flatnonzero(v_&(low==l)); h=rng.binomial(n2[w].astype(int),.5); A[g,'weaker strand',l]=A[g,'weaker strand',l]+np.array([len(w),n2[w].sum(),np.minimum(a,x)[w].sum(),np.minimum(h,n2[w]-h).sum(),(np.minimum(a,x)[w]<.2*n2[w]).sum(),(np.minimum(h,n2[w]-h)<.2*n2[w]).sum()],float)
        Y[r]=(g,ids,k.astype(np.float32),(N/e).astype(np.float32),(T[I['S']]/max(np.median(T[I['S']]/k),1e-9)).astype(np.float32),low,dec)
    return s,dict(A),Y
def rate(x,ax): z=x.sum(ax); return 1000*z[1]/np.maximum(z[0],1)
if __name__=='__main__':
    t=sys.argv[1]; F=sorted(glob.glob(f'{W}/place/{t}/*.pkl')); A=collections.defaultdict(lambda:0.); Y={}; PR=collections.defaultdict(list)
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for s,a,y in x.map(person,F):
            Y[s]=y; [A.__setitem__(k,A[k]+v) for k,v in a.items()]
            for (g,*q),v in a.items():
                if q==['BT']: b=v.reshape(2,2,-1).sum(2); PR[g].append((b[1,1]/max(b[0,1],1),b[1,0]/max(b[0,0],1),b[0,1]))
    pickle.dump(dict(A),open(f'{W}/err.{t}.pkl','wb')); log(t,'people',len(F)); r1=lambda x:' '.join(f'{y:.1f}' for y in x)
    for g in('wrong, reads missing','wrong, other cause','right'):
        if (g,'n') not in A: continue
        print(f'## {t} | {g} | sample-regions {int(A[g,"n"])}'); B=A[g,'BT'].reshape(2,2,3,10,2,4); D=A[g,'ID'].reshape(2,2,3,10); P=A[g,'BA'].reshape(2,4,10)
        for l,nm in((1,'low'),(0,'other')):
            x=B[:,l]; q=x.sum((1,2,3)); print(f'{nm} syncmers: bases {int(x[0].sum())}, substitutions per 1000 bases {rate(x,(1,2,3,4)):.2f} | read carries the G-rich strand, neutral, C-rich strand {r1(rate(x,(2,3,4)))} | by tenth of the read {r1(rate(x,(1,3,4)))} | first, second half of the read {r1(rate(x.sum((1,3,4)).reshape(2,2,5),2))} | first, second mate {r1(rate(x,(1,2,4)))} | by quality unknown, up to 12, 13 to 25, over 25 {r1(rate(x,(1,2,3)))}, share of the bases {" ".join(f"{100*y/q[0].sum():.1f}%" for y in q[0])}, share of the substitutions {" ".join(f"{100*y/max(1,q[1].sum()):.1f}%" for y in q[1])} | insertions {1000*D[0,l].sum()/x[0].sum():.3f}, deletions {1000*D[1,l].sum()/x[0].sum():.3f} per 1000 bases')
        pr=np.array([x for x in PR[g] if x[2]>=1000]); print(f'   substitutions per base higher over the low syncmers than over the other ones in {int((pr[:,0]>pr[:,1]).sum())} of {len(pr)} people, median ratio {np.median(pr[:,0]/np.maximum(pr[:,1],1e-9)):.1f}, smallest {np.min(pr[:,0]/np.maximum(pr[:,1],1e-9)):.1f}')
        z=1000*P[1]/np.maximum(P[0],1)
        for i,nm in enumerate(('bases read before the low ones','low bases','bases read after the low ones','reads that cover no low syncmer')): print(f'   substitutions per 1000 bases by tenth of the read, {nm}: '+' '.join(f'{a:.1f}' if b>=1000 else '-' for a,b in zip(z[i],P[0,i])))
        FB=A[g,'FB'].reshape(2,7,4)
        for l,nm in((1,'low'),(0,'other')): print(f'   clipped bases, {nm} (share with quality unknown, up to 12, 13 to 25, over 25): '+', '.join(f'{c} {int(FB[l,i].sum())} ({" ".join(f"{100*y/max(FB[l,i].sum(),1):.0f}%" for y in FB[l,i])})' for i,c in enumerate(('-','shift of 1 to 5 bases','shift of 6 to 120 bases','bad bases','other good bases','quality unknown','same cut in half of the reads')) if i))
        for nm in('all','deciding'):
            c=A[g,'ctx',nm]
            for i,x in enumerate(CTX): print(f'   context, {nm} | {x}: syncmers {100*c[0,i]/max(c[0].sum(),1):.1f}%, low syncmers {100*c[1,i]/max(c[1].sum(),1):.1f}%, missing reads {100*c[4,i]/max(c[4].sum(),1e-9):.1f}%, reads counted/expected {c[3,i]/max(c[2,i],1e-9):.2f}, low in {100*c[1,i]/max(c[0,i],1):.1f}%, differences per placed read {c[7,i]/max(c[5,i],1):.2f}')
            c=A[g,'sub',nm]
            for i,x in enumerate(('GC under 50%','GC 50 to 65%','GC 65 to 80%','GC 80% or more')): j=slice(4*i,4*i+4); print(f'   tandem repeats, {nm} | {x}: syncmers {int(c[0,j].sum())}, low in {100*c[1,j].sum()/max(c[0,j].sum(),1):.1f}%, reads counted/expected {c[3,j].sum()/max(c[2,j].sum(),1e-9):.2f}, differences per placed read {c[7,j].sum()/max(c[5,j].sum(),1):.2f}, share of the missing reads {100*c[4,j].sum()/max(c[4].sum(),1e-9):.1f}% | by period 2-9, 10-24, 25-60, 61-100: reads counted/expected '+' '.join(f'{c[3,k]/c[2,k]:.2f} ({int(c[0,k])})' if c[2,k]>0 else '-' for k in range(4*i,4*i+4)))
            for l,n2 in((1,'low'),(0,'other')): a=A[g,'str',nm,l]; print(f'   reads without a difference, {nm} {n2}: forward {a[1]/max(a[0],1):.3f} reverse {a[3]/max(a[2],1):.3f} | read carries the G-rich strand {a[5]/max(a[4],1):.3f} the C-rich strand {a[7]/max(a[6],1):.3f}')
        for l,n2 in((1,'low'),(0,'other')):
            if (g,'one strand',l) in A: a=A[g,'one strand',l]; print(f'   difference between the strands in the share of reads without a difference, {n2} syncmers with errors in a fourth of the reads and 5 reads per strand ({int(a[0])}): mean {a[1]/a[0]:.3f}, reads dealt out at random {a[2]/a[0]:.3f}, difference of 0.5 or more {100*a[3]/a[0]:.1f}% against {100*a[4]/a[0]:.1f}%')
    for g in('wrong, reads missing','right'):
        for l,n2 in((1,'low'),(0,'other')):
            if (g,'weaker strand',l) in A: a=A[g,'weaker strand',l]; print(f'   {g}, {n2} syncmers with at least 6 placed reads ({int(a[0])}): share of the reads on the weaker strand {a[2]/a[1]:.3f}, drawn at random {a[3]/a[1]:.3f}, under a fifth on the weaker strand {100*a[4]/a[0]:.1f}% against {100*a[5]/a[0]:.1f}%')
    # the same syncmer in the other people
    R=collections.defaultdict(lambda:collections.defaultdict(list))
    for s,y in Y.items():
        for r,v in y.items(): R[r]['x'].append(v)
    O=collections.defaultdict(lambda:np.zeros(6)); BI=(.25,.5,.75)
    for r,v in R.items():
        v=v['x']; u=np.unique(np.concatenate([x[1] for x in v])); K=np.zeros(len(u)); Z=np.zeros(len(u)); ZS=np.zeros(len(u)); P=np.zeros(len(u)); ix=[np.searchsorted(u,x[1]) for x in v]
        for x,i in zip(v,ix): K[i]+=x[2]; Z[i]+=x[3]; ZS[i]+=x[4]; P[i]+=1
        for (g,ids,k,n,sr,low,dec),i in zip(v,ix):
            kk=K[i]-k; m=P[i]>=6; y=np.where(m,(Z[i]-n)/np.maximum(kk,1),np.nan); ms=k-n
            for nm,sel in(('low',low),('low, deciding',low&dec),('other',~low),('other, deciding',~low&dec)):
                b=np.where(m,np.digitize(np.nan_to_num(y),BI),4)[sel]; O[g,nm,'n']+=np.bincount(b,minlength=6); O[g,nm,'M']+=np.bincount(b,weights=ms[sel],minlength=6); q=sel&m; O[g,nm,'C']+=np.array([q.sum(),k[q].sum(),n[q].sum(),sr[q].sum(),(k*np.nan_to_num(y))[q].sum(),(k*(ZS[i]-sr)/np.maximum(kk,1))[q].sum()])
    print('## reads counted/expected on the same syncmer in the other people that have it (at least 5), share of the syncmers | share of the missing reads: under 0.25, 0.25-0.5, 0.5-0.75, over 0.75, fewer than 5 other people')
    for (g,nm,q),x in O.items():
        if q=='n': y=O[g,nm,'M']; print(f'   {g}, {nm}: n {int(x.sum())} | '+' '.join(f'{100*a/max(x.sum(),1):.1f}%' for a in x[:5])+' | '+' '.join(f'{100*a/y.sum():.1f}%' for a in y[:5]))
    print('## the same place in the other people (at least 5 with the syncmer), in shares of the expected reads: read without a difference and placed, this person | the other people | split of the missing reads: no reads in the other people either, reads with differences in the other people too, only this person')
    for (g,nm,q),x in O.items():
        if q=='C' and x[1]: n_,k_,a,b,c,d=x; print(f'   {g}, {nm}: n {int(n_)} | {a/k_:.3f} {b/k_:.3f} | {c/k_:.3f} {d/k_:.3f} | '+' '.join(f'{100*y/(k_-a):.1f}%' for y in(k_-d,d-c,c-a)))
    pickle.dump({k:v for k,v in O.items()},open(f'{W}/yield.{t}.pkl','wb')); log('end')
