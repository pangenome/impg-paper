# Do the missing reads exist? As chk_kmers.py, but only with the k-mers of which every copy in the person's whole assembly lies inside of low syncmers of the region: a k-mer that also has a copy at a place that does not fail would hide the loss. Low and deciding syncmers, four panel tests.
# Known answer with the same rule (known): 90% of the reads that hold 40 bases or more of a tandem repeat removed, 2% or 6% substitutions, 3% insertions and deletions, and half of the reads removed with 2% substitutions in the others.
# chk_strict.py real JOBS [PERSON,...]   output: strict/PERSON.pkl, table on the screen | chk_strict.py known TEST PERSON REGIONS
from chk_common import *; from chk_context import repeat; from concurrent.futures import ProcessPoolExecutor
KS={21:(0,7,(0,7,14,21,28,35,42)),31:(7,12,(0,8,16,24,32)),63:(18,19,(0,))}; can=lambda x:min(x,rc(x)); NAME={'chr21_43034066_43189189':'CBS','chr22_15326560_15928214':'POTEH'}
def lowmask(S,occ,low):   # bases inside of the windows of low syncmers, as cumulative sums
    o=[]
    for h,x in enumerate(S):
        m=np.zeros(len(x)+64,np.int32); y=occ[(occ[:,1]==h)&low[occ[:,0]],2]; np.add.at(m,y,1); np.add.at(m,y+63,-1); o.append(np.cumsum(m)[:len(x)]>0)
    return o
def inside(S,L,K,want):   # copies of every wanted k-mer that lie completely inside of low windows
    n=collections.Counter()
    for x,m in zip(S,L):
        c=np.concatenate([[0],np.cumsum(m)]); p=np.flatnonzero(c[K:]-c[:-K]==K)
        for i in p.tolist():
            q=can(x[i:i+K])
            if q in want: n[q]+=1
    return n
def person(s):
    f=f'{O}/strict/{s}.pkl'
    if os.path.exists(f): return s,-1
    I=pickle.load(open(f'{O}/scan/{s}.pkl','rb')); n=sum(len(v['q']) for v in I.values()); g=lambda f,c=1:np.fromfile(f'{O}/scan/{s}.{f}',np.int32).reshape(n,19,c) if os.path.exists(f'{O}/scan/{s}.{f}') else None
    AP,AS,AU,W,R,C=g('asm.hprc'),g('asm.hgsvc'),g('asm.unassigned'),g('whole',5),g('recruited'),g('copies'); out=[]; idx={}; LINES=open(f'{O}/scan/{s}.targets').read().splitlines(); B={}
    for l in open(f'{O}/scan/{s}.regions'): i,t2,c,x,y=l.split(); idx[t2,f'{c}_{x}_{y}']=i
    for (t,r),v in I.items():
        ld=v['low']&v['dec']
        if t not in P4 or not ld.any(): continue
        if t not in B: B[t]=pickle.load(open(f'{O}/base/{t}/{s}.pkl','rb'))
        a=v['first']; z=slice(a,a+len(v['q'])); hp=T[t][5] in('cmrg-hprc','sv-hprc'); A=(AP if hp else AS)[z,:,0].astype(float)+(0 if hp or AU is None else AU[z,:,0]); w=W[z].astype(float); tot=w.sum(2); rr=R[z,:,0].astype(float); c=C[z,:,0].astype(float); own=(w[:,:,0]>=0)&(A>0)&(A==c); ctl=~v['low']
        S=[x.split('\n')[1] for x in open(f'{O}/scan/true/{s}/{idx[t,r]}.fa').read().split('>')[1:]]; b=B[t][r]; L=lowmask(S,b['occ'],b['N']/b['k']<.5*b['e']); sq=[l.rstrip('\n').split('\t')[1] for l in LINES[a:a+len(v['q'])]]; J=np.flatnonzero(ld); o=dict(t=t,r=r,s=s,g='reads missing' if v['bad'] and v['cls'] else 'other cause' if v['bad'] else 'right',E=(v['e']*v['k'])[J],N=v['N'][J],ids=v['ids'][J],k=v['k'][J],e=v['e']); out.append(o)
        cum=[repeat(x) for x in S]; tr=np.zeros(len(J),bool)
        for i,j in enumerate(J.tolist()):
            for h in(0,1):
                y=S[h].find(sq[j]); y=y if y>=0 else S[h].find(rc(sq[j]))
                if y>=0: tr[i]=(cum[h][y+52]-cum[h][y])/52>=.5; break
        o['tr']=tr
        for K,(p,q,of) in KS.items():
            d=np.median((tot[:,p:q]/np.maximum(A[:,p:q],1))[ctl[:,None]&own[:,p:q]]) if (ctl[:,None]&own[:,p:q]).any() else np.nan; dr=np.median((rr[:,p:q]/np.maximum(c[:,p:q],1))[ctl[:,None]&own[:,p:q]]) if (ctl[:,None]&own[:,p:q]).any() else np.nan
            km=[[can(sq[j][x:x+K]) for x in of] for j in J.tolist()]; want={x for y in km for x in y}; n_=inside(S,L,K,want); st=np.array([[n_[x] for x in y] for y in km])==c[J][:,p:q]; m=own[J][:,p:q]&st
            with np.errstate(all='ignore'):
                for nm,x,y,dd in(('F',tot,A,d),('R',rr,c,dr)): u=np.minimum(x[J][:,p:q]/y[J][:,p:q]/dd,2); o[nm,K]=np.where(m.any(1),np.nansum(np.where(m,u,0),1)/np.maximum(m.sum(1),1),np.nan)
    os.makedirs(O+'/strict',exist_ok=True); pickle.dump(out,open(f+'.tmp','wb')); os.rename(f+'.tmp',f); return s,len(out)
def ext(a,b): return min(1.,a*(a/b)**2.1) if b>0 else min(1.,a)
def table():
    AL={}
    for t in P4:
        for f in glob.glob(f'{O}/align/{t}/*.pkl'):
            for r,a in pickle.load(open(f,'rb')).items():
                if a['status']=='ok' and len(a['ids']): AL[t,os.path.basename(f).split('.')[0],r]=a
    def under(o,row,nr):   # low and deciding syncmers over which chk_align.py places under half of the expected recruited reads
        a=AL.get((o['t'],o['s'],o['r'])); z=np.zeros(len(o['E']),bool)
        if a is not None:
            ix={int(i):j for j,i in enumerate(a['ids'])}; j=np.array([ix.get(int(i),-1) for i in o['ids']]); z=(j>=0)&(a['low'][row][j]<.5*o['k']*a[nr])
        return z
    R=[o for f in sorted(os.listdir(O+'/strict')) if f.endswith('.pkl') for o in pickle.load(open(f'{O}/strict/{f}','rb'))]
    for t in P4:
        for g in('reads missing','right'):
            for what in('all','tandem repeats','elsewhere','under half of the expected reads placed','under half placed, clipped ends count'):
                A=collections.defaultdict(lambda:np.zeros(9))
                for o in R:
                    if o['t']!=t or o['g']!=g: continue
                    z=np.ones(len(o['E']),bool) if what=='all' else o['tr'] if what=='tandem repeats' else ~o['tr'] if what=='elsewhere' else under(o,2,'P') if what[:12]=='under half o' else under(o,6,'PU'); h=z&np.all([np.isfinite(o[n,K]) for n in'FR' for K in(21,31,63)],0); A[o['r']]+=[(o['E']-o['N'])[z].sum(),o['E'][z].sum(),o['E'][h].sum(),*(sum((o['E']*o[n,K])[h]) for n in'FR' for K in(21,31,63))]
                M=sum(v[0] for v in A.values()); S=collections.defaultdict(lambda:np.zeros(6)); no=0.; ex=sum(v[1] for v in A.values()); us=sum(v[2] for v in A.values())
                if M<=0: continue
                for r,v in A.items():
                    if v[2]<=0 or v[3]<=0: no+=v[0]; continue
                    f=v[3:9]/v[2]; w0=max(ext(f[0],f[1]),f[2]); r0=min(w0,max(ext(f[3],f[4]),f[5])); d=max(1e-9,1-f[5]); x=v[0]*np.array([1,(1-w0)/d,(w0-r0)/d,(r0-f[5])/d,max(0,f[2]-f[5])/d,0])
                    for k in('all',NAME.get(r,'other regions')): S[k]+=x
                p=sum(v[3:9] for v in A.values())/max(us,1e-9); print(f'{t} {g} | {what}: missing {M:.0f}, expected {ex:.0f}, on syncmers with such k-mers {100*us/ex:.1f}% | plain sums, whole read set 21 31 63 {p[0]:.3f} {p[1]:.3f} {p[2]:.3f}, at 0 {ext(p[0],p[1]):.3f}, recruited {p[3]:.3f} {p[4]:.3f} {p[5]:.3f}, at 0 {ext(p[3],p[4]):.3f}, of the missing: in no read at most {100*(1-ext(p[0],p[1]))/(1-p[5]):.1f}%')
                for k,x in sorted(S.items()): print(f'     {k}, every region weighted by its missing reads: {100*x[0]/M:.1f}% of the missing | in no read at most {100*x[1]/x[0]:.1f}%, not recruited {100*x[2]/x[0]:.1f}%, recruited with differences {100*x[3]/x[0]:.1f}% | exact 63 bases in the whole read set but not recruited {100*x[4]/x[0]:.1f}%'+(f' | regions without such k-mers hold {100*no/M:.1f}% of the missing' if k=='all' else ''))
def known(t,s,nr):
    rng=np.random.default_rng(int.from_bytes(s.encode(),'little')%2**63); I=pickle.load(open(f'{O}/scan/{s}.pkl','rb')); idx={}; B=pickle.load(open(f'{O}/base/{t}/{s}.pkl','rb')); AC=np.frombuffer(b'ACGT',np.uint8); TOT=collections.defaultdict(lambda:np.zeros(6)); n=0
    for l in open(f'{O}/scan/{s}.regions'): i,t2,c,x,y=l.split(); idx[t2,f'{c}_{x}_{y}']=i
    for r in sorted(r for (t2,r),v in I.items() if t2==t and v['bad'] and v['cls'])[:nr]:
        S=[x.split('\n')[1] for x in open(f'{O}/scan/true/{s}/{idx[t,r]}.fa').read().split('>')[1:]]; b=B[r]; G=[np.frombuffer(x.encode(),np.uint8) for x in S]; cum=[repeat(x) for x in S]; TR=[]
        for x,c in zip(S,cum): k=len(x)-62; w=(c[np.arange(k)+52]-c[np.arange(k)])/52>=.5; m=np.zeros(len(x)+1,int); y=np.flatnonzero(w); np.add.at(m,y,1); np.add.at(m,y+63,-1); TR.append(np.cumsum(m)[:-1]>0)
        if sum(x.sum() for x in TR)<150: continue
        n+=1; cs=[np.concatenate([[0],np.cumsum(x)]) for x in TR]; sq=b['sq']; kk=b['k']
        for how in('absent 90%','subs 2%','subs 6%','indel 3%','absent 50%, subs 2%'):
            rd=[]
            for h,g in enumerate(G):
                for _ in range(int(len(g)*15/300)):
                    a=int(rng.integers(-300,len(g))); ins=int(rng.normal(450,60))
                    for q in(a,a+ins-150):
                        if q<0 or q+150>len(g): continue
                        tz=TR[h][q:q+150]; hit=cs[h][q+150]-cs[h][q]>=40
                        if hit and how[:6]=='absent' and rng.random()<(.9 if '90' in how else .5): continue
                        y=g[q:q+150].copy(); pe=np.where(tz&('subs' in how),.06 if '6%' in how else .02,.003); u=rng.random(150)<pe; y[u]=AC[(np.searchsorted(AC,y[u])+rng.integers(1,4,u.sum()))%4]
                        if how=='indel 3%' and tz.any():
                            o=[]
                            for t_,c in zip(tz.tolist(),y.tolist()):
                                if t_ and rng.random()<.03:
                                    if rng.random()<.5: continue
                                    o.append(int(rng.choice(AC)))
                                o.append(c)
                            rd.append(bytes(o).decode())
                        else: rd.append(y.tobytes().decode())
            def count(seqs,K,tab):
                c=np.zeros(max(tab.values())+1,np.int64)
                for y in seqs:
                    for i in range(len(y)-K+1):
                        j=tab.get(y[i:i+K])
                        if j is not None: c[j]+=1
                return c
            tb={}; [(tb.setdefault(x,i),tb.setdefault(rc(x),i)) for i,x in enumerate(sq)]; N=count(rd,63,tb); e=np.median(N/kk); low=N/kk<.5*e; ins_=np.zeros(len(sq))
            for i,h,y in b['occ'].tolist(): ins_[i]+=TR[h][y:y+63].mean()
            z=np.flatnonzero(low&(ins_/kk>=.8)); g=np.flatnonzero(~low&(ins_/kk<.2)); g=g[rng.permutation(len(g))[:200]]; L=lowmask(S,b['occ'],low)
            if not len(z) or not len(g): continue
            E=e*kk[z]; v=[]
            for K in(21,31):
                of=KS[K][2]; tab={}; km=[[can(sq[i][x:x+K]) for x in of] for i in(*z.tolist(),*g.tolist())]
                for y in km:
                    for x in y:
                        if x not in tab: tab[x]=tab[rc(x)]=len(tab)
                c=count(rd,K,tab); cp=count(S,K,tab); want={x for y in km[:len(z)] for x in y}; ni=inside(S,L,K,want); dep=np.median([c[tab[x]]/cp[tab[x]] for y in km[len(z):] for x in y]); f=[]
                for y in km[:len(z)]: q=[min(2,c[tab[x]]/cp[tab[x]]/dep) for x in y if ni[x]==cp[tab[x]]]; f.append(np.mean(q) if q else np.nan)
                v.append(np.array(f))
            h=np.isfinite(v[0])&np.isfinite(v[1]); TOT[how]+=[E[h].sum(),(E*v[0])[h].sum(),(E*v[1])[h].sum(),N[z].sum(),E.sum(),len(z)]
    for how,v in TOT.items(): a,b=v[1]/v[0],v[2]/v[0]; print(f'known {t} {s} {n} sample-regions | {how}: low syncmers in tandem repeats {v[5]:.0f}, with such k-mers {100*v[0]/v[4]:.1f}% of the expected | exact 63 bases {v[3]/v[4]:.3f}, 21 bases {a:.3f}, 31 bases {b:.3f}, at 0 bases {a*(a/b)**2.1:.3f}')
if __name__=='__main__':
    if sys.argv[1]=='known': known(sys.argv[2],sys.argv[3],int(sys.argv[4])); sys.exit()
    P=sys.argv[3].split(',') if len(sys.argv)>3 else open(O+'/scan/people.txt').read().split()
    if sys.argv[2]!='0':
        with ProcessPoolExecutor(int(sys.argv[2])) as x:
            for s,n in x.map(person,P): say(s,n)
    table()
