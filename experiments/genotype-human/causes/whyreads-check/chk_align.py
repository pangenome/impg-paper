# Recruited reads aligned to the person's two sequences with minimap2 2.24 (another aligner than bwa of the first reader): reads over the low syncmers, substitutions by place, half of the read, strand and base quality, DNA fragments, adapters, orientation against the BAM.
# chk_align.py JOBS [TEST,...] [PERSON,...] : every wrong sample-region of the class "reads missing" of the four panel tests, and as many right ones of the same region (drawn at random)   output: align/TEST/PERSON.pkl
from chk_common import *; import subprocess,zlib; from concurrent.futures import ProcessPoolExecutor; from chk_context import repeat
MM='/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2'; CG=re.compile(r'(\d+)([=XIDSH])'); AD=('AGATCGGAAGAG','CTGTCTCTTATA'); COD=np.full(256,4,np.uint8); COD[[65,67,71,84]]=[0,1,2,3]
def reads(fs):
    seen=set(); o=collections.OrderedDict(); d=0
    for f in fs:
        n=None
        for l in gzip.open(f,'rt'):
            if l[0]=='>': n=l[1:].split()[0]; continue
            q=l.strip()
            if (n,q) in seen: d+=1; continue
            seen.add((n,q)); o.setdefault(n[:-2] if n[-2:] in('/1','/2') else n,[]).append((n,q))
    return o,d
def cover(st,en,y,w): return np.searchsorted(np.sort(st),y,'right')-np.searchsorted(np.sort(en),y+w,'left')   # intervals of at least w bases that hold [y,y+w)
def one(t,s,r,o,idx,files):
    fa=f'{O}/scan/true/{s}/{idx}.fa'; S=[x.split('\n')[1] for x in open(fa).read().split('>')[1:]]; Ln=[len(x) for x in S]; R,dup=reads(files); tmp=f'{O}/tmp/{t}.{s}.{idx}.fa'; meta=[]
    with open(tmp,'w') as f:
        for n,v in R.items():
            for m,q in v: f.write(f'>{len(meta)}\n{q}\n' if len(v)!=2 else f'>p{len(meta)//1}_{n}/{m[-1]}\n{q}\n'); meta.append((m,q))
    # names: a pair needs the same name, so the number of the read is found again with a table
    num={}; k=0
    for n,v in R.items():
        for m,q in v: num[m]=k; k+=1
    with open(tmp,'w') as f: f.writelines(f'>{m}\n{q}\n' for m,q in meta)
    p=subprocess.Popen([MM,'-a','-x','sr','-k15','-w6','-n1','-m15','-s40','--end-bonus=10','--eqx','-Y','--secondary=no','-t1',fa,tmp],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True)
    A=[]; EQ=[[],[]]; IN=[]; DL=[]; XX=[]; nm=[]; 
    for l in p.stdout:
        if l[0]=='@': continue
        f=l.split('\t',10); g=int(f[1])
        if g&0x904: continue
        a=int(f[3])-1; ops=CG.findall(f[5]); lc=int(ops[0][0]) if ops[0][1]=='S' else 0; rcx=int(ops[-1][0]) if ops[-1][1]=='S' else 0; b=a; h=int(f[2]); ind=False
        for n,c in ops:
            n=int(n)
            if c=='=':
                if n>=63: EQ[h].append((b,b+n,(g>>4)&1))
                b+=n
            elif c=='X': b+=n
            elif c=='D': DL.append((h,b,n)); b+=n; ind=True
            elif c=='I': IN.append((h,b,n)); ind=True
        A.append((h,a,b,(g>>4)&1,lc,rcx,ind,g)); nm.append(f[0]+('' if f[0][-2:] in('/1','/2') else '/1' if g&64 else '/2' if g&128 else ''))
    assert p.wait()==0,'minimap2'; os.remove(tmp)
    if not A: return dict(status='no alignment')
    A=np.array(A,np.int64); out=dict(status='ok',reads=len(meta),twice=dup,placed=len(A)); ids=o['ids']; low=o['N']/o['k']<.5*o['e']; dec=(o['P']<o['k']) if o['P'] is not None else np.zeros(len(ids),bool); oc=o['occ']; n=len(ids)
    out['e']=o['e']
    cum=[repeat(x) for x in S]; trw=np.array([(cum[h][y+52]-cum[h][y])/52>=.5 for _,h,y in oc.tolist()]) if len(oc) else np.zeros(0,bool)
    # per syncmer: reads placed over all 63 bases, exact ones, by strand; DNA fragments that span them
    ST=np.zeros((len(oc),2)); XT=np.zeros((len(oc),2)); FR=np.zeros(len(oc)); UE=np.zeros(len(oc)); by=collections.defaultdict(list)
    for i,x in enumerate(nm): by[x[:-2]].append(i)
    fr=[[],[]]
    for v in by.values():
        if len(v)!=2: continue
        i,j=v
        if A[i,0]==A[j,0] and A[i,3]!=A[j,3]:
            x,y=min(A[i,1],A[j,1]),max(A[i,2],A[j,2])
            if y-x<=1500: fr[A[i,0]].append((x,y))
    for h in(0,1):
        z=oc[:,1]==h; y=oc[z,2]
        for q in(0,1):
            w=A[(A[:,0]==h)&(A[:,3]==q)&(A[:,2]-A[:,1]>=63)]; ST[z,q]=cover(w[:,1],w[:,2],y,63); e=np.array([x[:2] for x in EQ[h] if x[2]==q],np.int64).reshape(-1,2); XT[z,q]=cover(e[:,0],e[:,1],y,63)
        w=A[A[:,0]==h]; UE[z]=cover(w[:,1]-w[:,4],w[:,2]+w[:,5],y,63)   # clipped ends count here
        f=np.array(fr[h],np.int64).reshape(-1,2); f=f[f[:,1]-f[:,0]>=63]; FR[z]=cover(f[:,0],f[:,1],y,63)
    sm=lambda v:np.bincount(oc[:,0],weights=v,minlength=n); s_=sm(ST.sum(1)); x_=sm(XT.sum(1)); f_=sm(FR); u_=sm(UE); good=~low; P=np.median(s_[good]/o['k'][good]) if good.any() else 0; PF=np.median(f_[good]/o['k'][good]) if good.any() else 0; PX=np.median(x_[good]/o['k'][good]) if good.any() else 0; PU=np.median(u_[good]/o['k'][good]) if good.any() else 0
    out.update(P=P,PF=PF,PX=PX,PU=PU,low=np.stack([o['k'],o['N'],s_,x_,f_,dec,u_])[:,low],oth=np.stack([o['k'],o['N'],s_,x_,f_,dec,u_])[:,good].sum(1),tr=np.array([sm(trw*1.)>=.5*o['k']])[0][low],ids=ids[low])
    out['strand']=np.concatenate([ST,XT,low[oc[:,0]][:,None],dec[oc[:,0]][:,None],np.array([S[h].count('G',y,y+63)-S[h].count('C',y,y+63) for _,h,y in oc.tolist()]).reshape(-1,1)],1)[(ST>=5).all(1)]
    # places: bases of low and deciding, low, other syncmers, of tandem repeats and of the rest
    mk=np.zeros((5,2,max(Ln)+1),np.int32)
    for q,z in enumerate((low&dec,low,~low)):
        for h in(0,1): y=oc[z[oc[:,0]]&(oc[:,1]==h),2]; np.add.at(mk[q,h],y,1); np.add.at(mk[q,h],y+63,-1)
    for h in(0,1):
        y=oc[trw&(oc[:,1]==h),2]; np.add.at(mk[3,h],y,1); np.add.at(mk[3,h],y+63,-1); y=oc[~trw&(oc[:,1]==h),2]; np.add.at(mk[4,h],y,1); np.add.at(mk[4,h],y+63,-1)
    mk=np.cumsum(mk,2)>0; mk[2]&=~mk[1]; mk[4]&=~mk[3]
    # qualities and orientation from the BAM the reads were recruited from
    c,a0,b0=r.split('_'); Q={}; turned=same=0; pal=0; seqof=dict(meta)
    p=subprocess.Popen(['samtools','view','-F','0x900',f'{T[t][4]}/{s}/realigned.bam',f'{c}:{int(a0)+1}-{b0}'],stdout=subprocess.PIPE,text=True)
    for l in p.stdout:
        f=l.split('\t',11); g=int(f[1]); m=f[0]+('/1' if g&64 else '/2' if g&128 else ''); q=seqof.get(m)
        if q is None: continue
        v=rc(f[9]) if g&16 else f[9]; same+=v==q; turned+=v!=q and rc(v)==q; Q[m]=f[10][::-1] if g&16 else f[10]
    assert p.wait()==0,'samtools'; out['orient']=(same,turned,len(meta)-same-turned)
    # reads of one length without insertion or deletion: substitutions by place, half, strand, quality
    Lr=max(collections.Counter(len(q) for _,q in meta).items(),key=lambda x:x[1])[0]; sel=np.array([i for i in range(len(A)) if not A[i,6] and len(seqof[nm[i]])==Lr],np.int64); H=np.zeros((5,2,2,2),np.int64); QH=np.zeros((5,2,64),np.int64); CY=np.zeros((5,2,Lr),np.int64)
    ref=np.full((2,max(Ln)+1),4,np.uint8)
    for h in(0,1): ref[h,:Ln[h]]=COD[np.frombuffer(S[h].encode(),np.uint8)]
    alt=np.zeros((2,max(Ln)+1,4),np.int32); cv=np.zeros((2,max(Ln)+2),np.int32)
    for i in range(0,len(sel),20000):
        v=sel[i:i+20000]; a=A[v]; B=COD[np.frombuffer(''.join(seqof[nm[j]] if not A[j,3] else rc(seqof[nm[j]]) for j in v).encode(),np.uint8)].reshape(-1,Lr); q=np.frombuffer(''.join((lambda z:'~'*Lr if z is None else z if not A[j,3] else z[::-1])(Q.get(nm[j])) for j in v).encode(),np.uint8).reshape(-1,Lr)-33
        col=np.arange(Lr); pos=(a[:,1]-a[:,4])[:,None]+col; ok=(col>=a[:,4][:,None])&(col<Lr-a[:,5][:,None])&(B<4); pos=np.where(ok,pos,0); h=np.broadcast_to(a[:,0][:,None],pos.shape); st=np.broadcast_to(a[:,3][:,None],pos.shape); cyc=np.where(st==1,Lr-1-col,col); X=ok&(B!=ref[h,pos])
        np.add.at(alt,(h[X],pos[X],B[X]),1); np.add.at(cv,(h[ok],pos[ok]),1)
        for u in range(5):
            z=mk[u][h,pos]&ok; y=z&X
            for w,k in((0,z),(1,y)): H[u,w]+=np.bincount(((cyc[k]>=Lr//2)*2+st[k]),minlength=4).reshape(2,2); QH[u,w]+=np.bincount(np.minimum(q[k],63),minlength=64); CY[u,w]+=np.bincount(cyc[k],minlength=Lr)
    nb=lambda V:[int(sum(mk[u][h,b] for h,b,_ in V)) for u in range(5)]; out.update(sub=H,qual=QH,cycle=CY,ins=nb(IN),dele=nb(DL),simple=len(sel))
    # reads that agree on another base: positions with at least 5 reads where one other base has at least half, or a fifth, of them
    top=alt.max(2); cc=cv[:,:-1]; f1=(cc>=5)&(top>=.5*cc); f2=(cc>=5)&(top>=.2*cc)&~f1; ld=low&dec; AG=np.zeros(3)
    for u,f in enumerate((f1,f2)):
        for h in(0,1):
            y=oc[ld[oc[:,0]]&(oc[:,1]==h),2]
            if len(y): cs=np.concatenate([[0],np.cumsum(f[h])]); tp=np.where(f[h],top[h],0); AG[u]+=sum(int(tp[j:j+63].max()) for j in y[cs[y+63]-cs[y]>0].tolist())   # at most this many reads of each place
    out['agree']=AG[:2]
    # adapter: 12 bases of it in the read, the DNA fragment ends there. Reads whose whole length would cover a syncmer without holding it exactly
    ap=np.array([min([x for x in(seqof[m].find(d) for d in AD) if x>=0],default=-1) for m in nm]); ln=np.array([len(seqof[m]) for m in nm]); u0=A[:,1]-A[:,4]; u1=A[:,2]+A[:,5]; res=[]
    for z in(low&dec,low,~low):
        T_=[0,0,0.,0.]
        for h in(0,1):
            y=np.sort(oc[z[oc[:,0]]&(oc[:,1]==h),2]); w=np.flatnonzero(A[:,0]==h)
            if not len(y) or not len(w): continue
            i0=np.searchsorted(y,u0[w]); i1=np.searchsorted(y,u1[w]-63,'right'); c0=i1>i0; T_[0]+=int(c0.sum()); T_[1]+=int((c0&(ap[w]>=0)).sum())
            # syncmers that the fragment does not hold because it ends before
            k=w[c0&(ap[w]>=0)]; fwd=A[k,3]==0; e0=np.where(fwd,u0[k],u1[k]-ap[k]); e1=np.where(fwd,u0[k]+ap[k],u1[k]); T_[2]+=float((np.searchsorted(y,u1[k]-63,'right')-np.searchsorted(y,u0[k])).sum()-np.maximum(0,np.searchsorted(y,e1-63,'right')-np.searchsorted(y,e0)).sum())
        res.append(T_)
    out['adapter']=res; out['adapter_all']=(int(sum(any(d in q for d in AD) for _,q in meta)),len(meta)); return out
def job(a):
    t,s,L=a; B=pickle.load(open(f'{O}/base/{t}/{s}.pkl','rb')); idx={}; files={}
    for l in open(f'{O}/scan/{s}.regions'): i,t2,c,x,y=l.split(); idx[t2,f'{c}_{x}_{y}']=i
    for l in open(f'{O}/scan/{s}.list'): x=l.rstrip('\n').split('\t'); files[x[0]]=x[1:]
    res={}
    for r,g in L: o=one(t,s,r,B[r],idx[t,r],files[idx[t,r]]); o['g']=g; res[r]=o
    os.makedirs(f'{O}/align/{t}',exist_ok=True); part=zlib.crc32(repr(sorted(r for r,_ in L)).encode()); pickle.dump(res,open(f'{O}/align/{t}/{s}.{part}.pkl','wb')); return t,s,len(res)
if __name__=='__main__':
    ts=sys.argv[2].split(',') if len(sys.argv)>2 else P4; PP=set(sys.argv[3].split(',')) if len(sys.argv)>3 else None; A=[]
    for t in ts:
        J=collections.defaultdict(lambda:([],[])); 
        for s in open(O+'/scan/people.txt').read().split():
            if os.path.exists(f'{O}/scan/{s}.pkl'):
                for (t2,r),v in pickle.load(open(f'{O}/scan/{s}.pkl','rb')).items():
                    if t2==t and (not v['bad'] or v['cls']): J[r][0 if v['bad'] else 1].append(s)
        L=collections.defaultdict(list); rg=np.random.default_rng(11)
        for r,(w,g) in sorted(J.items()): [L[s].append((r,'wrong')) for s in w]; [L[g[i]].append((r,'right')) for i in rg.permutation(len(g))[:len(w)]]
        say(t,'wrong',sum(g=='wrong' for v in L.values() for _,g in v),'right',sum(g=='right' for v in L.values() for _,g in v))
        for s,v in L.items():
            if PP is None or s in PP: v.sort(key=lambda x:-int(x[0].split('_')[2])+int(x[0].split('_')[1])); m=max(1,len(v)//8); A+=[(t,s,v[i::m]) for i in range(m)]
    A.sort(key=lambda a:-sum(int(r.split('_')[2])-int(r.split('_')[1]) for r,_ in a[2])); n=0
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,s,k in x.map(job,A): n+=k
    say('end',n)
