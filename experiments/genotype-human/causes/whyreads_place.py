# Where are the reads of the person at the syncmers of the true pair? We align the recruited reads of a person and region to the two true sequences of the person (bwa mem 0.7.18, pairs kept), and at every syncmer
# (63 bases, never seen by the panel outside of the region) we count the reads placed over all its 63 bases, without and with differences. Low = under half of the expected reads (exactreads.py).
# whyreads_place.py TEST JOBS [all|PERSON,...] [REGION,...]   output: place/TEST/PERSON.pkl, one entry per region: table of the syncmers, table of the bases, 31-mers of the reads with differences
from whyreads_common import *; import subprocess,tempfile,shutil
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import maximum_filter1d
OPT=['-k','15','-T','30','-t','1','-v','1']; CON,SHA,MINR=.5,.2,3; CLIPID=.7   # agree = at least 3 reads and half of the reads on the base, shared = a fifth
G4F=re.compile('(?=(G{3,}.{1,7}?G{3,}.{1,7}?G{3,}.{1,7}?G{3,}))'); G4R=re.compile('(?=(C{3,}.{1,7}?C{3,}.{1,7}?C{3,}.{1,7}?C{3,}))')
def context(q):   # per start of a 63-base window: GC, longest homopolymer, tandem repeat (best share of bases equal to the base d before or after, d<=100) and its period, G-quadruplex motif inside or within 87 bases, GC skew
    b=np.frombuffer(q.encode(),np.uint8); L=len(b); n=L-62; cs=lambda x:np.concatenate([[0],np.cumsum(x)]); win=lambda x:(lambda c:c[63:]-c[:-63])(cs(x))
    g,c=win(b==71),win(b==67); ch=np.flatnonzero(np.diff(b))+1; e=np.concatenate([[0],ch,[L]]); rl=np.repeat(np.diff(e),np.diff(e)); hp=maximum_filter1d(rl,63,origin=-31)[:n]
    best=np.zeros(n); per=np.zeros(n,int)
    for d in range(1,min(101,L-63)):
        m=np.zeros(L,int); m[:L-d]=b[:-d]==b[d:]; f=win(m)/63; y=f.copy(); y[d:]=np.maximum(y[d:],f[:n-d]); u=y>best+1e-9; best[u]=y[u]; per[u]=d
    m=np.zeros(L,int)
    for x in(G4F,G4R):
        for y in x.finditer(q): m[y.start(1):y.end(1)]=1
    near=(lambda c:c[np.minimum(np.arange(n)+63+87,L)]-c[np.maximum(np.arange(n)-87,0)])(cs(m)); return dict(GC=(g+c)/63,homopolymer=hp,tandem=best,period=per,g4_in=win(m)>0,g4_near=near>0,skew=(g-c)/np.maximum(g+c,1))
def fasta(p):
    h=None
    for l in gzip.open(p,'rt'):
        if l[0]=='>': h=l[1:].split()[0]
        else: yield h,l.strip().upper()
def quals(t,s,r):   # base qualities in the direction of sequencing, from the BAM the reads were recruited from
    c,a,b=r.rsplit('_',2); o={}; p=subprocess.Popen(['samtools','view','-F','0x900',f'{BAM[t]}/{s}/realigned.bam',f'{c}:{int(a)+1}-{b}'],stdout=subprocess.PIPE,text=True)
    for l in p.stdout: f=l.rstrip('\n').split('\t'); g=int(f[1]); m='/1' if g&64 else '/2' if g&128 else ''; o[f[0]+m]=(f[10][::-1],rcs(f[9])) if g&16 else (f[10],f[9])
    assert p.wait()==0; return o
def align(tmp,seqs,reads):   # primary alignments: read index, haplotype, strand, position, CIGAR, bases as aligned
    with open(tmp+'/r.fa','w') as w: [w.write(f'>{i}\n{q}\n') for i,q in enumerate(seqs)]
    key={}; order=[]; i=0; base=lambda h:h[:-2] if h[-2:] in('/1','/2') else h
    with open(tmp+'/q.fa','w') as w:
        while i<len(reads):
            n=2 if i+1<len(reads) and base(reads[i][0])==base(reads[i+1][0]) and reads[i][0]!=reads[i+1][0] else 1
            for j in range(n): w.write(f'>{i}\n{reads[i+j][1]}\n')
            i+=n
    x=subprocess.run([W+'/bwa','index','-p',tmp+'/r',tmp+'/r.fa'],capture_output=True); assert x.returncode==0,x.stderr[-300:]
    p=subprocess.run([W+'/bwa','mem','-p',*OPT,tmp+'/r',tmp+'/q.fa'],capture_output=True,text=True); assert p.returncode==0,p.stderr[-300:]
    for l in p.stdout.split('\n'):
        if not l or l[0]=='@': continue
        f=l.split('\t',11); g=int(f[1])
        if g&0x900: continue
        yield int(f[0])+(1 if g&128 else 0),-1 if g&4 else int(f[2]),bool(g&16),int(f[3])-1,f[5],f[9]
CG=re.compile(r'(\d+)([MIDSH=X])')
def lis(y):   # indices of a longest increasing subsequence
    import bisect
    t=[]; ix=[]; pv=[]
    for i,x in enumerate(y): j=bisect.bisect_left(t,x); pv.append(ix[j-1] if j else -1); t[j:j+1]=[x]; ix[j:j+1]=[i]
    o=[]; i=ix[-1] if ix else -1
    while i>=0: o.append(i); i=pv[i]
    return o[::-1]
def place(seqs,reads,qual,win,wid,ids,low,tmp,save=True,extra=(),also=()):
    # seqs: the two true sequences, win: start of every syncmer copy on the joined sequences, wid: its syncmer (index), low: flag per syncmer. also: own sequences of a new person. extra: reads that the recruitment did not take, only counted over the syncmers (known-answer test, on the real data whyreads_lost.py does it). Returns sums per syncmer, base table, 31-mers of reads with differences
    off=np.cumsum([0]+[len(x) for x in seqs]); ref=np.frombuffer(''.join(seqs).encode(),np.uint8); R=[]; sg=[]; dl=[]; ins=[]; sq=[]; so=0; nun=0
    XT=[]; XI=[]; nrec=len(reads)
    for i,h,rv,p,cg,b in align(tmp,seqs,[*reads,*extra]):
        if i>=nrec:
            if h>=0: ops=[(int(n),o) for n,o in CG.findall(cg)]; a=p+off[h]-(ops[0][0] if ops[0][1]=='S' else 0); e=p+off[h]+sum(n for n,o in ops if o in 'MD')+(ops[-1][0] if ops[-1][1]=='S' else 0); XT.append((max(a,off[h]),min(e,off[h+1]))); XI.append(i-nrec)
            continue
        if h<0: nun+=1; continue
        ops=[(int(n),o) for n,o in CG.findall(cg)]; q=0; x=p+off[h]; k=len(R); a=x-(ops[0][0] if ops[0][1]=='S' else 0); x0=x
        for j,(n,o) in enumerate(ops):
            if o=='M': sg.append((k,q,x,n,0)); q+=n; x+=n
            elif o=='S': sg.append((k,q,a if j==0 else x,n,1)); q+=n
            elif o=='I': ins.append((k,x,n)); q+=n
            elif o=='D': dl.append((k,x,n)); x+=n
        e=x+(ops[-1][0] if ops[-1][1]=='S' else 0); R.append((i,h,rv,max(a,off[h]),min(e,off[h+1]),x0,x,so,len(b))); sq.append(b); so+=len(b)
    if not R: return None
    R=np.array(R,np.int64); sg=np.array(sg,np.int64); sq=np.frombuffer(''.join(sq).encode(),np.uint8); nr=len(R)
    n=sg[:,3]; j=np.arange(n.sum())-np.repeat(np.cumsum(n)-n,n); br=np.repeat(sg[:,0],n); bp=np.repeat(sg[:,2],n)+j; bq=np.repeat(sg[:,1],n)+j; bt=np.repeat(sg[:,4],n); bs=np.repeat(np.arange(len(sg)),n)
    ok=(bp>=R[br,3])&(bp<R[br,4]); br,bp,bq,bt,bs=[x[ok] for x in(br,bp,bq,bt,bs)]; bb=sq[R[br,7]+bq]; mis=bb!=ref[bp]
    cn=np.bincount(bs,minlength=len(sg)); cm=np.bincount(bs[~mis],minlength=len(sg)); cid=cm/np.maximum(cn,1); far=(sg[:,4]==1)&(cn>=10)&(cid<CLIPID)   # soft-clipped end that does not go on like the true sequence
    kind=np.zeros(len(sg),np.int64); shift=np.zeros(len(sg),np.int64); fq=np.zeros(len(sg))   # 1 goes on after a shift of 1 to 5 bases, 2 after 6 to 120 bases (another number of repeat copies), 3 bad bases (half of them with quality up to 12), 4 good bases of another sequence, 5 no quality known
    qo=[qual.get(reads[i][0]) for i in R[:,0]]; Q=np.full((nr,R[:,8].max()),33,np.uint8)
    for i,q in enumerate(qo):
        if q is not None and len(q[0])==R[i,8]: Q[i,:len(q[0])]=np.frombuffer(q[0].encode(),np.uint8)
    Q=Q.astype(np.int64)-33
    for i in np.flatnonzero(far):
        k_,q0,x0_,n0=sg[i,:4]; h=int(R[k_,1]); c=sq[R[k_,7]+q0:R[k_,7]+q0+n0]; a=max(off[h],x0_-120); b=min(off[h+1],x0_+n0+120); y=ref[a:b]; hit=False
        if len(y)>=n0: m=(np.lib.stride_tricks.sliding_window_view(y,n0)==c).mean(1); d=np.arange(len(m))+a-x0_; ok_=m>=CLIPID; hit=ok_.any(); shift[i]=d[ok_][np.abs(d[ok_]).argmin()] if hit else 0
        z=Q[k_,q0:q0+n0] if not R[k_,2] else Q[k_,R[k_,8]-q0-n0:R[k_,8]-q0]; fq[i]=(z<=12).mean(); kind[i]=(1 if abs(shift[i])<=5 else 2) if hit else 5 if (z==0).all() else 3 if fq[i]>=.5 else 4
    f_=np.flatnonzero(far); lf=sg[f_,1]==0; bo=np.where(lf,R[sg[f_,0],5],R[sg[f_,0],6]); cv=np.zeros(len(ref)+1,np.int64); np.add.at(cv,R[:,3],1); np.add.at(cv,R[:,4],-1); cv=np.cumsum(cv)
    for side in(True,False): b_=np.sort(bo[lf==side]); q=lf==side; su_=np.searchsorted(b_,bo[q]+2,'right')-np.searchsorted(b_,bo[q]-2,'left'); y=f_[q]; kind[y[(su_>=MINR)&(su_>=CON*cv[np.minimum(bo[q],len(ref)-1)])&np.isin(kind[y],(2,4))]]=6   # 6 = good bases, and half of the reads are cut at the same place: the reads agree on another sequence
    # events: 2*position (substitution, deleted base) or 2*position-1 (insertion before the position), kind, variant
    dl=np.array(dl,np.int64).reshape(-1,3); ins=np.array(ins,np.int64).reshape(-1,3); dn=dl[:,2]; dj=np.arange(dn.sum())-np.repeat(np.cumsum(dn)-dn,dn)
    er=np.concatenate([br[mis],np.repeat(dl[:,0],dn),ins[:,0]]); ep=np.concatenate([2*bp[mis],2*(np.repeat(dl[:,1],dn)+dj),2*ins[:,1]-1]); ek=np.concatenate([np.where(bt[mis]==1,1,0),np.full(dn.sum(),2),np.full(len(ins),3)]); ev=np.concatenate([bb[mis].astype(np.int64),np.zeros(dn.sum(),np.int64),200+np.minimum(ins[:,2],50)])
    al=bt==0; dep=np.bincount(bp[al|(~far[bs])],minlength=len(ref))+np.bincount(ep[ek==2]//2,minlength=len(ref)); key=ep*300+ev; good=np.ones(len(er),bool)
    fr=np.zeros(len(er),bool); fr[:mis.sum()]=far[bs[mis]]; u,inv,ct=np.unique(np.where(fr,-1-np.arange(len(key)),key),return_inverse=True,return_counts=True); sup=ct[inv]; d=np.maximum(dep[np.minimum((ep+1)//2,len(ref)-1)],1); con=(sup>=MINR)&(sup>=CON*d); sha=(sup>=MINR)&(sup>=SHA*d)
    # pairs read x syncmer copy inside the placement of the read
    o=np.argsort(win,kind='stable'); w,wi=win[o],wid[o]; lo=np.searchsorted(w,R[:,3]); hi=np.maximum(np.searchsorted(w,R[:,4]-63,'right'),lo); m=hi-lo; pr=np.repeat(np.arange(nr),m); pw=np.arange(m.sum())-np.repeat(np.cumsum(m)-m,m)+np.repeat(lo,m)
    B=2*len(ref)+10
    def cnt(sel): k=np.sort(er[sel]*B+ep[sel]); return np.searchsorted(k,pr*B+2*(w[pw]+62),'right')-np.searchsorted(k,pr*B+2*w[pw],'left')
    ne=cnt(good); nc=cnt(con); ns=cnt(sha&~con); ni=cnt(ek>=2)
    fl=np.zeros((nr,2),bool); s1=sg[:,4]==1; left=s1&(sg[:,1]==0); fl[sg[left,0],0]=far[left]; fl[sg[s1&~left,0],1]=far[s1&~left]; kk=np.zeros((nr,2),np.int64); kk[sg[left,0],0]=kind[left]; kk[sg[s1&~left,0],1]=kind[s1&~left]; il=fl[pr,0]&(w[pw]<R[pr,5]); ir=fl[pr,1]&(w[pw]+63>R[pr,6]); ot=il|ir; ok2=np.maximum(np.where(il,kk[pr,0],0),np.where(ir,kk[pr,1],0))
    ex=ne==0; ag=~ex&((nc>0)|(ok2==6)); sh=~ex&~ag&(ns>0); ot&=~ex&~ag&~sh; ind=~ex&~ot&~ag&~sh&(ni>0); su=~ex&~ot&~ag&~sh&~ind; g=wi[pw]; ns_=len(ids); rv=R[pr,2]==1; S=lambda x:np.bincount(g[x],minlength=ns_)
    skew=np.zeros(ns_); T={}
    ctx=[context(x) for x in seqs]; first=np.full(ns_,-1); first[wid[::-1]]=np.arange(len(wid))[::-1]; fw=win[first]; hh=np.searchsorted(off,fw,'right')-1
    for c in('GC','homopolymer','tandem','period','g4_in','g4_near','skew'): T[c]=np.array([ctx[a][c][b-off[a]] for a,b in zip(hh,fw)],float)
    wsk=np.array([ctx[a]['skew'][b-off[a]] for a,b in zip(np.searchsorted(off,w,'right')-1,w)]); G=(wsk[pw]>=.2)&~rv|(wsk[pw]<=-.2)&rv; C=(wsk[pw]>=.2)&rv|(wsk[pw]<=-.2)&~rv   # read that carries the G-rich or the C-rich strand
    # placed reads over the 63 bases from every position, the same place on the other haplotype (nearest syncmer that both haplotypes hold once, in the same order), mean over 500 bases around both
    lo_=R[:,3]; hi_=R[:,4]-62; z=hi_>lo_; A_=np.zeros(len(ref)+1,np.int64); np.add.at(A_,lo_[z],1); np.add.at(A_,hi_[z],-1); A_=np.cumsum(A_)[:-1]; hp_=np.searchsorted(off,win,'right')-1; T['S_hom']=np.zeros(ns_); T['k_hom']=np.zeros(ns_); T['S_loc']=np.zeros(ns_); cs_=np.concatenate([[0],np.cumsum(A_)])
    mean=lambda p: (lambda h:(lambda a,b:(cs_[b]-cs_[a])/np.maximum(b-a,1))(np.maximum(p-219,off[h]),np.minimum(p+281,np.maximum(off[h+1]-62,off[h]+1))))(np.searchsorted(off,p,'right')-1)
    if len(seqs)==2:
        n0=np.bincount(wid[hp_==0],minlength=ns_); n1=np.bincount(wid[hp_==1],minlength=ns_); one=(n0==1)&(n1==1); p0=np.full(ns_,-1); p1=p0.copy(); p0[wid[hp_==0]]=win[hp_==0]; p1[wid[hp_==1]]=win[hp_==1]; an=np.flatnonzero(one); an=an[np.argsort(p0[an],kind='stable')]
        ch=lis(p1[an].tolist()); an=an[ch] if len(ch) else an[:0]
        for a_,(pa,pb) in enumerate(((p0[an],p1[an]),(p1[an],p0[an]))):
            x=np.flatnonzero(hp_==a_)
            if not len(pa) or not len(x): continue
            j=np.searchsorted(pa,win[x]); l_=np.clip(j-1,0,len(pa)-1); r_i=np.clip(j,0,len(pa)-1); q=np.where(np.abs(win[x]-pa[l_])<=np.abs(pa[r_i]-win[x]),l_,r_i); hm=pb[q]+win[x]-pa[q]; b_=1-a_; g_=(hm>=off[b_])&(hm+63<=off[b_+1]); x,hm=x[g_],hm[g_]
            df=np.array([not np.array_equal(ref[u_:u_+63],ref[v_:v_+63]) for u_,v_ in zip(win[x],hm)],bool); np.add.at(T['S_loc'],wid[x],(mean(win[x])+mean(hm))/2); x,hm=x[df],hm[df]; np.add.at(T['S_hom'],wid[x],A_[hm]); np.add.at(T['k_hom'],wid[x],1)
    X_=np.array(XT,np.int64).reshape(-1,2); T['lost']=np.zeros(ns_); xl=np.searchsorted(w,X_[:,0]); xh=np.maximum(np.searchsorted(w,X_[:,1]-63,'right'),xl)
    for a_,b_ in zip(xl,xh): np.add.at(T['lost'],wi[a_:b_],1)   # reads that the recruitment did not take, placed over all the 63 bases
    overlow=[bool(low[wi[a_:b_]].any()) for a_,b_ in zip(xl,xh)]
    al1=np.ones(len(pr),bool); T.update(S=S(al1),exact=S(ex),agree=S(ag),shared=S(sh),other_seq=S(ot),clip_short=S(ot&(ok2==1)),clip_copies=S(ot&(ok2==2)),clip_bad=S(ot&(ok2==3)),clip_good=S(ot&(ok2==4)),indel=S(ind),subs=S(su),S_fw=S(~rv),exact_fw=S(~rv&ex),S_rv=S(rv),exact_rv=S(rv&ex),S_G=S(G),exact_G=S(G&ex),S_C=S(C),exact_C=S(C&ex),events=np.bincount(g,weights=ne,minlength=ns_))
    # table of the bases: class (0 other, 1 low), read strand (0 G-rich, 1 neutral, 2 C-rich), tenth of the read in the direction of sequencing, mate, quality (0 unknown, 1 up to 10, 2 20, 3 30) -> bases, substitutions
    lb=np.zeros(len(ref)+1,int); ob=lb.copy(); lw=low[wi]; np.add.at(lb,w[lw],1); np.add.at(lb,w[lw]+63,-1); np.add.at(ob,w[~lw],1); np.add.at(ob,w[~lw]+63,-1); lb=np.cumsum(lb)[:-1]>0; ob=(np.cumsum(ob)[:-1]>0)&~lb; cl=np.where(lb,1,np.where(ob,0,-1))
    use=~far[bs]; x=np.flatnonzero(use&(cl[bp]>=0)); r_=br[x]; rlen=R[r_,8]; rvb=R[r_,2]==1; cyc=np.where(rvb,rlen-1-bq[x],bq[x]); sk=np.concatenate([np.pad(c['skew'],(31,31),mode='edge') for c in ctx])[bp[x]]; gs=np.where(((sk>=.2)&~rvb)|((sk<=-.2)&rvb),0,np.where(((sk>=.2)&rvb)|((sk<=-.2)&~rvb),2,1))
    qv=Q[r_,np.minimum(cyc,Q.shape[1]-1)]; qb=np.where(qv==0,0,np.where(qv<=12,1,np.where(qv<=25,2,3))); mate=np.array([1 if reads[i][0].endswith('/2') else 0 for i in R[:,0]])[r_]; dc=np.minimum(cyc*10//rlen,9)
    ix=((((cl[bp[x]]*3+gs)*10+dc)*2+mate)*4+qb); sz=2*3*10*2*4; BT=np.stack([np.bincount(ix,minlength=sz),np.bincount(ix[mis[x]],minlength=sz)]).astype(np.int64)
    lq=np.zeros(nr); np.add.at(lq,r_,qb==1); mq=lq/R[:,8]; T['lowq']=np.bincount(g,weights=mq[pr],minlength=ns_); T['S_q']=T['S']
    y=np.flatnonzero(far[bs]&(cl[bp]>=0)); FB=np.bincount((cl[bp[y]]*7+kind[bs[y]])*4+np.digitize(Q[br[y],np.where(R[br[y],2]==1,R[br[y],8]-1-bq[y],bq[y])],[1,13,26]),minlength=56)   # clipped bases: class x kind of clip x quality
    # insertions and deletions: class, strand, tenth -> events (a deletion counts once)
    def ev2(k,p,n): p=np.minimum(p,len(ref)-1); z=cl[p]>=0; k,p=k[z],p[z]; rv_=R[k,2]==1; q=np.where(rv_,R[k,6]-p,p-R[k,5]).clip(0); sk2=np.concatenate([np.pad(c['skew'],(31,31),mode='edge') for c in ctx])[p]; s2=np.where(((sk2>=.2)&~rv_)|((sk2<=-.2)&rv_),0,np.where(((sk2>=.2)&rv_)|((sk2<=-.2)&~rv_),2,1)); return np.bincount((cl[p]*3+s2)*10+np.minimum(q*10//R[k,8],9),minlength=60)
    ID=np.stack([ev2(ins[:,0],ins[:,1],0),ev2(dl[:,0],dl[:,1],0)])
    # reads over a low syncmer: errors in the part sequenced before, inside and after the low bases, and reads over other syncmers only (3), by tenth of the read
    has=np.zeros(nr,bool); has[pr[lw[pw]]]=True; y=np.flatnonzero(use); r2=br[y]; rv2=R[r2,2]==1; c2=np.where(rv2,R[r2,8]-1-bq[y],bq[y]); isl=lb[bp[y]]; f0=np.full(nr,10**6); l0=np.full(nr,-1); np.minimum.at(f0,r2[isl],c2[isl]); np.maximum.at(l0,r2[isl],c2[isl])
    ph=np.where(~has[r2],3,np.where(c2<f0[r2],0,np.where(c2>l0[r2],2,1))); i3=ph*10+np.minimum(c2*10//R[r2,8],9); BA=np.stack([np.bincount(i3,minlength=40),np.bincount(i3[mis[y]],minlength=40)])
    # 31-mers of the reads with differences over a low syncmer, and of as many reads with differences over other syncmers, that the two true sequences (and the own ones) do not have
    km={}; nev=np.bincount(er[good&~fr],minlength=nr); farb=np.bincount(sg[far,0],weights=sg[far,3],minlength=nr)
    if save:
        hk=np.unique(np.concatenate([codes(x,31) for x in(*seqs,*also)])); bad=np.unique(pr[~ex&lw[pw]]); rest=np.setdiff1d(np.unique(pr[~ex&~lw[pw]]),bad); rest=np.random.default_rng(1).permutation(rest)[:max(len(bad),50)]
        for nme,v in(('low',bad),('other',rest)):
            q_=[reads[R[i,0]][1] for i in v]; c=codes('N'.join(q_),31) if q_ else np.zeros(0,np.int64); own_=np.repeat(np.arange(len(v)),[len(x)+1 for x in q_])[:len(c)] if q_ else c; j=np.minimum(np.searchsorted(hk,c),len(hk)-1); kp=(c>=0)&(hk[j]!=c); z=c[kp]; ln=np.bincount(own_[kp],minlength=len(v))
            km[nme]=(z,ln.astype(np.int32),np.stack([R[v,0],nev[v],farb[v],R[v,8],(lq[v]).astype(int)]).astype(np.int32))   # codes, codes per read, per read: number, differences, clipped bases, length, bases with quality up to 12
        x=~ex&lw[pw]; km['pairs']=np.stack([np.searchsorted(bad,pr[x]),g[x],np.where(ag,1,np.where(sh,2,np.where(ot,10+ok2,np.where(ind,4,5))))[x],ne[x]]).astype(np.int32)   # read with differences x low syncmer: read (order of 'low'), syncmer, kind (1 agree 2 shared 4 indel 5 substitutions, clips: 11 short shift 12 repeat copies 13 bad bases 14 good bases of another sequence 15 no quality), differences
    return T,(BT,FB),ID,BA,km,dict(reads=len(reads),placed=nr,not_placed=nun,qual=sum(q is not None for q in qo),turned=sum(q is not None and q[1].upper()!=reads[i][1] for q,i in zip(qo,R[:,0])),far=int(far.sum()),lost=len(extra),lost_placed=len(XT),lost_low=[XI[i] for i in range(len(XI)) if overlow[i]])
def person(a):
    t,s,rows=a; out={}; tmp=tempfile.mkdtemp(dir=W+'/tmp'); t0=time.time()
    for r,(pr,tr,own,bad,cls),st_,d in load(t,s,rows):
        if d is None: out[r]=(st_,bad,cls); continue
        seen=set(); reads=[]
        for u in recruited(t,s,r):
            for h,y in fasta(u):
                if (h,y) not in seen: seen.add((h,y)); reads.append((h,y))
        ow=(seqs(OWN[t],r,own) or ()) if t in OWN else (); n63=collections.Counter(x[i:i+63] for x in ow for i in range(len(x)-62)); ko=np.array([n63[q]+(n63[y] if (y:=rcs(q))!=q else 0) for q in d['sq']]) if ow else np.full(len(d['v']),-1)   # copies in the person's own two sequences
        try: o=place(d['S'],reads,quals(t,s,r),d['win'],d['wid'],d['v'],d['low'],tmp,also=ow)
        except Exception as x: raise RuntimeError(f'{t} {s} {r}: {x!r}') from x
        if o is None: out[r]=('no read placed',bad,cls); continue
        T_,BT,ID,BA,km,info=o; info.pop('lost_low'); T_.update(low=d['low'],k=d['k'],N=d['N'],own=ko if t in OWN else d['k'])
        out[r]=('ok',bad,cls,d['e'],np.stack([np.asarray(T_[c_],np.float32) for c_ in WC]),d['v'],d['called'],BT,ID,BA,km,info)
    shutil.rmtree(tmp); pickle.dump(out,open(f'{W}/place/{t}/{s}.pkl.new','wb')); os.rename(f'{W}/place/{t}/{s}.pkl.new',f'{W}/place/{t}/{s}.pkl'); return s,collections.Counter(v[0] for v in out.values()),time.time()-t0
if __name__=='__main__':
    t=sys.argv[1]; J=sets(t); wrong={k[0] for k,v in J.items() if v[4].startswith('missing')}; P=None if len(sys.argv)<4 or sys.argv[3]=='all' else set(sys.argv[3].split(',')); RG=set(sys.argv[4].split(',')) if len(sys.argv)>4 else wrong
    os.makedirs(f'{W}/place/{t}',exist_ok=True); os.makedirs(W+'/tmp',exist_ok=True); A=collections.defaultdict(list); keep=None
    if t=='sv-new':   # its regions hold 5.9 Gb of true pairs: every wrong sample-region and as many right ones of the same region, drawn at random with a fixed seed
        rng=np.random.default_rng(5); keep=set()
        for r in sorted(RG): b=sorted(k for k,v in J.items() if k[0]==r and v[3]); g=sorted(k for k,v in J.items() if k[0]==r and not v[3]); keep|={*b,*(g[i] for i in rng.permutation(len(g))[:len(b)])}
    [A[s].append((r,v)) for (r,s),v in J.items() if r in RG and (P is None or s in P) and (keep is None or (r,s) in keep)]
    log('place',t,'people',len(A),'regions',len(RG),'sample-regions',sum(map(len,A.values())),'aligner options',OPT); n=collections.Counter()
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for s,c,d in x.map(person,[(t,s,v) for s,v in A.items()]): n.update(c); log(t,s,dict(c),f'{d:.0f} s')
    log('end',t,dict(n)); open(f'{W}/place.{t}.done','w').write('0\n')
