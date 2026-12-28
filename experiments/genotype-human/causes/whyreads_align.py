# Which part of the wrong SYNG calls do the missing reads explain? All pairs of haplotypes scored again with the cosine of SYNG (Reg of capall.py, same mask and weights) on other counts, and QV of the first pair as in 07-score.py (compute_qv).
# Counts: 'exact' = as SYNG counts (check: the called pair is first). 'aligned' = every recruited read counts for the syncmers and neighbour pairs of the panel sequence where its best alignment lies, whatever its differences (bwa mem 0.7.18 -p -c 500 on all panel
# sequences of the region, clipped ends do not count. The best alignments come from whyreads_graph.py when they are there). 'aligned 9' = the same, only reads with up to 9 differences and clipped bases (limit of Locityper for 150 bases). The next three add reads only on the low syncmers of the true pair (whyreads_place.py): 'errors' = the reads that are placed
# there with differences, 'absent' = the reads that are not placed there, 'both' = up to the expected reads. Sample-regions: in the regions with a wrong call of the class "reads missing", every wrong one (also of the other classes), and as many right ones as there are in the class (drawn at random, fixed seed).
# Also: score of the best alignment in the panel minus score of the best alignment in the true pair, for the reads with differences over the low syncmers. whyreads_align.py TEST JOBS [all|fills|control] [REGIONS], fills = only the last three   output: align/TEST/REGION.PART.pkl, align.TEST.pkl
# control = the reads that 'both' adds go on as many other syncmers of the true pair, drawn at random (its neighbour pairs get them too): do extra reads for the true pair repair the calls wherever they are? And 'recruited' = the exact 63 bases of the reads that the recruitment did not take go back on the low syncmers, up to the expected reads (whyreads_lost.py, at shared places the count of whyreads_shared.py)   output: control/TEST/..., control.TEST.pkl
from whyreads_common import *; import math,subprocess,tempfile,shutil,zlib; from concurrent.futures import ProcessPoolExecutor; from whyreads_place import fasta,CG; from whyreads_sum import grp
src=open(W+'/capall.py').read(); CAPS=(); G0=False; exec(src[src.index('class Reg:'):src.index('def jsyng(a):')]); QVW='/mnt/nvme3n1/guarracino/impg-paper/yeast235'; EDLIB=H+'/containers/1c32008fcf9e1486aedf4d404b226f33.simg'
WAYS=('exact','aligned','aligned 9','errors','absent','both'); OUTD=dict(all='align',fills='align',control='control'); BIN=(1,10,20,40)
class Ask:   # QV of candidate sequences against true sequences (compute_qv, as 07-score.py), every pair once
    def __init__(s,tmp): s.tmp=tmp; s.files={}; s.pairs={}; s.kmers={}; s.Q=None
    def file(s,key,seq):
        if key not in s.files: s.files[key]=f'{s.tmp}/{len(s.files)}.seq.fa'; open(s.files[key],'w').write(f'>x\n{seq}\n')
        return s.files[key]
    def want(s,cn,tn,cs,ts):   # names, functions that give the sequences. The candidate is turned to the strand that shares more 31-mers (one every 20 bases) with the true sequence
        if cn==tn or (cn,tn) in s.pairs: return
        t=ts()
        if tn not in s.kmers: v=rcs(t); s.kmers[tn]=tuple({x[i:i+31] for i in range(len(x)-30)} for x in(t,v))
        c=cs(); q=[c[i:i+31] for i in range(0,len(c)-30,20)]; K,V=s.kmers[tn]; rv=sum(y in V for y in q)>sum(y in K for y in q); s.pairs[cn,tn]=(s.file(('c',cn,rv),rcs(c) if rv else c),s.file(('t',tn),t))
    def run(s):
        if not s.pairs: s.Q={}; return
        open(s.tmp+'/pairs','w').write(''.join(f'{x}\t{y}\n' for x,y in s.pairs.values())); p=subprocess.run(['apptainer','exec','-B',QVW,EDLIB,'bash','-c',f'set -euo pipefail; while IFS=$\'\\t\' read -r a b; do compute_qv "$a" "$b"; done < {s.tmp}/pairs'],capture_output=True,text=True); assert p.returncode==0,p.stderr[-300:]
        q=list(map(float,p.stdout.split())); assert len(q)==len(s.pairs); s.Q=dict(zip(s.pairs,q))
    def pair(s,c,t): g=lambda a,b:99. if a==b else s.Q[a,b]; x,y=(g(c[0],t[0]),g(c[1],t[1])),(g(c[0],t[1]),g(c[1],t[0])); return x if sum(x)>=sum(y) else y   # 99 = the same sequence, better of the two orders
def mem(ix,q,n):   # best alignment of every read (row): score (-1 = none), sequence, start, end, clipped bases and differences, start and end with the clipped ends
    p=subprocess.Popen([W+'/bwa','mem','-p','-c','500','-t','1','-v','1',ix,q],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True); o=np.full((n,7),-1,np.int64); nm={}
    for l in p.stdout:
        if l[0]=='@': continue
        f=l.split('\t'); g=int(f[1])
        if g&0x904: continue
        a=int(f[3])-1; l0=r0=0; b=a; k=0; cg=f[5]
        for i,c in enumerate(cg):
            if c>'9':
                m=int(cg[k:i])
                if c in 'MD': b+=m
                elif c=='S':
                    if k: r0=m
                    else: l0=m
                k=i+1
        for x in f[11:]:
            if x.startswith('NM:i:'): e=int(x[5:])
            elif x.startswith('AS:i:'): sc=int(x[5:]); break
        o[int(f[0])+(1 if g&128 else 0)]=(sc,nm.setdefault(f[2],len(nm)),a,b,l0+r0+e,a-l0,b+r0)
    assert p.wait()==0,'bwa mem failed'; return o,list(nm)
def fills(a,how='all'):   # low syncmers of the true pair of a person: number, expected exact reads, and counts of the three ways
    t,s,rs=a; o={}; LO=pickle.load(open(f'{W}/lost/{t}/{s}.pkl','rb')) if how=='control' else {}; SH=pickle.load(open(f'{W}/shared/{s}.pkl','rb')) if how=='control' else {}
    for r,v in pickle.load(open(f'{W}/place/{t}/{s}.pkl','rb')).items():
        if r not in rs or v[0]!='ok': continue
        e,T,ids,called=v[3:7]; k=T[I['k']]; P=np.median(T[I['S']]/k)*k; E=e*k; N=T[I['N']]; C=np.clip(E*(1-T[I['S']]/P),0,E-N); low=T[0]>0; dec=low&(called<k)&(called.min()>=0); q=np.flatnonzero(~low); m=int(low.sum()); j=np.random.default_rng(zlib.crc32(f'{t} {r} {s}'.encode())).choice(q,m,replace=len(q)<m); A_=N+(LO[r][1] if r in LO else 0)
        if (t,r) in SH: i,nr=SH[t,r]; g=nr==nr; A_[i[g]]=N[i[g]]+nr[g]*E[i[g]]
        o[r,s]=(float(e),ids[low],E[low],np.stack([(E-C)[low],(N+C)[low],E[low],np.minimum(A_,E)[low]]),ids[dec],k[dec],(ids[j],(E-N)[low],E[j]))
    return o
def region(a):
    t,r,part,rows,how,FI=a; p=PANEL.get(t,t); c=r.split('_')[0]; tmp=tempfile.mkdtemp(dir=W+'/tmp'); z=np.load(f'{W}/walk/{p}/{r}.npz',allow_pickle=True); nm=[(x[0],int(x[1]),int(x[2])) for x in z['names']]; off=z['off']; st=z['ids'].astype(np.int64); pos=z['pos']; fa=f'{W}/seq/{p}/{r}.fa'; out=[]; K=Ask(tmp)
    names=list(pickle.load(open(f'{W}/seq/{p}/{r}.ix','rb')))
    def ov(n): c0,a0,b0=split(n); y=[(min(b0,e)-max(a0,b),i) for i,(m0,b,e) in enumerate(nm) if m0==c0]; return max(y)[1] if y and max(y)[0]>0 else None
    hap={n:ov(n) for n in names}; back={}; [back.setdefault(i,n) for n,i in hap.items() if i is not None]; F=[]
    for i in range(len(nm)): w=st[off[i]:off[i+1]].tolist(); f=collections.Counter(abs(k) for k in w); f.update(min((x,y),(-y,-x)) for x,y in zip(w,w[1:])); F.append(f)
    indexed=False; G=None
    for s,(pr,tr,own,bad,cls) in rows:
        N={};E={};X=set()
        with tarfile.open(f'{D}/{t}/{c}.{s}.tar.gz') as T:
            m=next((m for m in T if re.sub(r'.*(chr.*)\.tsv',r'\1',m.name)==r),None)
            if m is None: out.append(dict(r=r,s=s,bad=bad,cls=cls,status='no dump')); continue
            for l in io.TextIOWrapper(T.extractfile(m)):
                f=l.split('\t')
                if l[0]=='N': N[int(f[1])]=int(f[2]); X.add(int(f[1])) if f[3][0]=='1' else None
                elif l[0]=='E': E[tuple(map(int,f[1].split(',')))]=math.floor(float(f[2])+.5)
        if G is None: G=Reg(F,lambda k:k not in X if isinstance(k,int) else abs(k[0]) not in X and abs(k[1]) not in X); kx={k:i for i,k in enumerate(G.keys)}; ws=[st[off[i]:off[i+1]].tolist() for i in range(len(nm))]; FX=np.array([kx.get(abs(k),-1) for w in ws for k in w],np.int64); EX=np.array([k for w in ws for k in [*(kx.get(min((x,y),(-y,-x)),-1) for x,y in zip(w,w[1:])),-1][:len(w)]],np.int64); BG=1<<40; PX=np.repeat(np.arange(len(nm)),np.diff(off))*BG+pos
        q=[ov(n) for n in(*pr,*tr)]; S=seqs(p,r,tr); tq=seqs(OWN.get(t,p),r,own if t in OWN else tr); fi=FI.get((r,s))
        if None in q or not len(G.keys) or S is None or tq is None or fi is None: out.append(dict(r=r,s=s,bad=bad,cls=cls,status='no candidate, no true sequence or not placed')); continue
        seen=set(); rd=[]
        for u in recruited(t,s,r):
            for h,y in fasta(u):
                if (h,y) not in seen: seen.add((h,y)); rd.append((h,y))
        twice=0; x0=np.array([(N if isinstance(k,int) else E).get(k,0) for k in G.keys],float); V=[x0]
        if how!='all': V+=[None,None]
        else:
            base=lambda h:h[:-2] if h[-2:] in('/1','/2') else h; i=0; key={}; bf=f'{W}/graph/{t}/best/{r}.{s}.tsv'
            with open(tmp+'/q.fa','w') as w:
                while i<len(rd):
                    n=2 if i+1<len(rd) and base(rd[i][0])==base(rd[i+1][0]) and rd[i][0]!=rd[i+1][0] else 1
                    for j in range(n): w.write(f'>{i}\n{rd[i+j][1]}\n'); key[base(rd[i][0])+('' if n==1 else '/1' if j==0 else '/2')]=i+j
                    if n==1: key[rd[i][0]]=i
                    i+=n
            with open(tmp+'/t.fa','w') as w: [w.write(f'>{i}\n{y}\n') for i,y in enumerate(S)]
            x=subprocess.run([W+'/bwa','index','-p',tmp+'/t',tmp+'/t.fa'],capture_output=True); assert x.returncode==0,x.stderr[-300:]
            B,bn=mem(tmp+'/t',tmp+'/q.fa',len(rd))
            if os.path.exists(bf):
                A=np.full((len(rd),7),-1,np.int64); an={}
                for l in open(bf):   # a read that lies in both files of recruited reads is there twice: the second one is left out
                    f=l.split('\t'); j=key.get(f[0])
                    if j is None: twice+=1; continue
                    A[j]=(int(f[7]),an.setdefault(f[1],len(an)),*map(int,f[2:7]))
                assert twice<.05*len(rd)+5,f'{r} {s}: {twice} alignments of unknown reads'
                an=list(an)
            else:
                if not indexed: x=subprocess.run([W+'/bwa','index','-p',tmp+'/x',fa],capture_output=True); assert x.returncode==0,x.stderr[-300:]; indexed=True
                A,an=mem(tmp+'/x',tmp+'/q.fa',len(rd))
            hx=[ov(y) for y in an]; hp=np.array([-1 if y is None else y for y in hx]+[-1]); sh=np.array([split(y)[1] for y in an]+[0])
            for lim in(10**9,9):
                v=A[(A[:,0]>=0)&(A[:,4]<=lim)&(hp[A[:,1]]>=0)]; h=hp[v[:,1]]*BG+sh[v[:,1]]; i0=np.searchsorted(PX,h+v[:,2]); i1=np.searchsorted(PX,h+v[:,3]-63,'right'); x=np.zeros(len(G.keys))
                for k,ix_ in((0,FX),(1,EX)): u=i1-k>i0; d=np.cumsum(np.bincount(i0[u],minlength=len(PX)+1)-np.bincount(i1[u]-k,minlength=len(PX)+1))[:-1]; g=(d>0)&(ix_>=0); x+=np.bincount(ix_[g],weights=d[g],minlength=len(x))
                V.append(x)
        # neighbour pairs of the true pair with a low syncmer: expected reads = expected reads of a syncmer x share of the reads that hold both, times the filled share of the lower syncmer
        e,lid,El,Nf,did,dk,ct=fi; L=float(np.median([len(y) for _,y in rd])); ek=collections.Counter(); eg=collections.defaultdict(float)
        for i in q[2:]:
            w=st[off[i]:off[i+1]].tolist(); y=pos[off[i]:off[i+1]].tolist()
            for j in range(len(w)-1): k=min((w[j],w[j+1]),(-w[j+1],-w[j])); ek[k]+=1; eg[k]+=max(0,L-62-(y[j+1]-y[j]))/(L-62)
        lo=set(lid.tolist()); okE=[E.get(k,0)/(e*eg[k]) for k in ek if k in kx and eg[k]>.2 and abs(k[0]) not in lo and abs(k[1]) not in lo]
        if how=='control':
            x=x0.copy(); f=collections.defaultdict(float)
            for i,m,E_ in zip(*(y.tolist() for y in ct)):
                f[i]+=m/E_
                if i in kx: x[kx[i]]+=m
            for k in ek:
                if k in kx and (abs(k[0]) in f or abs(k[1]) in f): x[kx[k]]+=max(f.get(abs(k[0]),0),f.get(abs(k[1]),0))*e*eg[k]
            V=[None,None,None,x]
        for w in(3,) if how=='control' else range(3):
            x=x0.copy(); f=dict(zip(lid.tolist(),(Nf[w]/El).tolist())); 
            for i,n in zip(lid.tolist(),Nf[w].tolist()):
                if i in kx: x[kx[i]]=max(x[kx[i]],n)
            for k in ek:
                if k in kx and (abs(k[0]) in f or abs(k[1]) in f): x[kx[k]]=max(x[kx[k]],min(f.get(abs(k[0]),1),f.get(abs(k[1]),1))*e*eg[k])
            V.append(x)
        o=dict(r=r,s=s,bad=bad,cls=cls,status='ok',reads=len(rd),twice=twice,placed=0 if how!='all' else int((A[:,0]>=0).sum()),edge=float(np.median(okE)) if okE else np.nan,low=np.array([[np.nan if x is None else sum(x[kx[i]] for i in did.tolist() if i in kx) for x in V[:3]],[e*dk.sum()]*3],float),first=[],tie=[])
        # score in the panel against score in the true pair
        H_=np.zeros((3,len(BIN)+1),int); W3=[]
        for i,x in zip(q[2:],tr):
            a0,b0=split(x)[1:]; w=np.abs(st[off[i]:off[i+1]]); y=pos[off[i]:off[i+1]]; g=(y>=a0)&(y+63<=b0); w,y=w[g],y[g]-a0; W3.append([y[np.isin(w,did)],y[np.isin(w,lid)],y[~np.isin(w,lid)&~np.isin(w,list(X))]])
        if how=='all':
            v=B[(B[:,0]>=0)&(B[:,4]>0)]; d=np.digitize(A[(B[:,0]>=0)&(B[:,4]>0),0]-v[:,0],BIN); hb=np.array([int(y) for y in bn]+[0])[v[:,1]]
            for h in range(2):
                for j in range(3):
                    y=np.sort(W3[h][j]); g=hb==h; u=np.searchsorted(y,v[g,5]); z=np.concatenate([y,[1<<50]])[u]+63<=v[g,6]; H_[j]+=np.bincount(d[g][z],minlength=len(BIN)+1)
        o['score']=H_; own_=own if t in OWN else tr; o['own']=tuple(x.split('(')[0] for x in own_)
        for x in V:
            if x is None: o['first'].append((None,None)); o['tie'].append((False,False)); continue
            tp,b=G.top(x,[(q[0],q[1]),(q[2],q[3])]); fp=(back.get(int(b[0])),back.get(int(b[1]))); o['first'].append(fp); o['tie'].append(tp)
            if None in fp: continue
            [K.want(cn,tn,lambda:seqs(p,r,[cn])[0],lambda:tq[i]) for cn in fp for i,tn in enumerate(o['own'])]
        out.append(o)
    K.run()
    for o in out:
        if o['status']=='ok': o['qv']=[None if None in fp else K.pair(fp,o['own']) for fp in o['first']]
    shutil.rmtree(tmp); pickle.dump(out,open(f'{W}/{OUTD[how]}/{t}/{r}.{part}.pkl','wb')); return r,part,out
def chosen(t,RG=None):   # every wrong sample-region of the regions of the class, and as many right ones as there are in the class, in parts of 12
    J=sets(t); RG=RG or {k[0] for k,v in J.items() if v[4].startswith('missing')}; A=[]; rng=np.random.default_rng(3); n=collections.Counter()
    have=set(pickle.load(open(f'{W}/placed.{t}.pkl','rb'))) if t=='sv-new' else None   # sv-new: only some right sample-regions are placed
    for r in sorted(RG):
        w=[(s,v) for (q,s),v in sorted(J.items()) if q==r and v[3]]; m_=sum(v[4].startswith('missing') for s,v in w); g=[(s,v) for (q,s),v in sorted(J.items()) if q==r and not v[3] and (have is None or (r,s) in have)]; g=[g[i] for i in sorted(rng.permutation(len(g))[:m_])]; n['wrong, reads missing']+=m_; n['wrong, other cause']+=len(w)-m_; n['right']+=len(g); v=w+g; A+=[(t,r,i//12,v[i:i+12]) for i in range(0,len(v),12)]
    return A,dict(n)
if __name__=='__main__':
    t=sys.argv[1]; how=sys.argv[3] if len(sys.argv)>3 else 'all'; assert how in OUTD; WAYS=WAYS if how!='control' else (*WAYS[:3],'as many reads on other syncmers of the true pair','exact bases plus the reads that were not recruited'); A,n=chosen(t,set(sys.argv[4].split(',')) if len(sys.argv)>4 else None); os.makedirs(f'{W}/{OUTD[how]}/{t}',exist_ok=True); B=collections.defaultdict(set); [B[s].add(a[1]) for a in A for s,_ in a[3]]
    log('align',t,how,'parts',len(A),n); FI={}; R=[]
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for o in x.map(fills,[(t,s,v) for s,v in B.items()],[how]*len(B)): FI.update(o)
        log('low syncmers of',len(FI),'sample-regions read'); A.sort(key=lambda x:-len(x[3])*os.path.getsize(f'{W}/seq/{PANEL.get(t,t)}/{x[1]}.fa'))
        for r,pa,o in x.map(region,[(*a,how,{(a[1],s):FI.get((a[1],s)) for s,_ in a[3]}) for a in A]): R+=o; log(r,'part',pa,'sample-regions',len(o))
    pickle.dump(R,open(f'{W}/{OUTD[how]}.{t}.pkl','wb')); ok=[x for x in R if x['status']=='ok']; log('end',t,'sample-regions',len(R),dict(collections.Counter(x['status'] for x in R)),'neighbour pairs without a low syncmer, counted/expected',np.nanmedian([x['edge'] for x in ok]),'reads',sum(x['reads'] for x in ok),'left out because they are there twice',sum(x['twice'] for x in ok),'true pairs with the reads of the graph run',sum(os.path.exists(f'{W}/graph/{t}/best/{x["r"]}.{x["s"]}.tsv') for x in ok))
    for nme in('wrong, reads missing','wrong, other cause','right'):
        y=[x for x in ok if grp(x['cls'],x['bad'])==nme]
        if not y: continue
        lw=sum(x['low'] for x in y); print(f'{t} {nme}: {len(y)} sample-regions | reads over the deciding low syncmers, shares of the expected: exact {lw[0,0]/max(lw[1,0],1e-9):.2f}, aligned {lw[0,1]/max(lw[1,0],1e-9):.2f}, aligned with up to 9 differences {lw[0,2]/max(lw[1,0],1e-9):.2f}')
        for i,wy in enumerate(WAYS): any(x['first'][i][0] is not None for x in y) and print(f'   {wy}: called pair first {sum(bool(x["tie"][i][0]) for x in y)}, true pair first {sum(bool(x["tie"][i][1]) for x in y)}, both haplotypes with QV over 33 {sum(x["qv"][i] is not None and min(x["qv"][i])>33 for x in y)}, no sequence {sum(x["qv"][i] is None for x in y)}')
        H_=sum(x['score'] for x in y); how=='all' and [print(f'   reads with differences over {a} syncmers {int(h.sum())}: score in the panel minus score in the true pair up to 0 {100*h[0]/max(h.sum(),1):.1f}%, 1-9 {100*h[1]/max(h.sum(),1):.1f}%, 10-19 {100*h[2]/max(h.sum(),1):.1f}%, 20-39 {100*h[3]/max(h.sum(),1):.1f}%, 40 or more {100*h[4]/max(h.sum(),1):.1f}%') for a,h in zip(('low and deciding','low','other'),H_)]
    open(f'{W}/{OUTD[how]}.{t}.done','w').write('0\n')
