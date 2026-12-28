# Known answer inside of tandem repeats, where 81 to 88% of the missing reads of the CMRG tests lie: the first reader planted causes only in stretches that each haplotype has once. We draw reads from the two true sequences (15x each, 150 bases, pairs, 0.3% errors),
# plant ONE cause in all tandem repeats of the region (our definition, chk_context.py), and run his place() and shares() without a change. In the same reads we test our own count: 21-mers in the reads over their copies x depth = share of the reads that exist.
# chk_known_tr.py TEST PERSON REGIONS   (reads whyreads_common.py and whyreads_place.py from first/)
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/first'); A_=sys.argv[1:]
from whyreads_common import *; import tempfile,shutil,zlib
HERE=os.path.dirname(os.path.abspath(__file__)); src=open(HERE+'/first/whyreads_place.py').read(); exec(src[src.index('import subprocess'):src.index('def person(a):')])
def repeat(s):
    n=len(s)-11; f=np.zeros(len(s)+1,np.int32); last={}
    for i in range(n):
        q=s[i:i+12]; l=last.get(q)
        if l is None: last[q]=[i]; continue
        for j in reversed(l):
            if i-j>150: break
            if i-j>=2: f[i]=1; f[j]=1; break
        l.append(i)
        if len(l)>200: del l[:100]
    return np.concatenate([[0],np.cumsum(f[:-1])])
p,s,nreg=A_[0],A_[1],int(A_[2]); rng=np.random.default_rng(zlib.crc32(s.encode())); J=sets(p); rs=sorted(r for (r,q),v in J.items() if q==s and v[4].startswith('missing'))[:nreg]; A=np.frombuffer(b'ACGT',np.uint8); LN=150
KN=('none','no reads','not recruited','subs 2%','subs 6%','indel','agree'); RES=collections.defaultdict(lambda:np.zeros(len(CAUSE)+1)); cnt=collections.Counter(); OWN_=collections.defaultdict(lambda:np.zeros(6))
def kcount(seqs_,k,tab,m):
    n=np.zeros(m,np.int64)
    for y in seqs_:
        for i in range(len(y)-k+1):
            j=tab.get(y[i:i+k])
            if j is not None: n[j]+=1
    return n
for r,v,st_,d in load(p,s,[(r,J[r,s]) for r in rs]):
    if st_!='ok': continue
    G=[np.frombuffer(x.encode(),np.uint8).copy() for x in d['S']]; TR=[]
    for x in d['S']:
        c=repeat(x); n=len(x)-62; w=(c[np.arange(n)+52]-c[np.arange(n)])/52>=.5; m=np.zeros(len(x)+1,int); y=np.flatnonzero(w); np.add.at(m,y,1); np.add.at(m,y+63,-1); TR.append(np.cumsum(m)[:-1]>0)
    if sum(x.sum() for x in TR)<150: continue
    for k in KN:
        S=[x.copy() for x in G]; cs=[np.concatenate([[0],np.cumsum(x)]) for x in TR]
        if k=='agree':
            for h in(0,1):
                q=np.flatnonzero(TR[h]); q=q[q%30==0]; S[h][q]=A[(np.searchsorted(A,S[h][q])+1)%4]
        reads=[]; extra=[]; qual={}; n=0
        for h,g in enumerate(G):
            for _ in range(int(len(g)*15/300)):
                a=int(rng.integers(-300,len(g))); ins=int(rng.normal(450,60)); n+=1
                for m,(b,rv) in enumerate(((a,False),(a+ins-150,True))):
                    if b<0 or b+150>len(g): continue
                    t=TR[h][b:b+150]; hit=cs[h][b+150]-cs[h][b]>=40
                    if k=='no reads' and hit and rng.random()<.9: continue
                    y=g[b:b+150].copy(); pe=np.where(t&(k[:4]=='subs'),.06 if k=='subs 6%' else .02,.003); e=rng.random(150)<pe; y[e]=A[(np.searchsorted(A,y[e])+rng.integers(1,4,e.sum()))%4]; o=[]
                    if k=='indel' and t.any():
                        for t_,c in zip(t.tolist(),y.tolist()):
                            if t_ and rng.random()<.03:
                                if rng.random()<.5: continue
                                o.append(int(rng.choice(A)))
                            o.append(c)
                        y=bytes(o).decode()
                    else: y=y.tobytes().decode()
                    y=rcs(y) if rv else y
                    if k=='not recruited' and hit and rng.random()<.9: extra.append((f'r{n}/{m+1}',y)); continue
                    reads.append((f'r{n}/{m+1}',y)); qual[f'r{n}/{m+1}']=('?'*len(y),y)
        o1=len(S[0]); J_=''.join(x.tobytes().decode() for x in S); can={}; wid=[]; sq=[]
        for w0 in d['win'].tolist():
            q=J_[w0:w0+63]; q=min(q,rcs(q)); i=can.setdefault(q,len(can)); sq.append(q) if i==len(sq) else None; wid.append(i)
        wid=np.array(wid); kk=np.bincount(wid); tb={}
        for i,y in enumerate(sq): tb[y]=i; tb[rcs(y)]=i
        N=kcount([y for _,y in reads],63,tb,len(sq)); e=np.median(N/kk); low=N/kk<.5*e; tmp=tempfile.mkdtemp(dir=HERE+'/tmp'); T_,_,_,_,km,info=place([x.tobytes().decode() for x in S],reads,qual,d['win'],wid,np.arange(len(sq)),low,tmp,extra=extra); shutil.rmtree(tmp); T_.update(low=low,k=kk,N=N,own=kk); T=np.stack([np.asarray(T_[c],np.float32) for c in WC])
        inside=np.zeros(len(sq),bool); f_=np.zeros(len(sq))
        for w0,i in zip(d['win'].tolist(),wid.tolist()): h=int(w0>=o1); q=w0-h*o1; f_[i]+=TR[h][q:q+63].mean()
        inside=f_/kk>=.8; cnt[k,'syncmers in tandem repeats']+=int(inside.sum()); cnt[k,'low there']+=int((inside&low).sum()); cnt[k,'low elsewhere']+=int((~inside&low).sum())
        if low.any():
            lw,M,X,*_=shares(T,e,km['pairs'],lost=T[I['lost']])
            for i,m,x in zip(lw,M,X.T):
                if inside[i]: RES[k][:-1]+=x; RES[k][-1]+=m
        # our count: k-mers of 21, 31 and 63 bases of the low syncmers, copies on the two sequences, depth from the syncmers outside of tandem repeats
        P_=[x.tobytes().decode() for x in S]; al=[y for _,y in reads]; z=np.flatnonzero(inside&low); g=np.flatnonzero(~inside&~low); g=g[rng.permutation(len(g))[:200]]
        if len(z) and len(g):
            for u,K in enumerate((21,31)):
                tab={}; w=[]
                for i in [*z.tolist(),*g.tolist()]:
                    y=[]
                    for q in range(0,63-K+1,7): x=sq[i][q:q+K]; x=min(x,rcs(x)); j=tab.setdefault(x,len(tab)); y.append(j)
                    w.append(y)
                t2=dict(tab); [t2.setdefault(rcs(x),j) for x,j in tab.items()]; c=kcount(al,K,t2,len(tab)); cp=kcount(P_,K,t2,len(tab)); dep=np.median([(c[y]/cp[y]).mean() for y in w[len(z):]]); E=e*kk[z]; f=np.array([(c[y]/cp[y]).mean() for y in w[:len(z)]])/dep; OWN_[k][u]+=(E*f).sum(); OWN_[k][2+u]+=E.sum()
            OWN_[k][4]+=N[z].sum()
    cnt['sample-regions']+=1
print('##',p,s,'sample-regions',cnt['sample-regions']); 
for k in KN:
    x=RES[k]; o=OWN_[k]; print(k,f"syncmers in tandem repeats {cnt[k,'syncmers in tandem repeats']}, low {cnt[k,'low there']}, low elsewhere {cnt[k,'low elsewhere']}, missing {x[-1]:.0f} | first reader:",*[f'{c} {y/max(x[-1],1e-9):.3f}' for c,y in zip(CAUSE,x[:-1]) if abs(y)>.005*x[-1]],f'| ours: exact 63 bases {o[4]/max(o[2],1e-9):.3f}, 21-mers {o[0]/max(o[2],1e-9):.3f}, 31-mers {o[1]/max(o[3],1e-9):.3f} of the expected')
