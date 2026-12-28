# Reads that the recruitment did not take: the reads of the whole read set (whyreads_scan.cpp) that hold a 31-mer that the person's assembly has only in the region, minus the recruited reads (compared by their bases), aligned to the two true sequences and
# counted over the syncmers. For the reads over a low syncmer also: number of 31-mers that the assembly has only in the region, and the 31-mers that the region lacks (whyreads_foreign.py looks for them in the whole assembly: a read of another place
# with an error can hold a 31-mer of the region by chance). A read of 150 bases that covers a low syncmer is found when 31 of its bases have no difference and are only in the region. whyreads_lost.py TEST JOBS [PERSON,...]   output: lost/TEST/PERSON.pkl
from whyreads_common import *; import tempfile,shutil,hashlib; from concurrent.futures import ProcessPoolExecutor; from whyreads_place import align,fasta,CG
def whole(s):   # region -> reads: bases, contig, position, flag
    z=np.load(f'{W}/target/{s}.npz'); rg=z['regions'].tolist(); off=z['off']; x=z['r31']; g=np.repeat(np.arange(len(rg)),np.diff(off)); o=np.argsort(x,kind='stable'); x,g=x[o].astype(np.int64),g[o]; D_=collections.defaultdict(list)
    k31=np.fromfile(f'{W}/target/{s}.k31',np.uint64).astype(np.int64); fl=np.fromfile(f'{W}/target/{s}.flag',np.uint8)>0; Rd=[l.rstrip('\n').split('\t') for l in open(f'{W}/scan/{s}.full.reads')]; assert all(len(f)==7 for f in Rd)
    seen=set()
    for c in(4,5):   # a read belongs to the regions of its two flagged 31-mers
        i=np.array([int(f[c]) for f in Rd],np.int64); lo=np.searchsorted(x,i); hi=np.searchsorted(x,i,'right')
        for j,(a_,b_) in enumerate(zip(lo.tolist(),hi.tolist())):
            for y in range(a_,b_):
                q=(j,int(g[y]))
                if q not in seen: seen.add(q); f=Rd[j]; D_[rg[q[1]]].append((f[6],f[1],int(f[2]),int(f[0])))
    return D_,k31[fl]
h8=lambda y:int.from_bytes(hashlib.blake2b(min(y,rcs(y)).encode(),digest_size=8).digest(),'little')   # number of a read, the same for both strands
def origin(r,c,p,fl):   # where the CRAM has the read
    n,a,b=r.rsplit('_',2); return 'unmapped' if fl&4 else 'in the region' if c==n and int(a)-150<=p<=int(b) else 'within 100 kb' if c==n and int(a)-100000<=p<=int(b)+100000 else 'other place on the chromosomes' if re.fullmatch('chr([0-9]+|[XYM])',c) else 'unplaced contig of GRCh38' if c.endswith('_random') or c.startswith('chrUn') else 'alternate, decoy or HLA sequence'
def person(a):
    t,s,rows=a; full,uq=whole(s); out={}; tmp=tempfile.mkdtemp(dir=W+'/tmp')
    for r,(_,_,own,_,_),st_,d in load(t,s,rows):
        if d is None: continue
        q=[]; n=0; have=collections.Counter(); seen=set()
        for u in recruited(t,s,r):
            for h,y in fasta(u):
                if (h,y) not in seen: seen.add((h,y)); have[y]+=1
        for x in full.get(r,()):
            n+=1
            if have[x[0]]>0: have[x[0]]-=1
            else: q.append(x)
        S=d['S']; off=np.cumsum([0]+[len(x) for x in S]); win,wid,low=d['win'],d['wid'],d['low']; m=len(low); L=np.zeros(m); X=np.zeros(m); o=np.argsort(win,kind='stable'); w=win[o]; wi=wid[o]; og=collections.Counter(); placed=0
        PR=[]; RL=[]; hk=None
        if q:
            for i,h,rv,p,cg,b in align(tmp,S,[(f'q{j}',x[0]) for j,x in enumerate(q)]):
                if h<0: continue
                placed+=1; ops=[(int(n_),c) for n_,c in CG.findall(cg)]; a0=max(p+off[h]-(ops[0][0] if ops[0][1]=='S' else 0),off[h]); e=min(p+off[h]+sum(n_ for n_,c in ops if c in 'MD')+(ops[-1][0] if ops[-1][1]=='S' else 0),off[h+1]); i0=np.searchsorted(w,a0); i1=np.searchsorted(w,e-63,'right')
                if i1>i0:
                    np.add.at(L,wi[i0:i1],1); y=wi[i0:i1][low[wi[i0:i1]]]
                    if len(y): PR.append(np.stack([np.full(len(y),len(RL)),y])); RL.append(i); og[origin(r,*q[i][1:])]+=1
            if RL:
                hk=np.unique(np.concatenate([codes(x,31) for x in(*S,*((seqs(OWN[t],r,own) or ()) if t in OWN else ()))])); c=codes('N'.join(q[i][0] for i in RL),31); ow=np.repeat(np.arange(len(RL)),[len(q[i][0])+1 for i in RL])[:len(c)]; ok=c>=0; j=np.minimum(np.searchsorted(hk,c),len(hk)-1); ab=ok&(hk[j]!=c); j=np.minimum(np.searchsorted(uq,c),len(uq)-1); on=ok&(uq[j]==c)
                KL=(c[ab],np.bincount(ow[ab],minlength=len(RL)).astype(np.int32),np.bincount(ow[on],minlength=len(RL)).astype(np.int32),np.concatenate(PR,1).astype(np.int32),[origin(r,*q[i][1:]) for i in RL],np.array([h8(q[i][0]) for i in RL],np.uint64))   # 31-mers that the region lacks and their number per read, 31-mers only of the region per read, pairs of read and low syncmer, place in the CRAM, number of the read
            tb={}
            for i,y in enumerate(d['sq']): tb[y]=i; tb[rcs(y)]=i
            for x in q:
                for i in range(len(x[0])-62):
                    j=tb.get(x[0][i:i+63])
                    if j is not None: X[j]+=1
        c=np.concatenate([np.concatenate([codes(x,31),np.full(min(30,len(x)),-1)]) for x in S]); j=np.minimum(np.searchsorted(uq,c),max(len(uq)-1,0)); cs=np.concatenate([[0],np.cumsum((uq[j]==c) if len(uq) else np.zeros(len(c),bool))]); hh=np.searchsorted(off,win,'right')-1; T_=np.zeros(m); np.maximum.at(T_,wid,cs[np.minimum(win+63+87-30,off[hh+1])]-cs[np.maximum(win-87,off[hh])])   # 31-mers that only the region has around the syncmer: 0 = a missed read cannot be found
        out[r]=(L.astype(np.float32),X.astype(np.float32),T_.astype(np.int16),dict(full=n,not_recruited=len(q),placed=placed),og,KL if q and RL else None)
    shutil.rmtree(tmp); pickle.dump(out,open(f'{W}/lost/{t}/{s}.pkl','wb')); c=collections.Counter()
    for v in out.values(): c.update(v[3])
    return s,len(out),dict(c)
if __name__=='__main__':
    t=sys.argv[1]; J=sets(t); wrong={k[0] for k,v in J.items() if v[4].startswith('missing')}; P=set(sys.argv[3].split(',')) if len(sys.argv)>3 else None; os.makedirs(f'{W}/lost/{t}',exist_ok=True); A=collections.defaultdict(list); [A[s].append((r,v)) for (r,s),v in J.items() if r in wrong and (P is None or s in P) and (t!='sv-new' or v[3])]
    log('lost',t,'people',len(A)); n=collections.Counter()
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for s,c,d in x.map(person,[(t,s,v) for s,v in A.items()]): log(t,s,'sample-regions',c,d); n.update(d)
    log('end',t,dict(n)); open(f'{W}/lost.{t}.done','w').write('0\n')
