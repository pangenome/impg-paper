# Is the mask of the graphs the reason why they lose less where SYNG misses the reads? SYNG scored again (cosine of impg, Reg of capall.py, the exact counts of SYNG) after we also leave out the syncmers that lie on nodes that the mask of the graph leaves out: half or more of the bases of all their copies on the paths of the graph.
# Controls: as many syncmers left out at random, drawn from all of them (fixed seed), and the sample-regions where SYNG is right. A neighbour pair is left out with either of its syncmers. Sample-regions as whyreads_align.py, or every scored sample-region of the test (every, for the net effect). QV as 07-score.py.
# whyreads_mask.py TEST JOBS [impgd|impgw|cosigt] [REGIONS|every]   output: mask.TEST.GRAPH.pkl or mask.TEST.GRAPH.every.pkl, table on the screen
from whyreads_align import *; from whyreads_blind import load_graph; import random
WM=('as SYNG counts',"with the graph's mask",'as many syncmers left out at random')
def region(a):
    t,r,part,rows,al=a; c=r.split('_')[0]; tmp=tempfile.mkdtemp(dir=W+'/tmp'); z=np.load(f'{W}/walk/{t}/{r}.npz',allow_pickle=True); nm=[(x[0],int(x[1]),int(x[2])) for x in z['names']]; off=z['off']; st=z['ids'].astype(np.int64); pos=z['pos']; K=Ask(tmp); out=[]; F=[]
    def ov(n): c0,a0,b0=split(n) if isinstance(n,str) else n; y=[(min(b0,e)-max(a0,b),i) for i,(m0,b,e) in enumerate(nm) if m0==c0]; return max(y)[1] if y and max(y)[0]>0 else None
    names=list(pickle.load(open(f'{W}/seq/{t}/{r}.ix','rb'))); back={}; [back.setdefault(ov(n),n) for n in names if ov(n) is not None]
    for i in range(len(nm)): w=st[off[i]:off[i+1]].tolist(); f=collections.Counter(abs(k) for k in w); f.update(min((x,y),(-y,-x)) for x,y in zip(w,w[1:])); F.append(f)
    ln,P,Q,keep=load_graph(t,r,al); tot=collections.Counter(); cut=collections.Counter()
    for n,(c0,a1,b1) in Q.items():
        j=ov((c0,a1,b1))
        if j is None: continue
        y=pos[off[j]:off[j+1]]; w=np.abs(st[off[j]:off[j+1]]); h=(y>=a1)&(y+63<=b1); cs=np.concatenate([[0],np.cumsum(np.repeat(np.array([m not in keep for m in P[n]]),[ln[m] for m in P[n]]))]); u=y[h]-a1; v=cs[u+63]-cs[u]
        [tot.__setitem__(k,tot[k]+63) or cut.__setitem__(k,cut[k]+b) for k,b in zip(w[h].tolist(),v.tolist())]
    G=None
    for s,(pr,tr,own,bad,cls) in rows:
        N={};E={};X=set()
        with tarfile.open(f'{D}/{t}/{c}.{s}.tar.gz') as T:
            m=next((m for m in T if re.sub(r'.*(chr.*)\.tsv',r'\1',m.name)==r),None)
            if m is None: out.append(dict(r=r,s=s,bad=bad,cls=cls,status='no dump')); continue
            for l in io.TextIOWrapper(T.extractfile(m)):
                f=l.split('\t')
                if l[0]=='N': N[int(f[1])]=int(f[2]); X.add(int(f[1])) if f[3][0]=='1' else None
                elif l[0]=='E': E[tuple(map(int,f[1].split(',')))]=math.floor(float(f[2])+.5)
        if G is None:
            S0={k for f in F for k in f if isinstance(k,int)}-X; gone={k for k in S0 if tot[k] and cut[k]>=.5*tot[k]}; rnd=set(random.Random(1).sample(sorted(S0),len(gone))); G=[]
            for B in(X,X|gone,X|rnd): G.append(Reg(F,lambda k:k not in B if isinstance(k,int) else abs(k[0]) not in B and abs(k[1]) not in B))
        tq=seqs(t,r,tr); o=dict(r=r,s=s,bad=bad,cls=cls,own=tuple(x.split('(')[0] for x in tr)); out.append(o)
        if tq is None: o['status']='no true sequence'; continue
        o.update(status='ok',size=(len(S0),len(gone),len(rnd)),first=[])
        for g in G:
            if not len(g.keys): o['first'].append((None,None)); continue
            b=g.top(np.array([(N if isinstance(k,int) else E).get(k,0) for k in g.keys],float),[])[1]; fp=tuple(back.get(int(i)) for i in b); o['first'].append(fp)
            if None not in fp: [K.want(cn,tn,lambda:seqs(t,r,[cn])[0],lambda:tq[i]) for cn in fp for i,tn in enumerate(o['own'])]
    K.run()
    for o in out:
        if o['status']=='ok': o['qv']=[None if None in fp else K.pair(fp,o['own']) for fp in o['first']]
    shutil.rmtree(tmp); return r,part,out
if __name__=='__main__':
    t=sys.argv[1]; al=sys.argv[3] if len(sys.argv)>3 else 'impgd'; ev=len(sys.argv)>4 and sys.argv[4]=='every'
    if ev:
        J=collections.defaultdict(list); [J[r].append((s,v)) for (r,s),v in sorted(sets(t).items())]; g0={'impgd':f'{W0}/mask/{t}.impgd/%s.pkl','impgw':f'{W0}/mask/{t}.impgw/%s.pkl','cosigt':f'{GD[t]}/graphs/cosigt/%s/paths/'}[al]; no={r for r in J if not os.path.exists(g0%r)}; A=[(t,r,i,v[i*12:i*12+12]) for r,v in J.items() if r not in no for i in range((len(v)+11)//12)]; n={'every scored sample-region':sum(map(len,J.values())),'without a graph':sum(len(J[r]) for r in no)}
    else: A,n=chosen(t,set(sys.argv[4].split(',')) if len(sys.argv)>4 else None)
    nme={'impgd':'FastGA','impgw':'wfmash','cosigt':'COSIGT'}[al]; log('mask',t,nme,'parts',len(A),n); R=[]
    A.sort(key=lambda x:-len(x[3])*os.path.getsize(f'{W}/seq/{t}/{x[1]}.fa'))
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for r,pa,o in x.map(region,[(*a,al) for a in A]): R+=o; log(r,'part',pa,'sample-regions',len(o))
    pickle.dump(R,open(f'{W}/mask.{t}.{al}'+('.every' if ev else '')+'.pkl','wb')); ok=[x for x in R if x['status']=='ok']; O=pickle.load(open(W+'/others.pkl','rb')); log('end',t,nme,'sample-regions',len(R),dict(collections.Counter(x['status'] for x in R)))
    for g in('wrong, reads missing','wrong, other cause','right','every one' if ev else ''):
        y=[x for x in ok if g in(grp(x['cls'],x['bad']),'every one')]; good=lambda x,i:x['qv'][i] is not None and min(x['qv'][i])>33; B=lambda x:O.get((t,nme,x['s'],x['r']))==2
        if y: q=np.array([x['size'] for x in y]).sum(0); print(f'{t} | SYNG {g} | {nme}: {len(y)} sample-regions, both haplotypes with QV over 33: '+', '.join(f'{w} {sum(good(x,i) for x in y)}' for i,w in enumerate(WM))+f', {nme} in the benchmark {sum(map(B,y))} (right in both {sum(good(x,1) and B(x) for x in y)}) | syncmers after the mask of SYNG {q[0]}, left out by the mask of the graph {100*q[1]/q[0]:.1f}%, at random {100*q[2]/q[0]:.1f}%')
