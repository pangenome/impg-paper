# Do the graph inputs lose less because their reads may have differences? The pairs of haplotypes scored again with the cosine of impg on the nodes of the FastGA graph (Reg of capall.py, COSIGT mask, node pairs are not stored and left out), with the reads counted in four ways (whyreads_cov.cpp):
# 'exact' = only reads whose best alignment has no difference, 'best' = the best alignment of every read, 'best and supplementary', 'rule' = the counts of the graph inputs (hits of the XA tag, weight 1 for every distinct start and end of a read). 'pack' = the counts stored by the benchmark (check).
# Reads aligned with bwa mem 0.7.18 -p -h 10000 -c 500 to the path sequences (bwa-mem2 2.2.1 in the benchmark). Sample-regions as whyreads_align.py. whyreads_graph.py TEST JOBS [all|fast] [REGIONS], fast = without 'rule', which needs all the hits of every read (bwa -h 10000)   output: graph/TEST/REGION.PART.pkl, graph.TEST.pkl, and the best alignment of every read (graph/TEST/best) for whyreads_align.py
from whyreads_align import *
WAYG=('exact','best','best and supplementary','rule','pack')
def spell(g,o):   # the path sequences from the graph itself (the graphs of sv-hgsvc were stored without them)
    S={}; c=str.maketrans('ACGTNacgtn','TGCANtgcan')
    with open(o,'w') as w:
        for l in sorted((l for l in open(g) if l[0] in'SP'),key=lambda l:l[0]=='P'):
            f=l.rstrip('\n').split('\t')
            if l[0]=='S': S[f[1]]=f[2]
            else: w.write(f'>{f[1]}\n'+''.join(S[x[:-1]] if x[-1]=='+' else S[x[:-1]].translate(c)[::-1] for x in f[2].split(','))+'\n')
    return o
def region(a):
    t,r,part,rows,how=a; tmp=tempfile.mkdtemp(dir=W+'/tmp'); g_=f'{GD[t]}/graphs/impgd/{r}'; V,keep,wt=pickle.load(open(f'{W0}/mask/{t}.impgd/{r}.pkl','rb')); names=[]; F=[]; out=[]; K=Ask(tmp)
    for k,c in V.items():
        try: names.append(split(k)); F.append({x:v for x,v in c.items() if isinstance(x,str)})
        except ValueError: pass
    G=Reg(F,lambda k:k in keep); ln={}; P={}
    for l in open(g_+'/g.gfa'):
        f=l.split('\t',3)
        if l[0]=='S': ln[f[1]]=len(f[2].strip())
        elif l[0]=='P': P[f[1]]=[x[:-1] for x in f[2].split(',')]
    PN=list(pickle.load(open(f'{W}/seq/{t}/{r}.ix','rb'))); pan=[split(n) for n in PN]
    def ov(nm,n): c0,a0,b0=split(n) if isinstance(n,str) else n; y=[(min(b0,e)-max(a0,b),i) for i,(m0,b,e) in enumerate(nm) if m0==c0]; return max(y)[1] if y and max(y)[0]>0 else None
    back=[ov(pan,n) for n in names]; pth={}
    for n in P:
        try: i=ov(names,n)
        except ValueError: continue
        if i is not None: pth[i]=n
    fa=g_+'/paths.fa' if os.path.exists(g_+'/paths.fa') else spell(g_+'/g.gfa',tmp+'/paths.fa'); x=subprocess.run([W+'/bwa','index','-p',tmp+'/x',fa],capture_output=True); assert x.returncode==0,x.stderr[-300:]
    for s,(pr,tr,own,bad,cls) in rows:
        q=[ov(names,n) for n in(*pr,*tr)]; pk=glob.glob(f'{PK[t]}/{r}/{s}.pack.tsv*'); tq=seqs(t,r,tr); o=dict(r=r,s=s,bad=bad,cls=cls,own=tuple(x.split('(')[0] for x in tr)); out.append(o)
        if None in q or not pk or tq is None or not len(G.keys): o['status']='no candidate, no counts or no node'; continue
        p1=subprocess.Popen(['zcat',*recruited(t,s,r)],stdout=subprocess.PIPE); p2=subprocess.Popen([W+'/bwa','mem','-p','-h',{'all':'10000','fast':'5'}[how],'-c','500','-t','1','-v','1',tmp+'/x','-'],stdin=p1.stdout,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL); p3=subprocess.run([W+'/whyreads_cov',g_+'/g.gfa',f'{W}/graph/{t}/best/{r}.{s}.tsv'],stdin=p2.stdout,capture_output=True,text=True); p1.stdout.close(); p2.stdout.close(); assert p1.wait()==0 and p2.wait()==0 and p3.returncode==0,p3.stderr[-300:]
        C=[{} for _ in range(5)]
        for l in p3.stdout.split('\n'):
            if l: f=l.split('\t'); [c.__setitem__(f[0],float(y)/ln[f[0]]) for c,y in zip(C,f[1:])]
        for l in (gzip.open(pk[0],'rt') if pk[0].endswith('.gz') else open(pk[0])):
            if l[0]!='#': f=l.split('\t'); C[4][f[0]]=float(f[2])/ln[f[0]]
        if how=='fast': C[3]=None
        d=np.array([abs(C[3].get(n,0)-C[4].get(n,0)) for n in ln]) if C[3] is not None else np.zeros(0); o.update(status='ok',count=[float(y) for y in p3.stderr.split('COUNT ')[1].split()],differ=int((d>.02*np.array([max(C[4].get(n,0),1) for n in ln])).sum()) if len(d) else 0,nodes=len(d),first=[],tie=[])
        for c in C:
            if c is None: o['first'].append((None,None)); o['tie'].append((False,False)); continue
            tp,b=G.top(np.array([c.get(k,0) for k in G.keys]),[(q[0],q[1]),(q[2],q[3])]); fp=tuple(None if back[int(i)] is None else PN[back[int(i)]] for i in b); o['first'].append(fp); o['tie'].append(tp)
            if None not in fp: [K.want(cn,tn,lambda:seqs(t,r,[cn])[0],lambda:tq[i]) for cn in fp for i,tn in enumerate(o['own'])]
        # bases of the reads at the low and deciding syncmers of the true pair, per copy, against the median node (30 bases or more) of the true pair
        fi=FI.get((r,s)); z=np.load(f'{W}/walk/{t}/{r}.npz',allow_pickle=True); nm=[(x[0],int(x[1]),int(x[2])) for x in z['names']]; off=z['off']; ps=[pth.get(i) for i in q[2:]]; o['low']=None
        if fi is None or None in ps: continue
        did=set(fi[4].tolist()); k=collections.Counter(x for n in ps for x in P[n]); R=np.zeros(5); m=0; e=[]
        for c in C:
            if c is None: e.append(np.nan); continue
            y=np.array([c.get(n,0)/v for n,v in k.items() if ln[n]>=30]); w=np.array([ln[n]*v for n,v in k.items() if ln[n]>=30]); i=np.argsort(y); e.append(y[i][np.searchsorted(np.cumsum(w[i]),w.sum()/2)] if len(y) else np.nan)
        for n,x in zip(ps,tr):
            i=ov(nm,x); c0,a0,b0=split(x); _,a1,b1=split(n); w=np.abs(z['ids'][off[i]:off[i+1]]); y=z['pos'][off[i]:off[i+1]]; y=y[np.isin(w,fi[4])&(y>=max(a0,a1))&(y+63<=min(b0,b1))]-a1; L=np.array([ln[u] for u in P[n]])
            if len(y): m+=len(y); R+=[(lambda cs:((cs[y+63]-cs[y])/63).sum())(np.concatenate([[0],np.cumsum(np.repeat(np.array([c.get(u,0)/k[u] for u in P[n]]),L))])) if c is not None else np.nan for c in C]
        o['low']=(m,R/np.array(e))
    K.run()
    for o in out:
        if o['status']=='ok': o['qv']=[None if None in fp else K.pair(fp,o['own']) for fp in o['first']]
    shutil.rmtree(tmp); pickle.dump(out,open(f'{W}/graph/{t}/{r}.{part}.pkl','wb')); return r,part,out
if __name__=='__main__':
    t=sys.argv[1]; how=sys.argv[3] if len(sys.argv)>3 else 'all'; assert how in('all','fast'); A,n=chosen(t,set(sys.argv[4].split(',')) if len(sys.argv)>4 else None); os.makedirs(f'{W}/graph/{t}/best',exist_ok=True); B=collections.defaultdict(set); [B[s].add(a[1]) for a in A for s,_ in a[3]]; log('graph',t,how,'parts',len(A),n); FI={}; R=[]
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for o in x.map(fills,[(t,s,v) for s,v in B.items()]): FI.update(o)
    A.sort(key=lambda x:-len(x[3])*os.path.getsize(f'{W}/seq/{t}/{x[1]}.fa'))
    with ProcessPoolExecutor(int(sys.argv[2])) as x:   # forked after the low syncmers are read
        for r,pa,o in x.map(region,[(*a,how) for a in A]): R+=o; log(r,'part',pa,'sample-regions',len(o))
    pickle.dump(R,open(f'{W}/graph.{t}.pkl','wb')); ok=[x for x in R if x['status']=='ok']; Q=pickle.load(open(W+'/others.pkl','rb')); log('end',t,'sample-regions',len(R),dict(collections.Counter(x['status'] for x in R)),'| nodes where the rule and the stored counts differ by over 2%:',sum(x['differ'] for x in ok),'of',sum(x['nodes'] for x in ok))
    for nme in('wrong, reads missing','wrong, other cause','right'):
        y=[x for x in ok if grp(x['cls'],x['bad'])==nme]
        if not y: continue
        c=np.array([x['count'] for x in y]).sum(0); lw=[x['low'] for x in y if x['low'] is not None and x['low'][0] and np.isfinite(x['low'][1][[0,1,2,4]]).all()]; m=sum(l[0] for l in lw); v=sum(l[1] for l in lw)/max(m,1) if lw else np.full(5,np.nan)
        print(f'{t} SYNG {nme}: {len(y)} sample-regions, FastGA in the benchmark has both haplotypes right in {sum(Q.get((t,"FastGA",x["s"],x["r"]))==2 for x in y)} | reads {c[0]:.0f}, clipped {c[1]:.0f}, distinct starts and ends per read aligned end to end {c[3]/max(c[0]-c[1],1):.2f}, per clipped read {c[5]/max(c[1],1):.2f}, bases by the rule over bases of the best alignment {c[9]/max(c[8],1):.2f} and {c[11]/max(c[10],1):.2f}')
        for i,wy in enumerate(WAYG):
            if how=='fast' and wy=='rule': continue
            print(f'   {wy}: bases at the low and deciding syncmers over the expected {v[i]:.2f} ({m} copies), true pair first {sum(bool(x["tie"][i][1]) for x in y)}, both haplotypes with QV over 33 {sum(x["qv"][i] is not None and min(x["qv"][i])>33 for x in y)}, same as FastGA in the benchmark {sum((x["qv"][i] is not None and min(x["qv"][i])>33)==(Q.get((t,"FastGA",x["s"],x["r"]))==2) for x in y)}')
    open(f'{W}/graph.{t}.done','w').write('0\n')
