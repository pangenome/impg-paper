# COSIGT where SYNG is wrong: the checks of whyreads_graph.py and whyreads_decide.py on COSIGT's own graphs (PGGB, COSIGT's mask, plain cosine, all paths of the graph as candidates). The benchmark deleted the reads per node, so every read is aligned again
# (bwa mem 0.7.18 with COSIGT's -p -h 10000 -c 500, the benchmark ran bwa-mem2 2.2.1) and counted by whyreads_cov.cpp. Check: how often these calls are right where COSIGT in the benchmark is.
# Calls with only the reads without a difference ('exact'), the best alignment of every read, best and supplementary, and COSIGT's rule (all hits, only mode all). Then the nodes of which the true pair has more copies than the pair SYNG called: reads over the expected
# (copies x reads per copy of the true pair, median of its nodes of 30 bases or more after the mask, weighted by length). Sample-regions as whyreads_align.py. The COSIGT graphs of sv-hgsvc are not on disk.
# whyreads_cosigt.py TEST JOBS [all|fast] [REGIONS]   output: cosigt/TEST/REGION.PART.pkl, cosigt.TEST.pkl, table on the screen
from whyreads_graph import *
CW=('exact','best','best and supplementary','rule')
class Cos(Reg):
    def __init__(s,M): s.M=M; s.w=1.; g=M@M.T; d=np.diag(g); s.n=np.sqrt(np.maximum(d[:,None]+d[None,:]+2*g,1e-300))
def region(a):
    t,r,part,rows,how=a; d0=f'{GD[t]}/graphs/cosigt/{r}'; tmp=tempfile.mkdtemp(dir=W+'/tmp'); K=Ask(tmp); out=[]
    T=[l.rstrip('\n').split('\t') for l in gzip.open(f'{d0}/paths/{r}.tsv.gz','rt')]; nd=[x[5:] for x in T[0][1:]]; names=[split(x[0]) for x in T[1:]]; M=np.array([x[1:] for x in T[1:]],float)
    keep=np.array([int(x) for x in open(f'{d0}/paths/{r}.mask.tsv')])==1; assert len(keep)==len(nd)==M.shape[1],(r,len(keep),len(nd)); G=Cos(M[:,keep]) if keep.any() else None
    x=gzip.open(f'{d0}/view/{r}.gfa.gz','rb').read(); open(tmp+'/g.gfa','wb').write(x); ln={f[1]:len(f[2].strip()) for f in (l.split('\t',3) for l in x.decode().split('\n')) if f[0]=='S'}; L=np.array([ln[n] for n in nd],float)
    PN=list(pickle.load(open(f'{W}/seq/{t}/{r}.ix','rb'))); pan=[split(n) for n in PN]
    def ov(nm,n): c0,a0,b0=split(n) if isinstance(n,str) else n; y=[(min(b0,e)-max(a0,b),i) for i,(m0,b,e) in enumerate(nm) if m0==c0]; return max(y)[1] if y and max(y)[0]>0 else None
    back=[ov(pan,n) for n in names]; x=subprocess.run([W+'/bwa','index','-p',tmp+'/x',f'{d0}/{r}.fasta.gz'],capture_output=True); assert x.returncode==0,x.stderr[-300:]
    for s,(pr,tr,own,bad,cls) in rows:
        q=[ov(names,n) for n in(*pr,*tr)]; tq=seqs(t,r,tr); o=dict(r=r,s=s,bad=bad,cls=cls,own=tuple(x.split('(')[0] for x in tr)); out.append(o)
        if tq is None or G is None: o['status']='no true sequence or no node after the mask'; continue
        p1=subprocess.Popen(['zcat',*recruited(t,s,r)],stdout=subprocess.PIPE); p2=subprocess.Popen([W+'/bwa','mem','-p','-h',{'all':'10000','fast':'5'}[how],'-c','500','-t','1','-v','1',tmp+'/x','-'],stdin=p1.stdout,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL); p3=subprocess.run([W+'/whyreads_cov',tmp+'/g.gfa'],stdin=p2.stdout,capture_output=True,text=True); p1.stdout.close(); p2.stdout.close(); assert p1.wait()==0 and p2.wait()==0 and p3.returncode==0,p3.stderr[-300:]
        y={f[0]:f[1:] for f in (l.split('\t') for l in p3.stdout.split('\n') if l)}; C=np.array([y[n] for n in nd],float).T/L; o.update(status='ok',first=[],tie=[],dec=[],known=None not in q)
        for i,c in enumerate(C):
            if i==3 and how=='fast': o['first'].append((None,None)); o['tie'].append(False); o['dec'].append(None); continue
            tp,b=G.top(c[keep],[(q[2],q[3])] if None not in q[2:] else []); fp=tuple(None if back[int(j)] is None else PN[back[int(j)]] for j in b); o['first'].append(fp); o['tie'].append(bool(tp and tp[0]))
            if None not in fp: [K.want(cn,tn,lambda:seqs(t,r,[cn])[0],lambda:tq[j]) for cn in fp for j,tn in enumerate(o['own'])]
            if None in q: o['dec'].append(None); continue
            kc,kt=M[q[0]]+M[q[1]],M[q[2]]+M[q[3]]; w=keep&(kt>0)&(L>=30); z=c[w]/kt[w]; j=np.argsort(z); e=z[j][np.searchsorted(np.cumsum((L[w]*kt[w])[j]),(L[w]*kt[w]).sum()/2)] if w.any() else 0.; g=keep&(kt>kc); h=keep&(kt>0)
            o['dec'].append((e,int(g.sum()),c[g].sum(),(e*kt[g]).sum(),int((c[g]<.5*e*kt[g]).sum()),int(h.sum()),int((c[h]<.5*e*kt[h]).sum())))
    K.run()
    for o in out:
        if o['status']=='ok': o['qv']=[None if None in fp else K.pair(fp,o['own']) for fp in o['first']]
    shutil.rmtree(tmp); pickle.dump(out,open(f'{W}/cosigt/{t}/{r}.{part}.pkl','wb')); return r,part,out
if __name__=='__main__':
    t=sys.argv[1]; how=sys.argv[3] if len(sys.argv)>3 else 'all'; assert how in('all','fast'); A,n=chosen(t,set(sys.argv[4].split(',')) if len(sys.argv)>4 else None); os.makedirs(f'{W}/cosigt/{t}',exist_ok=True); log('cosigt',t,how,'parts',len(A),n)
    none={a[1] for a in A if not os.path.exists(f'{GD[t]}/graphs/cosigt/{a[1]}/paths/{a[1]}.mask.tsv')}; log('regions without a COSIGT graph on disk',len(none),'sample-regions left out',sum(len(a[3]) for a in A if a[1] in none)); A=sorted((a for a in A if a[1] not in none),key=lambda x:-len(x[3])*os.path.getsize(f'{W}/seq/{t}/{x[1]}.fa')); R=[]
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for r,pa,o in x.map(region,[(*a,how) for a in A]): R+=o; log(r,'part',pa,'sample-regions',len(o))
    pickle.dump(R,open(f'{W}/cosigt.{t}.pkl','wb')); ok=[x for x in R if x['status']=='ok']; Q=pickle.load(open(W+'/others.pkl','rb')); log('end',t,'sample-regions',len(R),dict(collections.Counter(x['status'] for x in R)),'called pair or true pair not in the graph',sum(not x['known'] for x in ok))
    for nme in('wrong, reads missing','wrong, other cause','right'):
        y=[x for x in ok if grp(x['cls'],x['bad'])==nme]; B=lambda x:Q.get((t,'COSIGT',x['s'],x['r']))==2; good=lambda x,i:x['qv'][i] is not None and min(x['qv'][i])>33
        if not y: continue
        print(f'{t} SYNG {nme}: {len(y)} sample-regions, COSIGT in the benchmark has both haplotypes right in {sum(map(B,y))}')
        for i,wy in enumerate(CW):
            if how=='fast' and wy=='rule': continue
            print(f'   {wy}: both haplotypes with QV over 33 {sum(good(x,i) for x in y)}, same as COSIGT in the benchmark {sum(good(x,i)==B(x) for x in y)}, true pair first {sum(x["tie"][i] for x in y)}')
            for w,z in(('all',y),('COSIGT right',[x for x in y if B(x)]),('COSIGT wrong',[x for x in y if not B(x)])):
                v=np.array([x['dec'][i] for x in z if x['dec'][i] is not None],float).reshape(-1,7); s=v.sum(0); h=v[v[:,1]>0]
                if len(v) and i in(0,1,3): print(f'      {w}: {len(v)} | nodes of the true pair after the mask {s[5]:.0f}, under half of the expected reads {100*s[6]/max(s[5],1):.1f}% | nodes that tell the true pair from the pair of SYNG {s[1]:.0f}, under half {100*s[4]/max(s[1],1):.1f}%, reads over the expected {s[2]/max(s[3],1e-9):.2f}, sample-regions under half {int((h[:,2]<.5*h[:,3]).sum())}, without such a node {len(v)-len(h)}')
    open(f'{W}/cosigt.{t}.done','w').write('0\n')
