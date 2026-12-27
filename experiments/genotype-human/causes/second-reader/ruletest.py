# What do the mask rules cost in good haplotypes? python3 ruletest.py TEST ALIGNER PART PARTS. All pairs scored with impg's cosine (sqrt-idf, nodes only) under three rules:
# mask (as impg), mask with ties ordered by the cosine over all nodes (tieall.py), no mask. QV of every called haplotype by own edit distance on the panel sequences of the graph.
import csv,collections,gzip,glob,os,sys,math,time,subprocess
import numpy as np
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9); M='/moosefs/guarracino/impg-paper'; O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; I='/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec/target/release/impg'
G={'cmrg-hprc':M+'/genotype-human-new/cmrg-hprc/graphs','cmrg-hgsvc':M+'/genotype-human-new/cmrg-new/graphs'}
RUN={('cmrg-hprc','impgd'):M+'/genotype-human-full38/tux09/run/impgd',('cmrg-hprc','impgw'):M+'/genotype-human-full38/tux08/run/impgw',('cmrg-hgsvc','impgd'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux09/run/impgd',('cmrg-hgsvc','impgw'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux08/run/impgw'}
N2=M+'/genotype-human-new/'
PANEL={'cmrg-hprc':'cmrg-hprc','cmrg-1X':'cmrg-hprc','cmrg-2X':'cmrg-hprc','cmrg-5X':'cmrg-hprc','cmrg-hgsvc':'cmrg-hgsvc','cmrg-new':'cmrg-hgsvc','sv-hprc':'sv-hprc','sv-hgsvc':'sv-hgsvc','sv-new':'sv-hprc'}
G.update({'sv-hprc':M+'/genotype-human-new/sv-new/graphs','sv-hgsvc':M+'/genotype-human-sv/graphs'}); RUN.update({('sv-hprc','impgd'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgd',('sv-hprc','impgw'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgw',('sv-hgsvc','impgd'):M+'/genotype-human-sv/out/tux09/run/impgd',('sv-hgsvc','impgw'):M+'/genotype-human-sv/out/tux08/run/impgw'})
PK=lambda p,t,al: RUN[p,al] if t==p else f'{N2}{t}/out/all/run/{al}'
RC=str.maketrans('ACGTN','TGCAN'); KMAX=1500; NOFREE='SKIP_NO_MASK' in os.environ   # SKIP_NO_MASK=1 leaves the third rule out (column 6 repeats the first)
def job(a):
    p,t,al,r,rows=a; g=f'{G[p]}/{al}/{r}/g.gfa'; seg={}; pa={}
    for l in open(g):
        f=l.rstrip('\n').split('\t')
        if f[0]=='S': seg[f[1]]=f[2].upper()
        elif f[0]=='P': pa[f[1]]=f[2].split(',')
    names=sorted(pa); keys=list(seg); ix={k:i for i,k in enumerate(keys)}; X=np.zeros((len(names),len(keys)))
    for i,n in enumerate(names):
        for y in pa[n]: X[i,ix[y[:-1]]]+=1
    b=f'{O}r.{t}.{al}.{r}'; pk=sorted(glob.glob(f'{RUN[p,al]}/{r}/*.pack.tsv.gz'))[-1]; open(b+'.pack','wb').write(gzip.open(pk).read())
    q=subprocess.run([I,'genotype','cos','--graph',g,'-p',b+'.pack','--ploidy','2','--top-n','1','--graph-contribution-model','length-normalized','-t','1','--emit-report',b+'.rep','-O',b+'.out'],capture_output=True,text=True,env={**os.environ,'LD_LIBRARY_PATH':M+'/genotype-human-holdout/lib'}); assert q.returncode==0
    kept=set(); sec=''
    for l in open(b+'.rep'):
        if l.startswith('#section'): sec=l.rstrip('\n').split('\t')[1]; continue
        if sec=='sample_locus_features' and not l.startswith('feature_id'): kept.add(l.split('\t')[1])
        if sec=='candidates': break
    [os.remove(b+e) for e in('.pack','.rep','.out')]
    H=len(names); car=(X>0).sum(0); w=np.log(H/car); km=np.array([k in kept for k in keys]); ln=np.array([len(seg[k]) for k in keys],float)
    def prep(m): W=w*m; g2=(X*W)@X.T; d=np.diag(g2); return W,np.sqrt(np.maximum(d[:,None]+d[None,:]+2*g2,1e-300))
    W1,n1=prep(km); W2,n2=prep(np.ones(len(keys))); iu=np.triu_indices(H); calls=[]
    for s,tr,sp in rows:
        x=np.zeros(len(keys))
        for l in gzip.open(f'{PK(p,t,al)}/{r}/{s}.pack.tsv.gz','rt'):
            if l[0]!='#': f=l.split('\t'); x[ix[f[0]]]=float(f[2])
        x/=ln; d=X@(W1*x); c=((d[:,None]+d[None,:])/n1)[iu]; m=c.max(); tie=c>=m*(1-1e-10); d=X@(W2*x); e=((d[:,None]+d[None,:])/n2)[iu]; A=int(np.flatnonzero(tie)[0]); e2=np.where(tie,e,-1); B=int(np.flatnonzero(e2>=e2.max()*(1-1e-10))[0]); C=int(np.flatnonzero(e>=e.max()*(1-1e-10))[0])
        P=[(names[iu[0][k]],names[iu[1][k]]) for k in(A,B,A if NOFREE else C)]; calls.append((s,tr,[tuple(sp),*P],int(tie.sum())))
    S={n:''.join(seg[y[:-1]] if y[-1]=='+' else seg[y[:-1]].translate(RC)[::-1] for y in v) for n,v in pa.items()}; ref=S[next(n for n in S if 'grch38' in n)]; F1={ref[i:i+31] for i in range(len(ref)-30)}; rr=ref.translate(RC)[::-1]; F2={rr[i:i+31] for i in range(len(rr)-30)}
    for n,v in S.items():
        z=[v[i:i+31] for i in range(0,len(v)-30,20)]
        if sum(k in F2 for k in z)>sum(k in F1 for k in z): S[n]=v.translate(RC)[::-1]
    if t in('cmrg-new','sv-new'):   # the new people are in the graphs of the other panel
        sg={}; L=[l.rstrip('\n').split('\t') for l in open(f"{G[{'cmrg-new':'cmrg-hprc','sv-new':'sv-hgsvc'}[t]]}/{al}/{r}/g.gfa")]; sg={f[1]:f[2].upper() for f in L if f[0]=='S'}; tn={n for _,tr,_,_ in calls for n in tr}
        for f in L:
            if f[0]=='P' and f[1] in tn:
                v=''.join(sg[y[:-1]] if y[-1]=='+' else sg[y[:-1]].translate(RC)[::-1] for y in f[2].split(',')); z=[v[i:i+31] for i in range(0,len(v)-30,20)]; S[f[1]]=v.translate(RC)[::-1] if sum(k in F2 for k in z)>sum(k in F1 for k in z) else v
        miss=tn-S.keys(); calls=[c for c in calls if not set(c[1])&miss]
    need={(a1,t1) for _,tr,P,_ in calls for a in P for a1 in a for t1 in tr}; use=sorted({x for y in need for x in y}); iu2={n:i for i,n in enumerate(use)}; need=sorted(need)
    z=subprocess.run([O+'ed'],input=f'{len(use)}\n'+'\n'.join(S[n] for n in use)+f'\n{len(need)} {KMAX}\n'+'\n'.join(f'{iu2[a]} {iu2[b2]}' for a,b2 in need)+'\n',capture_output=True,text=True,check=True).stdout.split(); assert len(z)==len(need)
    qv={k:-10*math.log10(max(.5,int(v))/max(len(S[k[0]]),len(S[k[1]]))) for k,v in zip(need,z)}; out=[]
    for s,tr,P,nt in calls:
        o=[]
        for a in P: a1=(qv[a[0],tr[0]],qv[a[1],tr[1]]); a2=(qv[a[0],tr[1]],qv[a[1],tr[0]]); b3=a1 if sum(a1)>=sum(a2) else a2; o.append(sum(v>33 for v in b3))
        out.append((r,s,*o,nt,*(tuple(sorted(P[i]))==tuple(sorted(P[0])) for i in(1,2,3)),tuple(sorted(P[1]))==tuple(sorted(P[2]))))
    return out
if __name__=='__main__':
    t,al,part,parts=sys.argv[1:3]+list(map(int,sys.argv[3:5])); p=PANEL[t]; t0=time.time(); J=collections.defaultdict(list); PN={'impgd':'FastGA','impgw':'wfmash'}[al]; gene={}
    for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
        if x['test']==t and x['program']==PN and x['status']=='ok': J[x['region']].append((x['sample'],(x['true_1'],x['true_2']),(x['pred_1'],x['pred_2'])))
    R=sorted(J)[part::parts]; o=open(f'{O}/rule.{t}.{al}.{part}.tsv','w'); T=[0]*4; n=0; same=[0]*4
    with ProcessPoolExecutor(4) as x:
        for v in x.map(job,[(p,t,al,r,J[r]) for r in R]):
            for y in v: print(*y,sep='\t',file=o); n+=1; T=[a+b for a,b in zip(T,y[2:6])]; same=[a+b for a,b in zip(same,y[7:11])]
    print(t,al,'part',part,'regions',len(R),'sample-regions',n,'of',sum(len(J[r]) for r in R),'good haplotypes: stored calls',T[0],'| own mask rule',T[1],'| ties by all nodes',T[2],'| no mask',T[3],'| same pair as stored: mask',same[0],'tie rule',same[1],'no mask',same[2],f'{time.time()-t0:.0f} s')
