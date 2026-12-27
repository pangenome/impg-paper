# MPG, HBM, FCGR2B: good haplotypes when the sequences over twice the median length are no candidates (fourth rule). python3 longdrop.py TEST ALIGNER 0 1
# from ruletest.py. What do the mask rules cost in good haplotypes? python3 ruletest.py PANEL TEST ALIGNER PART PARTS. All pairs scored with impg's cosine (sqrt-idf, nodes only) under three rules:
# mask (as impg), mask with ties ordered by the cosine over all nodes (tieall.py), no mask. QV of every called haplotype by own edit distance on the panel sequences of the graph.
import csv,collections,gzip,glob,os,sys,math,time,subprocess
import numpy as np
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9); M='/moosefs/guarracino/impg-paper'; O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; I='/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec/target/release/impg'
G={'cmrg-hprc':M+'/genotype-human-new/cmrg-hprc/graphs','cmrg-hgsvc':M+'/genotype-human-new/cmrg-new/graphs'}
RUN={('cmrg-hprc','impgd'):M+'/genotype-human-full38/tux09/run/impgd',('cmrg-hprc','impgw'):M+'/genotype-human-full38/tux08/run/impgw',('cmrg-hgsvc','impgd'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux09/run/impgd',('cmrg-hgsvc','impgw'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux08/run/impgw'}
N2=M+'/genotype-human-new/'
PANEL={'cmrg-hprc':'cmrg-hprc','cmrg-1X':'cmrg-hprc','cmrg-2X':'cmrg-hprc','cmrg-5X':'cmrg-hprc','cmrg-hgsvc':'cmrg-hgsvc','cmrg-new':'cmrg-hgsvc','sv-hprc':'sv-hprc','sv-hgsvc':'sv-hgsvc'}
G.update({'sv-hprc':M+'/genotype-human-new/sv-new/graphs','sv-hgsvc':M+'/genotype-human-sv/graphs'}); RUN.update({('sv-hprc','impgd'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgd',('sv-hprc','impgw'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgw',('sv-hgsvc','impgd'):M+'/genotype-human-sv/out/tux09/run/impgd',('sv-hgsvc','impgw'):M+'/genotype-human-sv/out/tux08/run/impgw'})
PK=lambda p,t,al: RUN[p,al] if t==p else f'{N2}{t}/out/all/run/{al}'
RC=str.maketrans('ACGTN','TGCAN'); KMAX=1500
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
    W1,n1=prep(km); W2,n2=prep(np.ones(len(keys))); iu=np.triu_indices(H); calls=[]; LE=np.array([sum(len(seg[y[:-1]]) for y in pa[n]) for n in names]); lg=LE>2*np.median(LE); lp=lg[iu[0]]|lg[iu[1]]
    for s,tr,sp in rows:
        x=np.zeros(len(keys))
        for l in gzip.open(f'{PK(p,t,al)}/{r}/{s}.pack.tsv.gz','rt'):
            if l[0]!='#': f=l.split('\t'); x[ix[f[0]]]=float(f[2])
        x/=ln; d=X@(W1*x); c=((d[:,None]+d[None,:])/n1)[iu]; m=c.max(); tie=c>=m*(1-1e-10); d=X@(W2*x); e=((d[:,None]+d[None,:])/n2)[iu]; A=int(np.flatnonzero(tie)[0]); e2=np.where(tie,e,-1); B=int(np.flatnonzero(e2>=e2.max()*(1-1e-10))[0]); C=int(np.flatnonzero(e>=e.max()*(1-1e-10))[0]); c3=np.where(lp,-1,c); E=int(np.flatnonzero(c3>=c3.max()*(1-1e-10))[0])
        P=[(names[iu[0][k]],names[iu[1][k]]) for k in(A,B,C,E)]; calls.append((s,tr,[tuple(sp),*P],int(tie.sum())))
    S={n:''.join(seg[y[:-1]] if y[-1]=='+' else seg[y[:-1]].translate(RC)[::-1] for y in v) for n,v in pa.items()}; ref=S[next(n for n in S if 'grch38' in n)]; F1={ref[i:i+31] for i in range(len(ref)-30)}; rr=ref.translate(RC)[::-1]; F2={rr[i:i+31] for i in range(len(rr)-30)}
    for n,v in S.items():
        z=[v[i:i+31] for i in range(0,len(v)-30,20)]
        if sum(k in F2 for k in z)>sum(k in F1 for k in z): S[n]=v.translate(RC)[::-1]
    if t=='cmrg-new':   # the new people are in the graphs of the 38-person panel
        sg={}; L=[l.rstrip('\n').split('\t') for l in open(f"{G['cmrg-hprc']}/{al}/{r}/g.gfa")]; sg={f[1]:f[2].upper() for f in L if f[0]=='S'}; tn={n for _,tr,_,_ in calls for n in tr}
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
        ls={n for n,z9 in zip(names,lg) if z9}; out.append((r,s,*o,sum(n in ls for n in P[0]),sum(n in ls for n in tr),len(ls)))
    return out
if __name__=='__main__':
    t,al,part,parts=sys.argv[1:3]+list(map(int,sys.argv[3:5])); p=PANEL[t]; t0=time.time(); J=collections.defaultdict(list); PN={'impgd':'FastGA','impgw':'wfmash'}[al]; gene={}
    for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
        if x['test']==t and x['program']==PN and x['status']=='ok': J[x['region']].append((x['sample'],(x['true_1'],x['true_2']),(x['pred_1'],x['pred_2'])))
    GN={'chr16_76429_86429':'MPG','chr16_152245_166764':'HBM','chr1_161649046_161681047':'FCGR2B'}; C=collections.defaultdict(lambda:[0]*12)
    for r in GN:
        for y in job((p,t,al,r,J[r])):
            v=C[GN[r]]; v[0]+=1; v[8]=y[9]; [v.__setitem__(i+1,v[i+1]+y[2+i]) for i in range(5)]; v[6]+=y[7]>0 and y[8]==0; v[7]+=y[8]>0; v[9]+=(y[7]>0 and y[8]==0 and y[6]>y[2]); v[10]+=(y[7]>0 and y[8]==0 and y[6]==2); v[11]+=y[6]<y[2]
    for g,v in C.items(): print(t,al,g,'people',v[0],'| sequences over 2 x the median',v[8],'| good haplotypes of',2*v[0],': stored',v[1],'mask rule',v[2],'without the long sequences',v[5],'| people whose stored call holds a long one wrongly',v[6],', of these with more good haplotypes without the long ones',v[9],', with two good',v[10],'| people who have a long one',v[7],'| people with fewer good haplotypes without the long ones',v[11],f'{time.time()-t0:.0f} s')
