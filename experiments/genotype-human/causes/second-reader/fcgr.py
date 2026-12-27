# very long sequences (over twice the median): share of the weighted signal (sqrt-idf weight x squared depth, kept nodes) on nodes that no sequence of usual length has, for the people who get one wrongly; and the score of the called and of the true pair
import csv,collections,gzip,glob,os,subprocess,statistics as st
import numpy as np
csv.field_size_limit(10**9); O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; I='/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec/target/release/impg'; M='/moosefs/guarracino/impg-paper'
src=open(O+'ruletest.py').read(); exec(src[src.index("G={'cmrg-hprc'"):src.index("RC=str.maketrans")])
def iv(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
for gene,r in(('MPG','chr16_76429_86429'),('HBM','chr16_152245_166764'),('FCGR2B','chr1_161649046_161681047')):
    for al,PN in(('impgd','FastGA'),('impgw','wfmash')):
        g=f"{G['cmrg-hgsvc']}/{al}/{r}/g.gfa"; ln={}; pa={}
        for l in open(g):
            f=l.rstrip('\n').split('\t')
            if f[0]=='S': ln[f[1]]=len(f[2])
            elif f[0]=='P': pa[f[1]]=[x[:-1] for x in f[2].split(',')]
        names=sorted(pa); keys=list(ln); ix={k:i for i,k in enumerate(keys)}; X=np.zeros((len(names),len(keys)))
        for i,n in enumerate(names):
            for y in pa[n]: X[i,ix[y]]+=1
        d0=RUN['cmrg-hgsvc',al]+'/'+r; pk=sorted(glob.glob(d0+'/*.pack.tsv.gz'))[-1]; open(O+'w.pack','wb').write(gzip.open(pk).read()); q=subprocess.run([I,'genotype','cos','--graph',g,'-p',O+'w.pack','--ploidy','2','--top-n','1','--graph-contribution-model','length-normalized','-t','1','--emit-report',O+'w.rep','-O',O+'w.out'],capture_output=True,text=True,env={**os.environ,'LD_LIBRARY_PATH':M+'/genotype-human-holdout/lib'}); assert q.returncode==0
        kept=set(); sec=''
        for l in open(O+'w.rep'):
            if l.startswith('#section'): sec=l.rstrip('\n').split('\t')[1]; continue
            if sec=='sample_locus_features' and not l.startswith('feature_id'): kept.add(l.split('\t')[1])
            if sec=='candidates': break
        [os.remove(O+e) for e in('w.pack','w.rep','w.out')]
        H=len(names); car=(X>0).sum(0); w=np.log(H/np.maximum(car,1))*(car>0); km=np.array([k in kept for k in keys],float); L=np.array([ln[k] for k in keys],float); size=X@L; med=float(np.median(size)); big=size>2*med; only=(X[~big]>0).sum(0)==0; o=[]; C=collections.Counter()
        for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
            if x['test']!='cmrg-hgsvc' or x['program']!=PN or x['region']!=r or x['status']!='ok': continue
            pr=[x['pred_1'],x['pred_2']]; tr=[x['true_1'],x['true_2']]; C['people']+=1
            if not all(n in names for n in pr+tr): C['name not in the graph']+=1; continue
            p=[names.index(n) for n in pr]; t=[names.index(n) for n in tr]; qv=[float(x['QV_1']),float(x['QV_2'])]
            if not any(big[i] and z<=33 for i,z in zip(p,qv)): continue
            v=np.zeros(len(keys))
            for l in gzip.open(f'{d0}/{x["sample"]}.pack.tsv.gz','rt'):
                if l[0]!='#': f=l.split('\t'); v[ix[f[0]]]=float(f[2])
            v/=L; s=w*km*v*v; tot=max(s.sum(),1e-300); cos=lambda a,W:float((W*v)@(X[a[0]]+X[a[1]])/np.sqrt(max(((X[a[0]]+X[a[1]])**2*W).sum(),1e-300))/np.sqrt(max((W*v*v).sum(),1e-300))); a=X[p[0]]+X[p[1]]; b=X[t[0]]+X[t[1]]
            one=float(np.median((v/np.maximum(b,1))[(b>0)&(km>0)&(L>=30)])); m=(a>b)&(km>0)&(w>0); u=(b>a)&(km>0)&(w>0)
            o.append((float(s[only].sum()/tot),cos(p,w*km),cos(t,w*km),cos(p,km),cos(t,km),float(s[m].sum()/tot),float(s[u].sum()/tot),float((v*L)[m].sum()/max(one*((a-b)*L)[m].sum(),1e-300)),float((v*L)[u].sum()/max(one*((b-a)*L)[u].sum(),1e-300)),int(L[m].sum()),int(L[u].sum())))
        print(gene,PN,dict(C),'sequences',H,'over twice the median',[(names[i].rsplit(':',1)[0],int(size[i])) for i in np.flatnonzero(big)],'median',int(med),'| people who get one wrongly',len(o),'| medians: signal on nodes of the very long ones only, cosine called / true with weights, called / true without weights, signal on the nodes with more copies in the called pair, in the true pair, reads seen of the expected there (called side, true side), bp (called side, true side)',[round(st.median(c),3) for c in zip(*o)] if o else None)
