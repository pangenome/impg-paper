# USP14 with the mask of impg: share of the weighted squared reads (kept nodes with a weight) on the eight strongest nodes that only the called pair has
import csv,collections,gzip,math,statistics as st,subprocess,os,glob
csv.field_size_limit(10**9); O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; M='/moosefs/guarracino/impg-paper'; r='chr18_68526_280967'; I='/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec/target/release/impg'
def iv(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def find(names,n):
    if n in names: return n
    c,a,b=iv(n); z=[]
    for m in names:
        try: d,x,y=iv(m)
        except ValueError: continue
        if d==c and min(b,y)>max(a,x): z.append((min(b,y)-max(a,x),m))
    return max(z)[1] if z else None
for t,pg,g,run in(('sv-hprc','FastGA',M+'/genotype-human-new/sv-new/graphs/impgd/',M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgd/'),('sv-hgsvc','wfmash',M+'/genotype-human-sv/graphs/impgw/',M+'/genotype-human-sv/out/tux08/run/impgw/'),('sv-hgsvc','FastGA',M+'/genotype-human-sv/graphs/impgd/',M+'/genotype-human-sv/out/tux09/run/impgd/')):
    ln={}; cp={}
    for l in open(g+r+'/g.gfa'):
        f=l.rstrip('\n').split('\t')
        if f[0]=='S': ln[f[1]]=len(f[2])
        elif f[0]=='P': cp[f[1]]=collections.Counter(x[:-1] for x in f[2].split(','))
    pk=sorted(glob.glob(f'{run}{r}/*.pack.tsv.gz'))[-1]; open(O+'u.pack','wb').write(gzip.open(pk).read())
    x=subprocess.run([I,'genotype','cos','--graph',g+r+'/g.gfa','-p',O+'u.pack','--ploidy','2','--top-n','1','--graph-contribution-model','length-normalized','-t','2','--emit-report',O+'u.rep','-O',O+'u.out'],capture_output=True,text=True,env={**os.environ,'LD_LIBRARY_PATH':M+'/genotype-human-holdout/lib'}); assert x.returncode==0,x.stderr[-400:]
    kept=set(); sec=''
    for l in open(O+'u.rep'):
        if l.startswith('#section'): sec=l.rstrip('\n').split('\t')[1]; continue
        if sec=='sample_locus_features' and not l.startswith('feature_id'): kept.add(l.split('\t')[1])
        if sec=='candidates': break
    H=len(cp); car=collections.Counter(n for c in cp.values() for n in c); wt={n:math.log(H/car[n]) for n in kept if car[n]<H}; print('==',t,pg,'nodes',len(ln),'kept',len(kept),'with weight',len(wt),[l for l in x.stderr.split('\n') if 'node mask' in l][0].split('genotype] ')[-1][:160])
    P=[x for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t') if x['test']==t and x['program']==pg and x['region']==r and x['status']=='ok']; W=[x for x in P if min(float(x['QV_1']),float(x['QV_2']))<=33]; push=collections.Counter(); dep=collections.defaultdict(list); own=[]; allc=0
    for x in W:
        q=[find(cp,x[k]) for k in('pred_1','pred_2','true_1','true_2')]; a=cp[q[0]]+cp[q[1]]; b=cp[q[2]]+cp[q[3]]; cov={}
        for l in gzip.open(f'{run}{r}/{x["sample"]}.pack.tsv.gz','rt'):
            if l[0]!='#': f=l.rstrip('\n').split('\t'); cov[f[0]]=float(f[2])/ln[f[0]]
        one=st.median(cov.get(n,0)/b[n] for n in kept if b[n] and ln[n]>=30); s={n:wt[n]*cov.get(n,0)**2 for n in wt}; tot=sum(s.values()); c=[n for n in s if a[n]>b[n]]; allc+=sum(s[n] for n in c)/tot; own.append(sum(sorted((s[n] for n in c),reverse=True)[:8])/tot)
        for n in c: push[n]+=s[n]/tot; dep[n].append(cov.get(n,0)/one)
    top=push.most_common(8); print('  people',len(P),'wrong',len(W),'signal on called-side nodes',round(allc/len(W),3),'| the same eight nodes for all: share',round(sum(v for _,v in top)/len(W),3),'depth times one copy (median of the people)',[round(st.median(dep[n]),1) for n,_ in top],'lengths',[ln[n] for n,_ in top],'people with the node on the called side',[len(dep[n]) for n,_ in top],'| own eight of each person',round(st.mean(own),3))
[os.remove(O+f) for f in('u.pack','u.rep','u.out')]
# USP14 rows per program
C=collections.Counter()
for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
    if x['region']==r and x['program']!='SYNGold': C[x['test'],x['program'],'people']+=1; C[x['test'],x['program'],'wrong']+=x['status']!='ok' or min(float(x['QV_1']),float(x['QV_2']))<=33
print({k[:2]:(C[k[0],k[1],'wrong'],C[k[0],k[1],'people']) for k in C if k[2]=='people'})
