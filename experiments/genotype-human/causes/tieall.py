# Does a limit on the reads per feature repair the wrong calls? All pairs scored again with the cosine of impg (sqrt-idf), reads as they are and cut at c x the expected depth (the expected depth comes from the features on every candidate, never from the true pair).
# capall.py syng TEST SCORE JOBS | capall.py graph PANEL ALIGNER JOBS (nodes only, the read pairs of nodes are not stored)
import sys,csv,glob,tarfile,io,collections,math,pickle,gzip,os,re
import numpy as np
from concurrent.futures import ProcessPoolExecutor
os.environ['OMP_NUM_THREADS']='1'; csv.field_size_limit(10**9); D='/moosefs/guarracino/impg-paper/genotype-human-new/dump'; CAPS=(1.5,); G0=len(sys.argv)>1 and sys.argv[1]=='graph'
def split(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def ov(names,n):
    c,a,b=split(n); z=[(min(b,y)-max(a,x),i) for i,(m,x,y) in enumerate(names) if m==c]; return max(z)[1] if z and max(z)[0]>0 else None
class Reg:
    def __init__(s,F,ok):   # F: feature counts of every candidate
        car=collections.Counter(k for c in F for k in c); H=len(F); s.keys=[k for k in car if ok(k)]; s.w=np.array([math.log(H/car[k]) for k in s.keys]); ix={k:i for i,k in enumerate(s.keys)}
        s.M=np.zeros((H,len(ix)))
        for i,c in enumerate(F):
            for k,v in c.items():
                if k in ix: s.M[i,ix[k]]=v
        s.g=(s.M*s.w)@s.M.T; dg=np.diag(s.g); s.n=np.sqrt(np.maximum(dg[:,None]+dg[None,:]+2*s.g,1e-300)); s.mx=s.M.max(0); s.isn=np.array([not isinstance(k,tuple) for k in s.keys],bool); s.core=np.array([car[k]==H for k in s.keys])&(s.mx==1)&(s.M.min(0)==1)
    def top(s,x,q):   # is the pair q in the first group? and the first pair
        d=s.M@(s.w*x); c=(d[:,None]+d[None,:])/s.n; m=c.max(); 
        return [c[a]>=m*(1-1e-10) for a in q],np.unravel_index(c.argmax(),c.shape)
    def test(s,x,pr,tr):
        o={}; r=[(pr[0],pr[1]),(tr[0],tr[1])]
        dep=[]
        for sel in(s.isn,~s.isn):
            y=x[sel&s.core]/2; y=y if len(y)>=20 else x[sel&(x>0)]/2; dep.append(np.median(y) if len(y) else 0)
        e=np.where(s.isn,dep[0],dep[1])*2*s.mx
        o['as is']=s.top(x,r)[0]
        for c in CAPS: o[c]=s.top(np.minimum(x,c*e if G0 else np.maximum(c*e,1)),r)[0]
        t=s.w*x*x; o['top5']=float(np.sort(t)[-5:].sum()/max(t.sum(),1e-300)); return o
def jsyng(a):
    t,c,ps,wp=a; out=[]; W={}
    with tarfile.open(wp) as T:
        for m in T:
            if 'grch38' in m.name: W[re.sub(r'.*(chr.*)\.tsv',r'\1',m.name)]=[(f[1],int(f[2]),int(f[3]),[int(x) for x in f[5].split(',')]) for f in (l.rstrip('\n').split('\t') for l in io.TextIOWrapper(T.extractfile(m)) if l[0]=='W')]
    R={}
    for s,p,rows in ps:
        with tarfile.open(p) as T:
            for m in T:
                r=re.sub(r'.*(chr.*)\.tsv',r'\1',m.name)
                if r not in rows: continue
                N={};E={};X=set()
                for l in io.TextIOWrapper(T.extractfile(m)):
                    f=l.split('\t')
                    if l[0]=='N': N[int(f[1])]=int(f[2]); X.add(int(f[1])) if f[3][0]=='1' else None
                    elif l[0]=='E': E[tuple(map(int,f[1].split(',')))]=math.floor(float(f[2])+.5)
                if r not in R:
                    F=[]
                    for _,_,_,w in W[r]: f=collections.Counter(abs(k) for k in w); f.update(min((i,j),(-j,-i)) for i,j in zip(w,w[1:])); F.append(f)
                    R[r]=(Reg(F,lambda k:k not in X if isinstance(k,int) else abs(k[0]) not in X and abs(k[1]) not in X),[x[:3] for x in W[r]])
                G,names=R[r]; q=[ov(names,n) for n in(*rows[r][0],*rows[r][1])]
                if None in q or not len(G.keys): continue
                x=np.array([(N if isinstance(k,int) else E).get(k,0) for k in G.keys],float); out.append((t,r,s,rows[r][2],G.test(x,q[:2],q[2:])))
    return out
def jgraph(a):
    p,al,r,rows=a; V,keep,wt=pickle.load(open(f'{W0}/{p}.{al}/{r}.pkl','rb')); names=[]; F=[]
    for k,c in V.items():
        try: names.append(split(k)); F.append({x:v for x,v in c.items() if isinstance(x,str)})
        except ValueError: pass
    G=Reg(F,lambda k:k in keep); A=Reg(F,lambda k:True); out=[]; ln={l.split('\t')[1]:len(l.split('\t')[2].strip()) for l in open(f'{GP[p]}/{al}/{r}/g.gfa') if l[0]=='S'}
    for t,s,pr,tr,bad in rows:
        d={'cmrg-new':N+'cmrg-new/out/all','sv-new':N+'sv-new/out/all','cmrg-1X':N+'cmrg-1X/out/all','cmrg-2X':N+'cmrg-2X/out/all','cmrg-5X':N+'cmrg-5X/out/all'}.get(t); pk=glob.glob((f'{d}/run/{al}' if d else P0[p,al])+f'/{r}/{s}.pack.tsv*'); q=[ov(names,n) for n in(*pr,*tr)]
        if not pk or None in q or not len(G.keys): continue
        cov={l.split('\t')[0]:float(l.split('\t')[2])/ln[l.split('\t')[0]] for l in (gzip.open(pk[0],'rt') if pk[0].endswith('.gz') else open(pk[0])) if l[0]!='#'}
        x=np.array([cov.get(k,0) for k in G.keys]); o=G.test(x,q[:2],q[2:]); y=np.array([cov.get(k,0) for k in A.keys]); d=G.M@(G.w*x); c=(d[:,None]+d[None,:])/G.n; tie=c>=c.max()*(1-1e-10); d=A.M@(A.w*y); e=np.where(tie,(d[:,None]+d[None,:])/A.n,-1); m=e.max(); g=lambda a,b:bool(e[a,b]>=m*(1-1e-10)); o['tie pairs']=int((tie.sum()+np.trace(tie))/2); o['tie']=[g(*q[:2]),g(*q[2:])]; out.append((t,r,s,bad,o))
    return out
def report(rows,name):
    by=collections.defaultdict(list)
    for x in rows: by[x[0]].append(x)
    for t,v in by.items():
        B=[x for x in v if x[3]]; R=[x for x in v if not x[3]]; same=sum(x[4]['as is'][0] for x in v)
        print(name,t,'pairs scored',len(v),'called pair first again',f'{same} ({100*same/len(v):.1f}%)','wrong',len(B),'right',len(R),'| top 5 features hold over half of the signal: wrong',f"{100*sum(x[4]['top5']>.5 for x in B)/max(1,len(B)):.1f}%",'right',f"{100*sum(x[4]['top5']>.5 for x in R)/max(1,len(R)):.1f}%")
        for c in('as is',*(['tie'] if 'tie' in v[0][4] else []),*CAPS):
            g=sum(x[4][c][1] for x in B); l=sum(not(x[4][c][0] or x[4][c][1]) for x in R); print(f'   reads {"as they are" if c=="as is" else "as they are, ties ordered by all the nodes" if c=="tie" else f"cut at {c} x"}: wrong calls where the reference pair is first {g} ({100*g/max(1,len(B)):.1f}%), right calls where neither the called nor the reference pair is first {l} ({100*l/max(1,len(R)):.1f}%)')
if __name__=='__main__':
    if sys.argv[1]=='syng':
        t,score,nj=sys.argv[2],sys.argv[3],int(sys.argv[4]); new=t.endswith('new'); rel={'cmrg-new':{'HG01891','HG03453'},'sv-new':{'HG00731','HG00732','HG01890','HG03452'}}.get(t,set()); best={}
        if new:
            for r in csv.DictReader(open(f'{t}.best.tsv'),delimiter='\t'):
                if r['status']=='ok': best.setdefault((r['sample'],r['region']),[]).append((r['best'],float(r['QV_best'])))
        J=collections.defaultdict(dict)
        for r in csv.DictReader(open(score),delimiter='\t'):
            if r['method'] not in('syng.x','syng.sv','syng.r38') or r['status']!='ok' or r['sample'] in rel or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
            q=[float(r['QV_1']),float(r['QV_2'])]; rf=(r['true_1'],r['true_2']); bad=min(q)<=33
            if new:
                b=best.get((r['sample'],r['region']))
                if not b or len(b)!=2: continue
                rf=tuple(x[0] for x in b); bad=sum(x[1]>33 for x in b)>sum(x>33 for x in q)
            J[r['region'].split('_')[0],r['sample']][r['region']]=((r['pred_1'],r['pred_2']),rf,bad)
        A=collections.defaultdict(list)
        for (c,s),v in sorted(J.items()):
            p=f'{D}/{t}/{c}.{s}.tar.gz'
            if os.path.exists(p): A[c].append((s,p,v))
        A=[(t,c,v[i:i+8],sorted(glob.glob(f'{D}/{t}/{c}.*.tar.gz'))[0]) for c,v in A.items() for i in range(0,len(v),8)]; job=jsyng; name='SYNG'
    else:
        p,al,nj=sys.argv[2],sys.argv[3],int(sys.argv[4]); src=open('maskall.py').read(); sys.argv=['x','none']; g={}; exec(src.split("if __name__=='__main__':")[0],g); W0,P0,GP,N=g['W'],g['P'],g['G'],g['M']+'/genotype-human-new/'
        body=src[src.index("        exec(open('where.py')"):src.index("        C=collections.defaultdict(collections.Counter); out=")]; exec('\n'.join(l[8:] for l in body.split('\n'))); A=[(*k,v) for k,v in J.items() if k[0]==p and k[1]==al]; job=jgraph; name={'impgd':'FastGA','impgw':'wfmash'}[al]; t=f'{p}.{al}'
    rows=[]
    with ProcessPoolExecutor(nj) as x:
        for v in x.map(job,A): rows+=v
    pickle.dump(rows,open(f'tieall.{t}.pkl','wb')); report(rows,name)
