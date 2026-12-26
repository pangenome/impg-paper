# SYNG: why the wrong pair wins, every wrong sample-region of a test. Features rebuilt from the dump (dump-run.sh): syncmers and adjacent pairs, sqrt-idf weights, cosine.
# syngcls.py TEST SCORE_FILE   classes: no candidate = a sequence of the reference pair is not among the candidates; same, masked, weight0 = the features cannot tell the two pairs apart (as in maskall.py)
#   visible, then a counterfactual with the reads of that person: excess = the reference pair wins when the counts above 1.5 x the expected ones are cut to the expected ones, dropout = it wins when the counts below 0.5 x are raised, both = only with both, other = the called pair still wins
import sys,csv,glob,tarfile,io,collections,math,statistics as st,re
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9)
D='/moosefs/guarracino/impg-paper/genotype-human-new/dump'; t,score=sys.argv[1:3]; new=t.endswith('new'); PT={'cmrg-new':'cmrg-hgsvc','sv-new':'sv-hprc'}.get(t,t)
rel={'cmrg-new':{'HG01891','HG03453'},'sv-new':{'HG00731','HG00732','HG01890','HG03452'}}.get(t,set())
def split(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def walks(p):
    o={}
    with tarfile.open(p) as T:
        for m in T:
            if 'grch38' not in m.name: continue
            W=[]
            for l in io.TextIOWrapper(T.extractfile(m)):
                if l[0]!='W': continue
                f=l.rstrip('\n').split('\t'); W.append((f[1],int(f[2]),int(f[3]),[int(x) for x in f[5].split(',')]))
            o[re.sub(r'.*(chr.*)\.tsv',r'\1',m.name)]=W
    return o
def job(a):
    c,s,p,wp,rows=a; R=walks(wp); S={}
    with tarfile.open(p) as T:
        for m in T:
            r=re.sub(r'.*(chr.*)\.tsv',r'\1',m.name)
            if r not in rows: continue
            N={};E={};X=set()
            for l in io.TextIOWrapper(T.extractfile(m)):
                if l[0]=='N': f=l.split('\t'); N[int(f[1])]=int(f[2]); X.add(int(f[1])) if f[3][0]=='1' else None
                elif l[0]=='E': f=l.split('\t'); E[tuple(map(int,f[1].split(',')))]=math.floor(float(f[2])+.5)
            S[r]=(N,E,X)
    out=[]
    for r,(pr,rf,bad) in rows.items():
        if r not in S: out.append((r,s,bad,'no dump')); continue
        N,E,X=S[r]; V=[]
        for n,x,y,w in R[r]:
            f=collections.Counter(abs(k) for k in w); f.update(min((i,j),(-j,-i)) for i,j in zip(w,w[1:])); V.append((n,x,y,f))
        H=len(V); car=collections.Counter(k for v in V for k in v[3]); ok=lambda k:k not in X if isinstance(k,int) else abs(k[0]) not in X and abs(k[1]) not in X
        keep={k for k in car if ok(k)}; wt={k:math.log(H/car[k]) for k in keep if car[k]<H}
        def find(n):
            z=[(min(y,split(n)[2])-max(x,split(n)[1]),i) for i,(m,x,y,_) in enumerate(V) if m==split(n)[0]]; return max(z)[1] if z and max(z)[0]>0 else None
        q=[find(n) for n in (*pr,*rf)]
        if None in q[2:]: out.append((r,s,bad,'no candidate')); continue
        if None in q[:2]: out.append((r,s,bad,'call not found')); continue
        P=V[q[0]][3]+V[q[1]][3]; T2=V[q[2]][3]+V[q[3]][3]; d={k for k in P.keys()|T2.keys() if P[k]!=T2[k]}
        k='same' if not d else 'masked' if not d&keep else 'weight0' if not d&wt.keys() else 'visible'
        if not bad or k!='visible': out.append((r,s,bad,k)); continue
        cnt={k:(N if isinstance(k,int) else E).get(k,0) for k in wt}
        def cos(c,g): a=sum(wt[k]*c[k]*g[k] for k in g if k in wt); b=sum(wt[k]*v*v for k,v in c.items()); e=sum(wt[k]*v*v for k,v in g.items() if k in wt); return a/math.sqrt(b*e) if b*e else 0
        dn=st.median([cnt[k]/T2[k] for k in wt if isinstance(k,int) and T2[k]] or [0]); de=st.median([cnt[k]/T2[k] for k in wt if not isinstance(k,int) and T2[k]] or [0]); ex=lambda k:T2[k]*(dn if isinstance(k,int) else de)
        lo=max(dn,1); hi={k:(ex(k) if v>1.5*ex(k)+lo*.5 else v) for k,v in cnt.items()}; dr={k:(ex(k) if v<.5*ex(k) else v) for k,v in cnt.items()}; bo={k:(ex(k) if v<.5*ex(k) or v>1.5*ex(k)+lo*.5 else v) for k,v in cnt.items()}
        win=lambda c:cos(c,T2)>=cos(c,P)-1e-10; w0=win(cnt); z='true pair wins here' if w0 else 'excess' if win(hi) and not win(dr) else 'dropout' if win(dr) and not win(hi) else 'either' if win(hi) else 'both' if win(bo) else 'other'
        tot=sum(wt[k]*v*v for k,v in cnt.items()) or 1; top=sorted((wt[k]*v*v/tot for k,v in cnt.items()),reverse=True)
        us=lambda f,g,q:(sum(cnt[x] for x in wt if isinstance(x,int)==q and f[x]>g[x]),sum(T2[x]*(dn if q else de) for x in wt if isinstance(x,int)==q and f[x]>g[x]),sum(1 for x in wt if isinstance(x,int)==q and f[x]>g[x]))
        A=us(T2,P,True); B=us(P,T2,True); g0=sum(1 for x in wt if isinstance(x,int) and T2[x] and cnt[x]==0)/max(1,sum(1 for x in wt if isinstance(x,int) and T2[x]))
        out.append((r,s,bad,k,z,f'{cos(cnt,P):.6f}',f'{cos(cnt,T2):.6f}',f'{dn:.1f}',f'{sum(top[:5]):.3f}',sum(1 for k in cnt if cnt[k]!=hi[k]),sum(1 for k in cnt if cnt[k]!=dr[k]),len(cnt),A[2],A[0],round(A[1],1),B[2],B[0],round(B[1],1),f'{g0:.4f}'))
    return out
if __name__=='__main__':
    best={}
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
    F={c:sorted(glob.glob(f'{D}/{t}/{c}.*.tar.gz'))[0] for c in {k[0] for k in J} if glob.glob(f'{D}/{t}/{c}.*.tar.gz')}; A=[(c,s,f'{D}/{t}/{c}.{s}.tar.gz',F[c],v) for (c,s),v in J.items() if c in F and glob.glob(f'{D}/{t}/{c}.{s}.tar.gz')]
    print(t,'person-chromosomes',len(A),'of',len(J)); C=collections.Counter(); Z=collections.Counter(); o=open(f'syngcls.{t}.tsv','w')
    with ProcessPoolExecutor(int(sys.argv[3])) as x:
        for v in x.map(job,A):
            for y in v:
                print(*y,sep='\t',file=o); C[y[2],y[3]]+=1
                if y[2] and y[3]=='visible': Z[y[4]]+=1
    n=sum(v for k,v in C.items() if k[0]); print('wrong sample-regions',n,{k[1]:(v,f'{100*v/n:.1f}%') for k,v in C.most_common() if k[0]}); print('visible',{k:(v,f'{100*v/n:.1f}%') for k,v in Z.most_common()}); print('right',{k[1]:v for k,v in C.items() if not k[0]})
