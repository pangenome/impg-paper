# SYNG: why the wrong pair wins, every wrong sample-region of a test. Features rebuilt from the dump (dump-run.sh): syncmers and adjacent pairs, sqrt-idf weights, cosine.
# syngcls.py TEST SCORE_FILE   classes: no candidate = a sequence of the reference pair is not among the candidates; same, masked, weight0 = the features cannot tell the two pairs apart (as in maskall.py)
#   visible, then a counterfactual with the reads of that person: excess = the reference pair wins when the counts above 1.5 x the expected ones are cut to the expected ones, dropout = it wins when the counts below 0.5 x are raised, both = only with both, other = the called pair still wins
import sys,csv,glob,tarfile,io,collections,math,statistics as st,re
import numpy as np; from near import near,matrix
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
        P=V[q[0]][3]+V[q[1]][3] if None not in q[:2] else None; T2=V[q[2]][3]+V[q[3]][3]; d={k for k in P.keys()|T2.keys() if P[k]!=T2[k]} if P is not None else None
        k='call not found' if d is None else 'same' if not d else 'masked' if not d&keep else 'weight0' if not d&wt.keys() else 'visible'
        nd=[k for k in wt if isinstance(k,int) and T2[k]]; dn=st.median([N.get(k,0)/T2[k] for k in nd] or [0]); L=[(N.get(k,0)/(T2[k]*dn),wt[k]*T2[k]**2) for k in nd] if dn else []; tw=sum(w for _,w in L) or 1
        out.append((r,s,bad,k,len(L),sum(q<.5 for q,_ in L),sum(q==0 for q,_ in L),f'{sum(w for q,w in L if q<.5)/tw:.4f}',f'{sum(w for q,w in L if q>1.5)/tw:.4f}',f'{dn:.1f}'))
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
    print(t,'person-chromosomes',len(A),'of',len(J)); C=collections.Counter(); Z=collections.Counter(); o=open(f'low.SYNG.{t}.tsv','w')
    with ProcessPoolExecutor(int(sys.argv[3])) as x:
        for v in x.map(job,A):
            for y in v:
                print(*y,sep='\t',file=o); C[y[2],y[3]]+=1
                
    o.close(); print('SYNG',t,dict(C))
