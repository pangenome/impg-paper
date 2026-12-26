# Reads seen over reads expected on the sequence that each person really has, by GC: SYNG syncmers (63 bp, exact match) against nodes of the FastGA graph (bwa-mem2 alignments, mismatches allowed). gcnode.py TEST SCORE_FILE JOBS
import sys,csv,glob,tarfile,io,collections,re,gzip,pickle,os,statistics as st
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9); N0='/moosefs/guarracino/impg-paper/genotype-human-new'; D=N0+'/dump'; t,score=sys.argv[1:3]
PT={'cmrg-new':'cmrg-hgsvc','sv-new':'sv-hprc'}.get(t,t); GD={'cmrg-hgsvc':N0+'/cmrg-new','cmrg-hprc':N0+'/cmrg-hprc','sv-hprc':N0+'/sv-new','sv-hgsvc':N0+'/../genotype-human-sv'}[PT]+'/graphs/impgd'
PK={'cmrg-hgsvc':N0+'/../genotype-human-cross/cmrg-hgsvc/out/tux09/run/impgd','cmrg-hprc':N0+'/../genotype-human-full38/tux09/run/impgd','sv-hprc':N0+'/../genotype-human-cross/sv-hprc/out/tux07/run/impgd','sv-hgsvc':N0+'/../genotype-human-sv/out/tux09/run/impgd'}[t]
rc=str.maketrans('ACGTacgt','TGCATGCA'); gc=lambda s:(s.count('G')+s.count('C')+s.count('g')+s.count('c'))/max(1,len(s))
def split(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def ov(names,n):
    c,a,b=split(n); z=[(min(b,y)-max(a,x),i) for i,(m,x,y) in enumerate(names) if m==c]; return max(z)[1] if z and max(z)[0]>0 else None
def region(a):
    r,rows=a; c=r.split('_')[0]; pf=glob.glob(f'{D}/pos/{PT}/{c}.*.tar.gz')
    if not pf or not os.path.exists(f'{GD}/{r}/g.gfa'): return r,None
    W=[]; T=tarfile.open(pf[0]); m=next(x for x in T.getmembers() if x.name.endswith(r+'.tsv'))
    for l in io.TextIOWrapper(T.extractfile(m)):
        if l[0]=='W': f=l.rstrip('\n').split('\t'); W.append(((f[1],int(f[2]),int(f[3])),[tuple(map(int,x.split(':'))) for x in f[5].split(',')]))
    seg={}; P={}; Q={}; S={}   # path sequences spelled from the graph
    for l in open(f'{GD}/{r}/g.gfa'):
        if l[0]=='S': f=l.rstrip('\n').split('\t'); seg[f[1]]=(len(f[2]),gc(f[2])); Q[f[1]]=f[2]
        elif l[0]=='P': f=l.rstrip('\n').split('\t'); P[f[1]]=collections.Counter(x[:-1] for x in f[2].split(',')); S[split(f[1])]=f[2]
    S={k:''.join(Q[x[:-1]] if x[-1]=='+' else Q[x[:-1]].translate(rc)[::-1] for x in v.split(',')) for k,v in S.items()}; assert all(len(v)==k[2]-k[1] for k,v in S.items()),r
    by=collections.defaultdict(list); G={}
    for (c0,a0,b0),v in S.items(): by[c0].append((a0,b0,v))
    for (p,a1,b1),w in W:
        for a0,b0,v in by.get(p,()):
            for n,x in w:
                if a0<=x and x+63<=b0: G.setdefault(abs(n),gc(v[x-a0:x-a0+63]))
    Pn=[split(x) for x in P]; Pl=list(P.values()); H=collections.defaultdict(lambda:[0.,0.,0,0]); names=[x[0] for x in W]; F=[collections.Counter(abs(n) for n,_ in w) for _,w in W]
    for s,tr,bad in rows:
        d=f'{D}/{t}/{c}.{s}.tar.gz'
        if os.path.exists(d):
            q=[ov(names,x) for x in tr]
            if None not in q:
                T2=F[q[0]]+F[q[1]]; N={}; X=set(); Tt=tarfile.open(d); m=next((x for x in Tt if x.name.endswith(r+'.tsv')),None)
                for l in io.TextIOWrapper(Tt.extractfile(m)):
                    if l[0]=='N': f=l.split('\t'); N[int(f[1])]=int(f[2]); X.add(int(f[1])) if f[3][0]=='1' else None
                v=[(N.get(n,0)/k,k,n) for n,k in T2.items() if n not in X and n in G]
                if v:
                    e=st.median(x[0] for x in v)
                    if e>0:
                        for x,k,n in v: h=H['SYNG',bad,min(9,int(G[n]*10))]; h[0]+=x*k; h[1]+=e*k; h[2]+=1; h[3]+=x*k==0
        pk=glob.glob(f'{PK}/{r}/{s}.pack.tsv*')
        if pk:
            q=[ov(Pn,x) for x in tr]
            if None in q: continue
            T2=Pl[q[0]]+Pl[q[1]]; o=gzip.open(pk[0],'rt') if pk[0].endswith('.gz') else open(pk[0]); cov={l.split('\t')[0]:float(l.split('\t')[2])/seg[l.split('\t')[0]][0] for l in o if l[0]!='#'}
            v=[(cov.get(n,0)/k,k,n) for n,k in T2.items() if seg[n][0]>=30]
            if v:
                e=sorted((x,seg[n][0]*k) for x,k,n in v); tot=sum(y for _,y in e); c2=0
                for x,y in e:
                    c2+=y
                    if c2>=tot/2: e=x; break
                if e>0:
                    for x,k,n in v: h=H['bwa-mem2',bad,min(9,int(seg[n][1]*10))]; y=seg[n][0]*k; h[0]+=x*y; h[1]+=e*y; h[2]+=1; h[3]+=x==0
    return r,dict(H)
if __name__=='__main__':
    J=collections.defaultdict(list)
    for r in csv.DictReader(open(score),delimiter='\t'):
        if r['method'] not in('syng.x','syng.sv','syng.r38') or r['status']!='ok' or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
        J[r['region']].append((r['sample'],(r['true_1'],r['true_2']),min(float(r['QV_1']),float(r['QV_2']))<=33))
    if len(sys.argv)>4: J={k:v for k,v in J.items() if k in sys.argv[4].split(',')}
    A=collections.defaultdict(lambda:[0.,0.,0,0]); n=0; out={}
    with ProcessPoolExecutor(int(sys.argv[3])) as x:
        for r,h in x.map(region,J.items()):
            if h is None: continue
            n+=1; out[r]=h
            for k,v in h.items():
                for i in range(4): A[k][i]+=v[i]
    pickle.dump(out,open(f'gcnode.{t}.pkl','wb')); print(t,'regions',n,'of',len(J))
    for tool in('SYNG','bwa-mem2'):
        for bad in(False,True):
            print(tool,'wrong' if bad else 'right',' '.join(f"{10*g}-{10*g+10}%:{A[tool,bad,g][0]/A[tool,bad,g][1]:.2f}({A[tool,bad,g][2]})" for g in range(1,10) if A[tool,bad,g][1]))
