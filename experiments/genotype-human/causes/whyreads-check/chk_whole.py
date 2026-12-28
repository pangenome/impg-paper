# Whole reads: does the sum of the alignment scores favour the true pair over the pair that SYNG called? Every recruited read against the two true and against the two called sequences (minimap2 2.24, best score, 0 without an alignment), all wrong sample-regions of the class.
# Also with only the reads that fit one of the two pairs over their whole length without a difference. chk_whole.py JOBS [TEST,...]   output: whole/TEST.pkl, table on the screen (JOBS 0: only the table)
from chk_common import *; import subprocess; from concurrent.futures import ProcessPoolExecutor; from chk_align import MM,reads
def score(fa,q):
    p=subprocess.Popen([MM,'-a','-x','sr','-k15','-w6','-n1','-m15','-s30','--end-bonus=10','--secondary=no','-t1',fa,q],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True); S={}
    for l in p.stdout:
        if l[0]=='@': continue
        f=l.rstrip('\n').split('\t'); g=int(f[1])
        if g&0x904: continue
        a=n=None
        for x in f[11:]:
            if x[:5]=='AS:i:': a=int(x[5:])
            elif x[:5]=='NM:i:': n=int(x[5:])
        S[int(f[0])]=(a,n==0 and f[5].isalnum() and re.fullmatch(r'\d+M',f[5]) is not None)
    assert p.wait()==0; return S
def job(a):
    t,s,L=a; idx={}; files={}; out=[]
    for l in open(f'{O}/scan/{s}.regions'): i,t2,c,x,y=l.split(); idx[t2,f'{c}_{x}_{y}']=i
    for l in open(f'{O}/scan/{s}.list'): x=l.rstrip('\n').split('\t'); files[x[0]]=x[1:]
    for r,called in L:
        i=idx[t,r]; P=fasta(seqfiles(T[t][0])[r]); q=f'{O}/tmp/w.{t}.{s}.{i}'; R,_=reads(files[i]); n=0
        with open(q+'.q.fa','w') as f:
            for v in R.values():
                for _,b in v: f.write(f'>{n}\n{b}\n'); n+=1
        C=[]
        for m in called: c,a0,b0=iv(m); z=[(min(b0,y)-max(a0,x),nm) for nm in P for cc,x,y in [iv(nm)] if cc==c]; C.append(max(z)[1] if z and max(z)[0]>0 else None)
        if None in C: os.remove(q+'.q.fa'); out.append((t,s,r)); continue   # the files of the panel lack a called sequence
        with open(q+'.c.fa','w') as f: f.writelines(f'>{k}\n{P[m]}\n' for k,m in enumerate(C))
        A=score(f'{O}/scan/true/{s}/{i}.fa',q+'.q.fa'); B=score(q+'.c.fa',q+'.q.fa'); d=x=nt=nc=0
        for k in A.keys()|B.keys(): a1,e1=A.get(k,(0,False)); b1,e2=B.get(k,(0,False)); d+=a1-b1; nt+=a1>b1; nc+=b1>a1; x+=(a1-b1) if (e1 if a1>=b1 else e2) else 0
        out.append((t,s,r,d,x,nt,nc,n)); os.remove(q+'.q.fa'); os.remove(q+'.c.fa')
    return out
if __name__=='__main__':
    ts=sys.argv[2].split(',') if len(sys.argv)>2 else P4; os.makedirs(O+'/whole',exist_ok=True); A=[]; R=collections.defaultdict(list)
    if sys.argv[1]!='0':
        for t in ts:
            J=calls(t)
            for s in open(O+'/scan/people.txt').read().split():
                L=[(r,J[r,s]['called']) for (t2,r),v in pickle.load(open(f'{O}/scan/{s}.pkl','rb')).items() if t2==t and v['bad'] and v['cls']]; L.sort(key=lambda x:-int(x[0].split('_')[2])+int(x[0].split('_')[1])); m=max(1,len(L)//6); A+=[(t,s,L[i::m]) for i in range(m) if L[i::m]]
        say('parts',len(A),'sample-regions',sum(len(a[2]) for a in A))
        with ProcessPoolExecutor(int(sys.argv[1])) as x:
            for o in x.map(job,A): [R[y[0]].append(y) for y in o]
        for t,o in R.items(): pickle.dump(o,open(f'{O}/whole/{t}.pkl','wb'))
    Q=pickle.load(open(O+'/others.pkl','rb')); tot=np.zeros(8)
    for t in ts:
        o=pickle.load(open(f'{O}/whole/{t}.pkl','rb')); no=sum(len(x)==3 for x in o); o=[x for x in o if len(x)>3]; d=np.array([x[3] for x in o]); e=np.array([x[4] for x in o]); L=np.array([(Q.get((t,'Locityper',x[1],x[2])) or (0,))[0]==2 for x in o]); v=np.array([len(o),(d>0).sum(),(e>0).sum(),L.sum(),(L&(d>0)).sum(),(~L&(d>0)).sum(),(L&(e>0)).sum(),(~L&(e>0)).sum()]); tot+=v
        print(f'{t}: {v[0]} sample-regions ({no} left out, the panel files lack a called sequence), whole reads favour the true pair in {v[1]}, reads without a difference in {v[2]} | Locityper right {v[3]}, of these whole reads favour the true pair in {v[4]} ({100*v[4]/max(1,v[3]):.1f}%), reads without a difference in {v[6]}, Locityper wrong {v[0]-v[3]}, {v[5]} ({100*v[5]/max(1,v[0]-v[3]):.1f}%) and {v[7]}')
    print('all',tot.astype(int).tolist())
