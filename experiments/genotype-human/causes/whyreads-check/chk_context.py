# Where the missing reads lie, with our own definition of a tandem repeat: at least half of the 12-mers of the 63 bases occur again 2 to 150 bases away on the same sequence. chk_context.py JOBS   output: context.pkl, context.txt
from chk_common import *; from concurrent.futures import ProcessPoolExecutor
def repeat(s):   # per base: 1 when the 12-mer that starts there occurs again 2 to 150 bases away
    n=len(s)-11; f=np.zeros(len(s)+1,np.int32); last={}; 
    for i in range(n):
        q=s[i:i+12]; l=last.get(q)
        if l is None: last[q]=[i]; continue
        for j in reversed(l):
            if i-j>150: break
            if i-j>=2: f[i]=1; f[j]=1; break
        l.append(i)
        if len(l)>200: del l[:100]
    return np.concatenate([[0],np.cumsum(f[:-1])])
def near(s):   # share of the 63 bases that equal the base one period away, best period of 2 to 100 (the rule of the first reader, own code)
    a=np.frombuffer(s.encode(),np.uint8); return a
def job(a):
    t,s=a; B=pickle.load(open(f'{O}/base/{t}/{s}.pkl','rb')); idx={}
    for l in open(f'{O}/scan/{s}.regions'): i,t2,c,x,y=l.split(); idx[t2,f'{c}_{x}_{y}']=i
    A=collections.defaultdict(lambda:np.zeros(8)); PR=[]
    for r,o in B.items():
        if o['status']!='ok': continue
        g='wrong, reads missing' if o['bad'] and o['missing'] else 'wrong, other cause' if o['bad'] else 'right'
        S=[x.split('\n')[1] for x in open(f'{O}/scan/true/{s}/{idx[t,r]}.fa').read().split('>')[1:]]; cum=[repeat(x) for x in S]; n=len(o['k']); share=np.zeros(n); m=np.zeros(n)
        gcc=[np.concatenate([[0],np.cumsum(np.isin(np.frombuffer(x.encode(),np.uint8),(67,71)))]) for x in S]; gc=np.zeros(n); hp=np.zeros(n,bool)
        for i,h,y in o['occ'].tolist(): share[i]+=(cum[h][y+52]-cum[h][y])/52; gc[i]+=(gcc[h][y+63]-gcc[h][y])/63; m[i]+=1
        share/=m; gc/=m; hp=np.array([re.search(r'A{10}|C{10}|G{10}|T{10}',q) is not None for q in o['sq']]); tr=share>=.5
        cx=np.where(tr,0,np.where(hp,1,np.where(gc>=.75,2,np.where(gc<=.25,3,4)))); low=o['N']<.5*o['e']*o['k']; dec=o['P']<o['k'] if o['P'] is not None else np.zeros(n,bool); E=o['e']*o['k']
        for c in range(5):
            for nm,z in(('low and deciding',low&dec),('deciding',dec),('low',low),('all',np.ones(n,bool))):
                w=z&(cx==c)
                if w.any(): A[g,nm,c]+=np.array([1,w.sum(),(E-o['N'])[w].sum(),E[w].sum(),o['N'][w].sum(),(low&w).sum(),0,0])
                if w.any() and r in('chr22_15326560_15928214','chr21_43034066_43189189'): A[g,nm,c,'POTEH' if r[3:5]=='22' else 'CBS']+=np.array([1,w.sum(),(E-o['N'])[w].sum(),E[w].sum(),o['N'][w].sum(),(low&w).sum(),0,0])
        # how many different reads: start positions of the reads that cover a low and deciding syncmer, each counted once
        z=low&dec; oc=o['occ'][z[o['occ'][:,0]]]; d=0
        for h in(0,1):
            f=np.zeros(o['len'][h]+200,np.int32); y=oc[oc[:,1]==h,2]; np.add.at(f,y+63-150+150,1); np.add.at(f,y+1+150,-1); d+=int((np.cumsum(f)>0).sum())
        PR.append((r,g,float((E-o['N'])[z].sum()),float(E[z].sum()),d*o['e']/88,int(z.sum()),int((z&tr).sum()),float((E-o['N'])[z&tr].sum())))
    return t,s,dict(A),PR
if __name__=='__main__':
    J=[(t,s) for t in P4 for s in open(O+'/scan/people.txt').read().split() if os.path.exists(f'{O}/base/{t}/{s}.pkl')]; TOT=collections.defaultdict(lambda:np.zeros(8)); PR={}
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,s,A,p in x.map(job,J):
            for k,v in A.items(): TOT[(t,)+k]+=v
            for q in p: PR[t,s,q[0]]=q[1:]
    pickle.dump((dict(TOT),PR),open(O+'/context.pkl','wb')); CX=('tandem repeat','homopolymer of 10 or more','GC of 75% or more','GC of 25% or less','no special context')
    for t in P4:
        for g in('wrong, reads missing','right'):
            for nm in('low and deciding','low','deciding','all'):
                v=[TOT.get((t,g,nm,c),np.zeros(8)) for c in range(5)]; a=sum(v)
                print(t,g,nm,'syncmers',int(a[1]),'missing',round(a[2]),*(f'| {CX[c]}: {100*x[1]/max(1,a[1]):.1f}% of the syncmers, {100*x[2]/a[2] if a[2] else 0:.1f}% of the missing, counted/expected {x[4]/max(1e-9,x[3]):.2f}, low {100*x[5]/max(1,x[1]):.1f}%' for c,x in enumerate(v)))
            for q in('POTEH','CBS'):
                v=[TOT.get((t,g,'low and deciding',c),np.zeros(8))-TOT.get((t,g,'low and deciding',c,q),np.zeros(8)) for c in range(5)]; a=sum(v); print(t,g,f'low and deciding without {q}: tandem repeats {100*v[0][2]/max(1e-9,a[2]):.1f}% of the missing')
        z=[v for (t2,s,r),v in PR.items() if t2==t and v[0]=='wrong, reads missing']; print(t,'reads per syncmer summed: expected',round(sum(v[2] for v in z)),'missing',round(sum(v[1] for v in z)),'| different reads that cover a low and deciding syncmer, expected',round(sum(v[3] for v in z)),f'| one read counts {sum(v[2] for v in z)/sum(v[3] for v in z):.2f} times')
    say('end')
