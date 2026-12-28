# Known answer for whyreads_whole.py: reads of 150 bases drawn over the low syncmers of the regions of a person (origin = region) and from the places of the rest of the person's assembly that resemble them (origin = another place), with the error rate that we measured over the low syncmers (substitutions, 10 in 1,000 bases at the start of the read to 45 at its end).
# How many does the rule (10 points or more better in the whole assembly than in the region) put at the right origin? whyreads_wholeknown.py TEST PERSON THREADS   output on the screen, by the number of differences between the two places over the 150 bases
from whyreads_whole import *
t,s,th=sys.argv[1],sys.argv[2],int(sys.argv[3]); st=SET[t]; rng=np.random.default_rng(11); A=np.frombuffer(b'ACGT',np.uint8); NB=60; J=sets(t); wrong={k[0] for k,v in J.items() if v[4].startswith('missing')}; tmp=tempfile.mkdtemp(dir=W+'/tmp'); Rg={}; Wn=[]
def err(q): u=np.frombuffer(q.encode(),np.uint8).copy(); e=rng.random(len(u))<np.linspace(.010,.045,len(u)); u[e]=A[(np.searchsorted(A,u[e])+rng.integers(1,4,e.sum()))%4]; return bytes(u).decode(),int(e.sum())
for r,v,st_,d in load(t,s,[(r,v) for (r,q),v in J.items() if q==s and r in wrong]):
    if d is None: continue
    J_=''.join(d['S']); n=np.cumsum([0]+[len(x) for x in d['S']]); w=np.unique(d['win'][d['low'][d['wid']]]); Rg[r]=(d['S'],J_+'N'+rcs(J_))
    for a in rng.permutation(w)[:NB].tolist():
        h=np.searchsorted(n,a,'right')-1; b=min(max(a-int(rng.integers(0,88)),n[h]),n[h+1]-150); q=J_[b:b+150]
        if len(q)==150 and 'N' not in q: Wn.append((r,q))
open(tmp+'/w.fa','w').write(''.join(f'>{i}\n{q}\n' for i,(r,q) in enumerate(Wn))); F=asm(s,st); log(t,s,'regions',len(Rg),'windows over low syncmers',len(Wn)); G={}; c=None
for f in F:
    for l in gzip.open(f,'rt'):
        if l[0]=='>': c=l[1:].split()[0]; G[c]=[]
        else: G[c].append(l.strip())
G={k:''.join(x).upper() for k,x in G.items()}; log('assembly',len(G),'sequences',sum(map(len,G.values())),'bases')
cat=subprocess.Popen(['cat',*F],stdout=subprocess.PIPE); p=subprocess.Popen([MM,'-cx','sr','-t',str(th),'-N','50','-p','0.3','-f','20000,40000','-I','20G','-',tmp+'/w.fa'],stdin=cat.stdout,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True); cat.stdout.close(); O=collections.defaultdict(list); seen=set()
for l in p.stdout:   # places that resemble a window and are not in the region
    f=l.split('\t'); i=int(f[0]); r=Wn[i][0]; a=int(f[7])-(int(f[2]) if f[4]=='+' else 150-int(f[3])); q=G[f[5]][max(a,0):a+150]
    if len(q)<150 or 'N' in q or q in Rg[r][1] or (r,f[5],a) in seen: continue
    seen.add((r,f[5],a)); O[r].append((q,Wn[i][1]))
assert p.wait()==0 and cat.wait()==0; log('regions with places elsewhere that resemble them',len(O),'places',sum(map(len,O.values())))
def ham(q,x):   # differences to the region: fewest over the window and its reverse complement, by an alignment without gaps, more than 30 = far
    u=np.frombuffer(q.encode(),np.uint8); return min(int((u!=np.frombuffer(y.encode(),np.uint8)).sum()) for y in(x,rcs(x)))
S=[]; [S.append((r,'region',*err(q if rng.random()<.5 else rcs(q)),0)) for r,q in Wn]
for r,v in O.items():
    for i in rng.permutation(len(v))[:NB]: q,x=v[i]; S.append((r,'another place',*err(q if rng.random()<.5 else rcs(q)),ham(q,x)))
by=collections.defaultdict(list); [by[x[0]].append(i) for i,x in enumerate(S)]; open(tmp+'/all.fa','w').write(''.join(f'>{i}\n{x[2]}\n' for i,x in enumerate(S))); R={}
for r,ix in by.items(): open(tmp+'/q.fa','w').write(''.join(f'>{i}\n{S[i][2]}\n' for i in ix)); open(tmp+'/r.fa','w').write(''.join(f'>{i}\n{y}\n' for i,y in enumerate(Rg[r][0]))); R.update(score([tmp+'/r.fa'],tmp+'/q.fa',1))
E=score(F,tmp+'/all.fa',th); shutil.rmtree(tmp); T=collections.defaultdict(lambda:np.zeros(4,int))
for i,x in enumerate(S):
    d=E.get(i,(0,))[0]-R.get(i,(0,))[0]; k='all' if x[1]=='region' else '1 to 2' if x[4]<=2 else '3 to 5' if x[4]<=5 else '6 to 15' if x[4]<=15 else 'over 15'; T[x[1],k]+=[1,d>=10,i not in E and i not in R,x[3]]
print('test\tperson\torigin\tdifferences_between_the_two_places\treads\tcalled_another_place\tshare\tnot_aligned\terrors_per_read')
for (o,k),v in sorted(T.items()): print(t,s,o,k,v[0],v[1],f'{v[1]/v[0]:.3f}',v[2],f'{v[3]/v[0]:.2f}',sep='\t')
log('end')
