# Reads whose DNA fragment ends inside the read: the sequencer goes on into the adapter of the library, so the read lacks the rest of the 63 bases. Adapter = 12 bases in a row of an Illumina adapter anywhere in the read, or 70% of at least 15 bases from the start of an adapter inside the end that does not align to the region
# (decoy = the same adapters written backwards, it gives the matches by chance). Every recruited read with differences over a low syncmer (order of km['low'] of whyreads_place.py) and, as control, all the other recruited reads of the region.
# Also what the clipped ends without adapter are: side of the read (the reads are in the direction of sequencing), one base repeated (a sequencer without signal writes G), pieces of the same region (share of their 12-mers that the two true sequences have, against the same ends read backwards).
# Reads that fit better at another place (whyreads_whole.py) are left out of the table. whyreads_ends.py TEST JOBS [PERSON,...]   output: ends/TEST/PERSON.pkl (region -> read has the adapter), ends.TEST.pkl and the tables on the screen
from whyreads_common import *; from whyreads_lost import fasta; from whyreads_sum import SET,grp; from concurrent.futures import ProcessPoolExecutor; import subprocess
AD=('AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC','AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT','ATCTCGTATGCCGTCTTCTGCTTG','CTGTCTCTTATACACATCTCCGAGCCCACGAGAC','CTGTCTCTTATACACATCTGACGCTGCCGACGA')   # TruSeq of both reads, end on the side of the flow cell, Nextera of both reads
def tab(v): o=np.zeros(4**12+1,bool); o[np.concatenate(v)]=True; o[-1]=False; return o   # table of 12-mers, the last field = a base that is not ACGT
A12=tab([codes(y,12) for y in AD]); D12=tab([codes(y[::-1],12) for y in AD])&~A12; BY=lambda y:np.frombuffer(y.encode(),np.uint8); ST=[BY(AD[i][:33]) for i in(0,1,3,4)]; SD=[x[::-1] for x in ST]
def exact(rd,K):   # per read: 12 bases in a row of the set
    o=np.zeros(len(rd),bool)
    for a in range(0,len(rd),200000):
        x=rd[a:a+200000]; c=codes('N'.join(x),12); w=np.repeat(np.arange(len(x)),[len(y)+1 for y in x])[:len(c)]; o[a+w[K[c]]]=True
    return o
def near(q,e,S):   # 70% of 15 bases or more from the start of an adapter, from 10 bases before the clipped end on
    z=BY(q)[-(e+10):]; L=len(z)
    if L<15: return False
    w=np.lib.stride_tricks.sliding_window_view(np.concatenate([z,np.zeros(32,np.uint8)]),33)[:L-14]; n=np.minimum(33,L-np.arange(L-14)); return any(((w==a).sum(1)>=.7*n-1e-9).any() for a in S)
KD={13:'bad bases',14:'good bases',5:'substitutions only (control)'}; NC=18
def insert(t,s,r):   # median length of the DNA fragments of the region, from the pairs in the BAM the reads were recruited from
    c,a,b=r.rsplit('_',2); x=subprocess.run(['samtools','view','-f','0x42','-F','0x900',f'{BAM[t]}/{s}/realigned.bam',f'{c}:{int(a)+1}-{b}'],capture_output=True,text=True); assert x.returncode==0,x.stderr[-200:]; return float(np.median([abs(int(l.split('\t',9)[8])) for l in x.stdout.splitlines()]))
def person(a):
    t,s=a; WH=pickle.load(open(f'{W}/whole/{s}.{SET[t]}.pkl','rb')); J=sets(t); A=collections.defaultdict(lambda:np.zeros(NC)); B=collections.defaultdict(lambda:np.zeros(10)); rng=np.random.default_rng(1); FL={}; Fr=collections.defaultdict(list); ins=None; base=lambda h:h[:-2] if h[-2:] in('/1','/2') else h
    for r,v in pickle.load(open(f'{W}/place/{t}/{s}.pkl','rb')).items():
        if v[0]!='ok': continue
        km=v[10]; ix=km['low'][2][0]; d,_,cl=WH[t,r]; T=v[4]; dec=(v[6]<T[I['k']])&(v[6].min()>=0); g=grp(v[2],v[1]); pq=km['pairs']; n=len(d); assert n==len(ix); kn=np.zeros((n,16)); np.add.at(kn,(pq[0],pq[2]),1); kn=kn.argmax(1); de=np.bincount(pq[0],weights=dec[pq[1]],minlength=n)>0; rd=[]; nm=[]; seen=set()
        for u in recruited(t,s,r):
            for x in fasta(u):
                if x not in seen: seen.add(x); nm.append(x[0]); rd.append(x[1])
        ad=exact(rd,A12); dy=exact(rd,D12); fl=ad[ix].copy(); fd=dy[ix].copy(); e_=np.maximum(cl[:,1],0) if n else np.zeros(0,int)
        for i in np.flatnonzero((e_>=15)).tolist():
            if not fl[i]: fl[i]=near(rd[ix[i]],int(e_[i]),ST)
            if not fd[i]: fd[i]=near(rd[ix[i]],int(e_[i]),SD)
        FL[r]=fl; ins=ins or insert(t,s,r)
        for i in np.flatnonzero((d<10)&ad[ix]&(cl[:,0]>=0)).tolist() if n else ():   # length of the fragment and bases of it after the end of the alignment to the region
            p=min([x for x in(rd[ix[i]].find(y[:12]) for y in(AD[0],AD[3])) if x>=0],default=-1)
            if p>=0: Fr[g].append((p,p-len(rd[ix[i]])+int(cl[i,1]),de[i]))
        w=np.zeros(len(rd),bool); w[ix[d<10]]=True; l=np.zeros(len(rd),bool); l[ix[(d<10)&de]]=True; z=np.zeros(len(rd),bool); z[ix]=True
        mt=np.zeros(len(rd),int)-1; i=0
        while i<len(rd):
            m=2 if i+1<len(rd) and base(nm[i])==base(nm[i+1]) and nm[i]!=nm[i+1] else 1
            if m==2: mt[i]=i+1; mt[i+1]=i
            i+=m
        hm=(ad&w)&(mt>=0); B[g]+=[ad[w].sum(),ad[l].sum(),ad[~z].sum(),w.sum(),l.sum(),(~z).sum(),dy[w].sum(),dy[~z].sum(),hm.sum(),ad[mt[hm]].sum()]   # reads with the adapter over low, low and deciding syncmers, elsewhere, these reads, decoy, reads with a mate, their mate has it too
        K12=tab([codes(x,12) for x in seqs(PANEL.get(t,t),r,J[r,s][1])]); ln=[int(e_[i]) for i in np.flatnonzero((d<10)&np.isin(kn,(13,14))&(e_>=10))]; q_=[(i,kn[i]) for i in np.flatnonzero((d<10)&np.isin(kn,(13,14))&(cl[:,0]>=0)).tolist()]+([(i,5) for i in np.flatnonzero((d<10)&(kn==5)&(cl[:,0]==0)&(cl[:,1]==0)).tolist()] if ln else [])
        for i,k in q_:
            b,e=(0,int(rng.choice(ln))) if k==5 else map(int,cl[i]); side=2 if b>=10 and e>=10 else 1 if e>=10 else 0 if b>=10 else 3; o=np.zeros(NC); o[0]=1; o[1+side]=1
            if side==1 and e>=15:
                q=rd[ix[i]][-e:]; u=BY(q); c=[(u==y).mean()>=.8 for y in(65,67,71,84)]; h=lambda y:K12[codes(y,12)].mean(); x=near(rd[ix[i]],e,ST) if k==5 and not fl[i] else fl[i]; y=near(rd[ix[i]],e,SD) if k==5 and not fd[i] else fd[i]; o[5:]=[1,e,ad[ix[i]],x,y,*c,*((h(q),h(q[::-1])) if not x else (0,0)),not x,0]
            A[g,'all low',k]+=o
            if de[i]: A[g,'low and deciding',k]+=o
    pickle.dump(FL,open(f'{W}/ends/{t}/{s}.pkl','wb')); return s,dict(A),dict(B),dict(Fr),ins
if __name__=='__main__':
    t=sys.argv[1]; P=sorted(sys.argv[3].split(',') if len(sys.argv)>3 else (os.path.basename(p)[:-4] for p in glob.glob(f'{W}/place/{t}/*.pkl'))); os.makedirs(f'{W}/ends/{t}',exist_ok=True); R=collections.defaultdict(lambda:np.zeros(NC)); Q=collections.defaultdict(lambda:np.zeros(10)); Fr=collections.defaultdict(list); IN=[]; log('ends',t,'people',len(P))
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for s,a,b,f,i_ in x.map(person,[(t,s) for s in P]): IN.append(i_); [Fr[k].extend(v) for k,v in f.items()]; [R.__setitem__(k,R[k]+v) for k,v in a.items()]; [Q.__setitem__(k,Q[k]+v) for k,v in b.items()]; log(s)
    pickle.dump((dict(R),dict(Q)),open(f'{W}/ends.{t}.pkl','wb')); print('test\tsample_regions\tsyncmers\tend_of_the_read\treads\tat_the_start\tat_the_end\tat_both\tno_clip_by_minimap2\tends_of_15_bases_or_more\tmean_length\tadapter_exact\tadapter\tdecoy\t80%_A\t80%_C\t80%_G\t80%_T\tends_without_adapter:_12mers_of_the_region\tthe_same_backwards')
    for (g,nm,k),v in sorted(R.items(),key=str): m=max(v[5],1); print(t,g,nm,KD[k],int(v[0]),*(f'{100*y/v[0]:.1f}' for y in v[1:5]),int(v[5]),f'{v[6]/m:.0f}',*(f'{100*y/m:.1f}' for y in v[7:14]),*(f'{100*y/max(v[16],1):.1f}' for y in v[14:16]),sep='\t')
    for g,v in sorted(Q.items()): print(f'{t} | {g} | reads with 12 bases of the adapter: {v[0]:.0f} of {v[3]:.0f} reads with differences over a low syncmer ({100*v[0]/v[3]:.2f}%), {v[1]:.0f} of {v[4]:.0f} over a low and deciding one ({100*v[1]/max(v[4],1):.2f}%), {v[2]:.0f} of {v[5]:.0f} other recruited reads ({100*v[2]/v[5]:.2f}%) | decoy {100*v[6]/v[3]:.3f}% and {100*v[7]/v[5]:.3f}% | of {v[8]:.0f} such reads over a low syncmer with their mate among the recruited reads, {v[9]:.0f} ({100*v[9]/max(v[8],1):.1f}%) have a mate with the adapter')
    print(f'{t} | median length of the DNA fragments of a person: median of the {len(IN)} people {np.median(IN):.0f} bases, smallest {min(IN):.0f}, largest {max(IN):.0f}')
    for g,v in sorted(Fr.items()):
        for nm,y in(('low syncmers',np.array(v)),('low and deciding syncmers',np.array([x for x in v if x[2]]).reshape(-1,3))):
            if len(y): print(f'{t} | {g} | {nm} | reads with the first 12 bases of an adapter {len(y)}: length of the DNA fragment, 5, 25, 50, 75, 95% of the reads '+' '.join(f'{z:.0f}' for z in np.percentile(y[:,0],[5,25,50,75,95]))+f' | aligned to the region up to its end (5 bases or fewer left out) {100*(np.abs(y[:,1])<=5).mean():.1f}%')
    log('end'); open(f'{W}/ends.{t}.done','w').write('0\n')
