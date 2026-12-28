# Error rates over the low syncmers without the reads of another place. whyreads_err.py counts every recruited read, also the reads that fit another place of the person's assembly better (10 points or more, whyreads_whole.py). Here we align the recruited reads again (options of whyreads_place.py)
# and count substitutions, insertions and deletions per 1,000 aligned bases (clipped ends left out) over the low syncmers and over the other ones, by half of the read in the direction of sequencing: for the reads of the place, and for the reads of another place. Rate of a person: ratio low / other with the reads of the place only.
# Sample-regions as whyreads_align.py. whyreads_rates.py TEST JOBS [PERSON,...]   output: rates.TEST.pkl, table on the screen
from whyreads_align import *; from whyreads_place import align,fasta,CG; from whyreads_sum import SET
def person(a):
    t,s,rows=a; tmp=tempfile.mkdtemp(dir=W+'/tmp'); P=pickle.load(open(f'{W}/place/{t}/{s}.pkl','rb')); H_=pickle.load(open(f'{W}/whole/{s}.{SET[t]}.pkl','rb')); A=collections.defaultdict(lambda:np.zeros((2,2,2,4))); n=collections.Counter()   # reads of another place, low, half of the read -> bases, substitutions, insertions, deletions
    for r,v,st,d in load(t,s,rows):
        if st!='ok' or P.get(r,(0,))[0]!='ok': n['left out']+=1; continue
        rd=[]; seen=set()
        for u in recruited(t,s,r):
            for x in fasta(u):
                if x not in seen: seen.add(x); rd.append(x)
        ix=P[r][10]['low'][2][0]; w=H_[t,r][0]; assert len(ix)==len(w); fo=np.zeros(len(rd),int); fo[ix[w>=10]]=1; n['reads of another place']+=int((w>=10).sum()); n['reads with differences over a low syncmer']+=len(w)
        S=d['S']; off=np.cumsum([0]+[len(x) for x in S]); ref=np.frombuffer(''.join(S).encode(),np.uint8); lb=np.zeros(len(ref)+1,int); ob=lb.copy(); lw=d['low'][d['wid']]; [(np.add.at(b,d['win'][m],1),np.add.at(b,d['win'][m]+63,-1)) for b,m in((lb,lw),(ob,~lw))]; lb=np.cumsum(lb)[:-1]>0; ob=np.cumsum(ob)[:-1]>0; cl=np.where(lb,1,np.where(ob,0,2)); B=np.zeros((2,3,2,4))
        for i,h,rv,p,cg,b in align(tmp,S,rd):
            if h<0: continue
            b=np.frombuffer(b.encode(),np.uint8); L=len(b); q=0; x=p+off[h]; o=B[fo[i]]; hf=lambda q:((L-1-q if rv else q)*2//L)
            for m,c in CG.findall(cg):
                m=int(m)
                if c=='M': k=cl[x:x+m]*2+hf(np.arange(q,q+m)); y=b[q:q+m]!=ref[x:x+m]; o.reshape(6,4)[:,0]+=np.bincount(k,minlength=6); o.reshape(6,4)[:,1]+=np.bincount(k[y],minlength=6); q+=m; x+=m
                elif c=='S': q+=m
                elif c=='I': o[cl[min(x,len(cl)-1)],hf(q),2]+=1; q+=m
                elif c=='D': o[cl[x],hf(min(q,L-1)),3]+=1; x+=m
        A[grp(v[4],v[3])]+=B[:,:2]; n[grp(v[4],v[3])]+=1
    shutil.rmtree(tmp); return s,dict(A),n
if __name__=='__main__':
    t=sys.argv[1]; A,_=chosen(t); B=collections.defaultdict(list); [B[s].append((a[1],v)) for a in A for s,v in a[3]]; P=sys.argv[3].split(',') if len(sys.argv)>3 else sorted(B); Z={}; N=collections.Counter(); log('rates',t,'people',len(P),'sample-regions',sum(len(B[s]) for s in P))
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for s,a,n in x.map(person,[(t,s,B[s]) for s in P]): Z[s]=a; N+=n; log(s,dict(n))
    pickle.dump(Z,open(f'{W}/rates.{t}.pkl','wb')); f=lambda z:' '.join(f'{1000*z[i]/max(z[0],1):.2f}' for i in(1,2,3))
    for g in('wrong, reads missing','right'):
        X=sum(a[g] for a in Z.values() if g in a); q=np.array([(a[g][0,1].sum(0),a[g][0,0].sum(0)) for a in Z.values() if g in a and a[g][0,1,:,0].sum()>=1000]); q=(q[:,0,1]/q[:,0,0])/np.maximum(q[:,1,1]/q[:,1,0],1e-9)
        for u,nm in enumerate(('reads of the place','reads of another place')):
            for l,k in((1,'low'),(0,'other')): z=X[u,l]; print(f'{t} | {g} | {nm} | {k} syncmers: aligned bases {z[:,0].sum():.0f}, substitutions, insertions, deletions per 1,000 bases {f(z.sum(0))} | first half of the read {f(z[0])} | second half {f(z[1])}')
        print(f'{t} | {g} | reads of the place: more substitutions per base over the low syncmers in {int((q>1).sum())} of {len(q)} people, median ratio {np.median(q):.1f}, smallest {q.min():.1f}')
    print(f'{t} | reads with differences over a low syncmer {N["reads with differences over a low syncmer"]}, of another place {N["reads of another place"]} | sample-regions left out {N["left out"]}')
