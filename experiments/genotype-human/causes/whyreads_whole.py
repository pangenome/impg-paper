# Is a read of the region or of another place of the person? We align the reads over the low syncmers (recruited reads with differences, and reads that were not recruited) to the two sequences of the region and to the whole assembly of the person (minimap2 2.24 -x sr, best score).
# A read is of another place when it fits there with at least one difference less (10 points or more). New people: the sequences of the region are the person's own ones and the best pair of the panel.
# whyreads_whole.py JOBS THREADS hprc|hgsvc [TEST,...] [PERSON,...]   output: whole/PERSON.SET.pkl, (test, region) -> score in the assembly minus score in the region of the recruited reads (order of km['low'] of whyreads_place.py) and of those that were not recruited (order of whyreads_lost.py), and bases at the start and at the end of the recruited reads that the alignment to the region leaves out (the reads are in the direction of sequencing)
import subprocess; from whyreads_lost import *; from whyreads_sum import SET
MM='/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2'
def score(ref,fa,t):   # best alignment of every read: score, bases left out at the start and at the end
    cat=subprocess.Popen(['cat',*ref],stdout=subprocess.PIPE); p=subprocess.Popen([MM,'-cx','sr','-t',str(t),'-N','50','-p','0.3','-f','20000,40000','-I','20G','--secondary=no','-',fa],stdin=cat.stdout,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True); cat.stdout.close(); o={}
    for l in p.stdout: f=l.rstrip('\n').split('\t'); n=int(f[0]); a=next(int(x[5:]) for x in f[12:] if x.startswith('AS:i:')); o[n]=max(o.get(n,(0,0,0)),(a,int(f[2]),int(f[1])-int(f[3])))
    assert p.wait()==0 and cat.wait()==0; return o
def asm(s,st): f=sorted(glob.glob(f'{H}/download/asm/{s}_[mp]at_hprc_r2_v1.*.fa.gz')) if st=='hprc' else [f'{M}/genotype-human-sv/asm/{s}.vrk-ps-sseq.asm-hap{h}.fasta.gz' for h in(1,2)]; assert len(f)==2 and all(map(os.path.exists,f)),(s,st,len(f)); return f
def person(a):
    s,st,tests,th=a; full,_=whole(s); tmp=tempfile.mkdtemp(dir=W+'/tmp'); R={}; at={}; n=0; t0=time.time()
    with open(tmp+'/all.fa','w') as All:
        for t in tests:
            if not os.path.exists(f'{W}/place/{t}/{s}.pkl'): continue
            J=sets(t); L=pickle.load(open(f'{W}/lost/{t}/{s}.pkl','rb'))
            for r,v in pickle.load(open(f'{W}/place/{t}/{s}.pkl','rb')).items():
                if v[0]!='ok': continue
                rd=[]; seen=set()
                for u in recruited(t,s,r):
                    for x in fasta(u):
                        if x not in seen: seen.add(x); rd.append(x[1])
                q=[rd[j] for j in v[10]['low'][2][0].tolist()]; m=len(q); lo=L.get(r)
                if lo is not None and lo[5] is not None:
                    sq={}; [sq.setdefault(h8(x[0]),x[0]) for x in full[r]]; q+=[sq[y] for y in lo[5][5].tolist()]
                at[t,r]=(n,m,len(q))
                if q:
                    x=''.join(f'>{n+i}\n{y}\n' for i,y in enumerate(q)); All.write(x); open(tmp+'/q.fa','w').write(x); own=(seqs(OWN[t],r,J[r,s][2]) or ()) if t in OWN else (); open(tmp+'/r.fa','w').write(''.join(f'>{i}\n{y}\n' for i,y in enumerate((*own,*seqs(PANEL.get(t,t),r,J[r,s][1]))))); R.update(score([tmp+'/r.fa'],tmp+'/q.fa',1)); n+=len(q)
    t1=time.time(); G=score(asm(s,st),tmp+'/all.fa',th); d=np.array([G.get(i,(0,))[0]-R.get(i,(0,))[0] for i in range(n)],np.int16); cl=np.array([R.get(i,(0,-1,-1))[1:] for i in range(n)],np.int16).reshape(-1,2); shutil.rmtree(tmp); pickle.dump({k:(d[a:a+m],d[a+m:a+z],cl[a:a+m]) for k,(a,m,z) in at.items()},open(f'{W}/whole/{s}.{st}.pkl','wb')); return s,len(at),n,int((d>=10).sum()),sum(i not in G and i not in R for i in range(n)),round(t1-t0),round(time.time()-t1)
if __name__=='__main__':
    j,th,st=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; TT=[t for t in(sys.argv[4].split(',') if len(sys.argv)>4 else TESTS) if SET[t]==st]; P=sys.argv[5].split(',') if len(sys.argv)>5 else sorted({os.path.basename(p)[:-4] for t in TT for p in glob.glob(f'{W}/place/{t}/*.pkl')}); os.makedirs(W+'/whole',exist_ok=True); log('whole',st,'tests',TT,'people',len(P))
    with ProcessPoolExecutor(j) as x:
        for s,a,b,c,e,u,v in x.map(person,[(s,st,TT,th) for s in P]): log(s,'sample-regions',a,'reads',b,'fit better at another place',c,'not aligned',e,f'{u} s regions, {v} s assembly')
    log('end'); open(f'{W}/whole.{st}.done','w').write('0\n')
