# New people: are the recruited reads in the direction of the sequencer, and is a read counted once per region? Every read of the two recruited files against the BAM they come from. chk_orient.py JOBS   output: orient.txt
from chk_common import *; import subprocess; from concurrent.futures import ProcessPoolExecutor
def job(a):
    t,s,rs=a; c=collections.Counter()
    for r in rs:
        S={}; seen=0
        for x in('mapped','unmapped'):
            f=f'{T[t][3]}/{s}/{r}.{x}.fa.gz'
            if not os.path.exists(f): c['no file']+=1; continue
            n=None
            for l in gzip.open(f,'rt'):
                if l[0]=='>': n=l[1:].split()[0]; continue
                q=l.strip(); seen+=1; c['twice']+=n in S; S[n]=q
        c['reads']+=seen; ct,x,y=r.split('_'); hit=0
        p=subprocess.Popen(['samtools','view','-F','0x900',f'{T[t][4]}/{s}/realigned.bam',f'{ct}:{int(x)+1}-{y}'],stdout=subprocess.PIPE,text=True)
        for l in p.stdout:
            f=l.split('\t',11); g=int(f[1]); q=S.get(f[0]+('/1' if g&64 else '/2' if g&128 else ''))
            if q is None: continue
            v=rc(f[9]) if g&16 else f[9]; hit+=1; c['same']+=v==q; c['turned']+=v!=q and rc(v)==q; c['other bases']+=v!=q and rc(v)!=q; c['reverse in the BAM']+=(g>>4)&1
        assert p.wait()==0; c['not in the BAM of the region']+=len(S)-hit; c['sample-regions']+=1
    return t,c
if __name__=='__main__':
    A=[]; R=collections.defaultdict(collections.Counter)
    for t in('cmrg-new','sv-new'):
        J=collections.defaultdict(list); [J[s].append(r) for r,s in sorted(calls(t))]; A+=[(t,s,v[i::8]) for s,v in J.items() for i in range(8)]
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,c in x.map(job,A): R[t]+=c
    for t,c in R.items(): print(t,dict(c))
