# QV of every pair that chk_score.py puts first against the person's own sequences (compute_qv of the project, candidate turned to the strand that shares more 31-mers). chk_qv.py JOBS TEST,...   output: qv/PANEL.PANEL_OF_THE_TRUTH.REGION.pkl
from chk_common import *; import subprocess,tempfile,shutil; from concurrent.futures import ProcessPoolExecutor,as_completed
IMG=H+'/containers/1c32008fcf9e1486aedf4d404b226f33.simg'; b0=lambda n:n.split('(')[0]
def job(a):
    p,q,r,W=a
    A=fasta(seqfiles(p)[r]); B=A if p==q else fasta(seqfiles(q)[r]); tmp=tempfile.mkdtemp(dir=O+'/tmp'); ks={}; F={}
    def km(s,step=1): return [s[i:i+31] for i in range(0,len(s)-30,step)]
    def file(k,s):
        if k not in F: F[k]=f'{tmp}/{len(F)}.fa'; open(F[k],'w').write(f'>x\n{s}\n')
        return F[k]
    with open(tmp+'/pairs','w') as g:
        for c,t in W:
            if t not in ks: ks[t]=(set(km(B[t])),set(km(rc(B[t]))))
            x=km(A[c],20); v=sum(y in ks[t][1] for y in x)>sum(y in ks[t][0] for y in x); g.write(file(('c',c,v),rc(A[c]) if v else A[c])+'\t'+file(('t',t),B[t])+'\n')
    z=subprocess.run(['apptainer','exec','-B','/mnt/nvme3n1/guarracino/impg-paper/yeast235',IMG,'bash','-c',f'set -euo pipefail; while IFS=$\'\\t\' read -r a b; do compute_qv "$a" "$b"; done < {tmp}/pairs'],capture_output=True,text=True); assert z.returncode==0,z.stderr[-500:]
    v=list(map(float,z.stdout.split())); assert len(v)==len(W); shutil.rmtree(tmp); return p,q,r,dict(zip(W,v))
def pairqv(Q,c,t): g=lambda a,b:99. if a==b else Q[a,b]; c=[b0(x) for x in c]; t=[b0(x) for x in t]; x,y=(g(c[0],t[0]),g(c[1],t[1])),(g(c[0],t[1]),g(c[1],t[0])); return x if sum(x)>=sum(y) else y
TIED=('exact','fill','explained','mask impgd','random impgd','graph stored','graph exact')   # the first 40 of the tied pairs (they are in random order)
if __name__=='__main__':
    os.makedirs(O+'/qv',exist_ok=True); A=collections.defaultdict(set)
    for t in sys.argv[2].split(','):
        for o in pickle.load(open(f'{O}/score/{t}.pkl','rb')):
            if o['status']!='ok': continue
            for h in {tuple(v) for v in (*o['first'].values(),*(z for w,(_,y) in o.get('tie',{}).items() if w in TIED for z in y[:40])) if v and None not in v}:
                for c in h: A[T[o['t']][0],T[o['t']][5],o['r']]|={(b0(c),b0(x)) for x in o['own'] if b0(c)!=b0(x)}
    B=[]; old={}; n=0
    for (p,q,r),v in A.items():
        f=f'{O}/qv/{p}.{q}.{r}.pkl'; old[p,q,r]=pickle.load(open(f,'rb')) if os.path.exists(f) else {}; v=sorted(w for w in v if w not in old[p,q,r]); v.sort(key=lambda w:w[1]); B+=[(p,q,r,v[i:i+120]) for i in range(0,len(v),120)]
    B.sort(key=lambda a:-len(a[3])*(int(a[2].split('_')[2])-int(a[2].split('_')[1]))); left=collections.Counter(b[:3] for b in B); say('regions',len(A),'pairs',sum(len(v) for v in A.values()),'new',sum(len(b[3]) for b in B),'parts',len(B))
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for f in as_completed([x.submit(job,b) for b in B]):
            p,q,r,o=f.result(); old[p,q,r].update(o); n+=len(o); left[p,q,r]-=1
            if not left[p,q,r]: g=f'{O}/qv/{p}.{q}.{r}.pkl'; pickle.dump(old[p,q,r],open(g+'.tmp','wb')); os.rename(g+'.tmp',g)
    say('end',n)
