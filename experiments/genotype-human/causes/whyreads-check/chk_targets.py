# Targets of the k-mer count, per person: every low syncmer of every sample-region (new people: low and deciding ones) and 60 other syncmers drawn at random. chk_targets.py JOBS [PERSON,...]   output: scan/PERSON.{targets,regions,list,pkl}
from chk_common import *; from concurrent.futures import ProcessPoolExecutor
FIVE={'HG00438','HG00621','HG00673','HG00733','HG00735'}
def files(t,s,r):
    if t=='cmrg-hprc' and s in FIVE: c=r.split('_')[0]; return [f'{H}/cosigt-run/results/samtools/fasta/{s}/{c}/{r}/{r}.mapped.fasta.gz',f'{H}/cosigt-run/results/kfilt/{s}/{c}/{r}/{r}.unmapped.fasta.gz']
    return [f'{T[t][3]}/{s}/{r}.{x}.fa.gz' for x in('mapped','unmapped')]
def job(s):
    rg=np.random.default_rng(int.from_bytes(s.encode(),'little')%2**63); reg=[]; n=0; I={}
    with open(f'{O}/scan/{s}.targets','w') as f, open(f'{O}/scan/{s}.regions','w') as g, open(f'{O}/scan/{s}.list','w') as h:
        for t in P6:
            p=f'{O}/base/{t}/{s}.pkl'
            if not os.path.exists(p): continue
            for r,o in sorted(pickle.load(open(p,'rb')).items()):
                if o['status']!='ok': continue
                low=o['N']/o['k']<.5*o['e']; P=o['P'] if o['P'] is not None else np.zeros(len(low),int); dec=P<o['k']; A=np.flatnonzero(low if t in P4 else low&dec); B=np.flatnonzero(~low); B=np.sort(rg.choice(B,min(60,len(B)),replace=False)); q=np.concatenate([A,B])
                i=len(reg); reg.append((t,r)); c,a,b=r.split('_'); print(i,t,c,a,b,sep='\t',file=g); print(i,*files(t,s,r),sep='\t',file=h)
                for j in q.tolist(): print(i,o['sq'][j],sep='\t',file=f)
                I[t,r]=dict(q=q,first=n,low=low[q],dec=dec[q],k=o['k'][q],N=o['N'][q],P=P[q],e=o['e'],bad=o['bad'],cls=bool(o.get('missing')),ids=o['ids'][q]); n+=len(q)
    miss=[x for l in open(f'{O}/scan/{s}.list') for x in l.rstrip('\n').split('\t')[1:] if not os.path.exists(x)]
    pickle.dump(I,open(f'{O}/scan/{s}.pkl','wb')); return s,len(I),n,miss
if __name__=='__main__':
    os.makedirs(O+'/scan',exist_ok=True); P=sys.argv[2].split(',') if len(sys.argv)>2 else sorted({f[:-4] for t in P6 for f in os.listdir(f'{O}/base/{t}')})
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for s,a,n,m in x.map(job,P): say(s,'sample-regions',a,'targets',n,'files of reads that do not exist',len(m),m[:2])
    open(O+'/scan/people.txt','w').write('\n'.join(P)+'\n')
