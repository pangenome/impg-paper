# The person's own two sequences of every sample-region, one FASTA per sample-region, to count the copies of every k-mer inside of the region. chk_true.py JOBS   output: scan/true/PERSON/INDEX.fa, scan/PERSON.tlist
from chk_common import *; from concurrent.futures import ProcessPoolExecutor
def job(a):
    p,r,L=a; F=fasta(SF[p][r]); bad=0
    for s,i,own in L:
        q=[F.get(n.split('(')[0]) for n in own]
        if None in q: bad+=1; continue
        with open(f'{O}/scan/true/{s}/{i}.fa','w') as f: f.writelines(f'>{h}\n{x}\n' for h,x in enumerate(q))
    return len(L),bad
if __name__=='__main__':
    SF={p:seqfiles(p) for p in SEQ}; J={t:calls(t) for t in P6}; A=collections.defaultdict(list); P=open(O+'/scan/people.txt').read().split()
    for s in P:
        os.makedirs(f'{O}/scan/true/{s}',exist_ok=True)
        with open(f'{O}/scan/{s}.tlist','w') as h:
            for l in open(f'{O}/scan/{s}.regions'): i,t,c,a,b=l.split(); r=f'{c}_{a}_{b}'; A[T[t][5],r].append((s,i,J[t][r,s]['own'])); print(i,f'{O}/scan/true/{s}/{i}.fa',sep='\t',file=h)
    n=b=0
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for y,z in x.map(job,[(p,r,L) for (p,r),L in A.items()],chunksize=2): n+=y; b+=z
    say('sample-regions',n,'without the two sequences of the person',b); open(O+'/scan/true.done','w').write(f'{int(b>0)}\n')
