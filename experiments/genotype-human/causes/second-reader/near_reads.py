# syncmers of the true pair under half of the expected reads: exact reads plus reads with 1 to 6 differences, with a denser seed (every 16 bases of the 63, step 1) than exactreads.py (3 seeds of 21). Same 40 random sample-regions as exact_my.py
import collections,gzip,os,random,sys,ast
from concurrent.futures import ProcessPoolExecutor
O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; src=open(O+'exact_my.py').read(); exec(src.split("if __name__=='__main__':")[0]); body=src[src.index("    r,s,tr=a;"):src.index("    seen=set(); mine=")]; code='\n'.join(l[4:] for l in body.split('\n'))
def job2(a):
    g=dict(globals()); g['a']=a; exec(code.replace("return r,s,None","raise SystemExit('no walk')"),g); r,s=a[0],a[1]; v,cnt,copies,e,mer,seqs,c,near=(g[k] for k in('v','cnt','copies','e','mer','seqs','c','near')); low=[n for n in v if cnt.get(n,0)/copies[n]<.5*e]; own=set()
    for t in a[2]:
        z=near(iv(t),seqs); q=seqs[z]; own|={q[i:i+63] for i in range(len(q)-62)}; q=q.translate(RC)[::-1]; own|={q[i:i+63] for i in range(len(q)-62)}
    seed=collections.defaultdict(list); pat=[]
    for n in low:
        for q in(mer[n],mer[n].translate(RC)[::-1]):
            i=len(pat); pat.append((n,q))
            for o in range(48): seed[q[o:o+16]].append((o,i))
    ex=collections.Counter(); nr=collections.Counter(); seen=set()
    for l0 in open(f'{M}/genotype-human-cross/cmrg-hgsvc/out/tux07/run/syng/{c}/{s}.reads.list'):
        b=os.path.basename(l0.strip())
        if not b.startswith(r+'.'): continue
        name=None
        for l in gzip.open(f'{M}/genotype-human-cross/cmrg-hgsvc/recruit/{s}/{b}'):
            if l[:1]==b'>': name=l; continue
            y=l.strip().upper()
            if (name,y) in seen: continue
            seen.add((name,y)); cand=set(); E=set(); Q=set()
            for i in range(len(y)-15):
                for o,p in seed.get(y[i:i+16],()):
                    if 0<=i-o<=len(y)-63: cand.add((i-o,p))
            for j,p in cand:
                n,q=pat[p]; z=y[j:j+63]
                if z==q: E.add(n)
                elif z not in own and sum(u!=w for u,w in zip(z,q))<=6: Q.add(n)
            ex.update(E); nr.update(Q-E)
    return r,s,len(low),sum(ex[n]+nr[n]>=.5*e*copies[n] for n in low),sum(ex[n] for n in low),sum(nr[n] for n in low),sum(e*copies[n] for n in low)
if __name__=='__main__':
    T={}
    for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
        if x['test']=='cmrg-hgsvc' and x['program']=='SYNG' and x['status']=='ok': T[x['region'],x['sample']]=(x['true_1'],x['true_2'])
    F={tuple(l.split('\t')[:2]):ast.literal_eval(l.rstrip('\n').split('\t')[3]) for l in open(N+'exactreads.tsv')}; K=list(F); random.seed(20261227); K=random.sample(K,40); S=[0]*5; P=[0,0,0,0]
    with ProcessPoolExecutor(4) as x:
        for y in x.map(job2,[(r,s,T[r,s]) for r,s in K]):
            S=[p+q for p,q in zip(S,y[2:])]; z=F[y[0],y[1]].get('under half',(0,)*8); P=[p+q for p,q in zip(P,(z[0],z[5],z[4],z[3]))]
    print('low syncmers',S[0],'exact plus near reach half',S[1],f'({100*S[1]/S[0]:.1f}%)','exact / expected',round(S[2]/S[4],3),'near / expected',round(S[3]/S[4],3),'| script on the same sample-regions: low',P[0],'reach half',P[1],f'({100*P[1]/P[0]:.1f}%)','near / expected',round(P[2]/P[3],3))
