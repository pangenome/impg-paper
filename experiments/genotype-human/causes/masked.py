# regions where SYNG has no syncmer on every candidate (nearly all masked), before and after the correction, against the gap to Locityper. masked.py cmrg-hgsvc|cmrg-new
import re,csv,glob,collections,statistics as st,sys
from concurrent.futures import ThreadPoolExecutor
t=sys.argv[1]; M='/moosefs/guarracino/impg-paper'
D={'cmrg-hgsvc':(M+'/genotype-human-cross/cmrg-hgsvc/out/tux07/run/syng','un64.cmrg-hgsvc','../cmrg-hgsvc.syng','un64/cmrg-hgsvc.syng','../cmrg-hgsvc.loc.1.8.2--hd612981_0'),'cmrg-new':(M+'/genotype-human-new/cmrg-new/out/all/run/syng','opt.unassigned','cmrg-new.syng','unassigned/cmrg-new.syng','cmrg-new.loc.1.8.2--hd612981_0')}[t]
rel={'HG01891','HG03453'} if t=='cmrg-new' else set()
def rd(f):
    s=f.split('/')[-1].split('.')[0]; o={}
    if s in rel: return o
    for l in open(f,errors='replace'):
        m=re.search(r'#(chr\w+):(\d+)-(\d+): (.*)',l)
        if not m: continue
        r='_'.join(m.groups()[:3]); x=re.search(r'edge features: (\d+) candidate edges, (\d+) crossed',m[4]); y=re.search(r'over (\d+) candidates, (\d+) nodes, (\d+) on every',m[4])
        if x: o.setdefault((s,r),{}).update(e=int(x[1]),c=int(x[2]))
        if y: o.setdefault((s,r),{}).update(k=int(y[1]),n=int(y[2]),a=int(y[3]))
    return o
def logs(d):
    z={}
    with ThreadPoolExecutor(32) as p:
        for o in p.map(rd,glob.glob(d+'/chr*/*.infer.log')): z.update(o)
    return z
def load(p):
    m='loc.1.8.2--hd612981_0' if 'loc' in p else 'syng.x'
    return {(r['sample'],r['region']):sum(r[q] not in ('','NA') and float(r[q])>33 for q in ('QV_1','QV_2')) if r['status']=='ok' else 0 for r in csv.DictReader(open(p+'.score.tsv'),delimiter='\t') if r['method']==m and r['sample'] not in rel}
B=logs(D[0]); A=logs(D[1]+'/all/run/syng'); SB,SA,L=load(D[2]),load(D[3]),load(D[4]); print(t,'logs',len(B),len(A),'scores',len(SB),len(SA),len(L))
U={r['region']:int(r['U_keys']) for r in csv.DictReader(open('why.tsv'),delimiter='\t')}
R=collections.defaultdict(list)
for k in A: R[k[1]].append(k)
z=lambda T,r:st.median(T[k]['a']/T[k]['n'] for k in R[r] if k in T and T[k].get('n'))
g=collections.defaultdict(collections.Counter); out=[]
for r,K in R.items():
    b,a=z(B,r)==0,z(A,r)==0; c=('masked' if b else 'ok')+' > '+('masked' if a else 'ok'); K=[k for k in K if k in L]
    v=dict(regions=1,U=U[r]>0,haplotypes=2*len(K),before=sum(SB.get(k,0) for k in K),after=sum(SA.get(k,0) for k in K),Locityper=sum(L[k] for k in K)); g[c].update(v)
    if a: out.append((v['Locityper']-v['after'],r,U[r],st.median(A[k]['k'] for k in R[r]),st.median(A[k]['n'] for k in R[r]),v['before'],v['after'],v['Locityper'],v['haplotypes']))
for c,v in g.items(): print(c,dict(v),'gap',v['Locityper']-v['after'],f"after {100*v['after']/v['haplotypes']:.2f}% Locityper {100*v['Locityper']/v['haplotypes']:.2f}%")
print('still masked, largest gaps (gap region U_keys candidates nodes before after Locityper n)'); [print(*x) for x in sorted(out,reverse=True)]
