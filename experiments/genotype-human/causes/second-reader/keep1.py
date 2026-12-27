# HG00438, 326 CMRG regions, calls of impg genotype (nodes only) with and without the mask of syncmers that the panel also has outside, for 63, 41 and 31 bases: haplotypes with QV > 33
import csv,collections,glob,math,subprocess
csv.field_size_limit(10**9); M='/moosefs/guarracino/impg-paper'; O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'; RC=str.maketrans('ACGTN','TGCAN'); s='HG00438'
def iv(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
C=collections.defaultdict(dict)
for K in(63,41,31):
    for m in('mask','keep'):
        for f in glob.glob(f'{M}/genotype-human-syng-length/mask/{K}/chr*.{m}.tsv'):
            h=None
            for l in open(f):
                y=l.rstrip('\n').split('\t')
                if y[0]=='#rank': h=y
                elif l[0]!='#' and y[0]=='1': d=dict(zip(h,y)); C['_'.join((d['chrom'].split('#')[-1],d['start'],d['end']))][K,m]=d['regions'].split(',') if d['status']=='PASS' else None
S0={}; gene={}
for K in(63,41,31):
    for x in csv.DictReader(open(f'{M}/genotype-human-syng-length/{K}.score.tsv'),delimiter='\t'):
        if x['method']=='syng.x' and x['sample']==s: S0[K,x['region']]=x; gene[x['region']]=x['gene']
T=collections.Counter(); n=0; same=collections.Counter(); per=collections.defaultdict(dict)
for r,v in sorted(C.items()):
    x=S0[63,r]
    if x['status'].startswith('truth_'): continue
    seg={}; pa={}
    for l in open(f'{M}/genotype-human-new/cmrg-hprc/graphs/impgd/{r}/g.gfa'):
        f=l.rstrip('\n').split('\t')
        if f[0]=='S': seg[f[1]]=f[2].upper()
        elif f[0]=='P': pa[f[1]]=f[2].split(',')
    Q={}
    def seq(n):
        if n not in Q: Q[n]=''.join(seg[y[:-1]] if y[-1]=='+' else seg[y[:-1]].translate(RC)[::-1] for y in pa[n])
        return Q[n]
    ref=seq(next(k for k in pa if 'grch38' in k)); F1={ref[i:i+31] for i in range(len(ref)-30)}; rr=ref.translate(RC)[::-1]; F2={rr[i:i+31] for i in range(len(rr)-30)}
    def find(z):
        c,a,b=iv(z); o=[]
        for k in pa:
            try: d=iv(k)
            except ValueError: continue
            if d[0]==c and min(b,d[2])>max(a,d[1]): o.append((min(b,d[2])-max(a,d[1]),k))
        return max(o)[1] if o else None
    tr=[x['true_1'],x['true_2']]; call={k:[find(z) for z in c] if c else [None,None] for k,c in v.items()}; use=sorted({y for c in call.values() for y in c if y}|set(tr)); q2={}
    for y in use:
        z=seq(y); w=[z[i:i+31] for i in range(0,len(z)-30,20)]; q2[y]=z.translate(RC)[::-1] if sum(k in F2 for k in w)>sum(k in F1 for k in w) else z
    ix={y:i for i,y in enumerate(use)}; P=[(a,b) for a in use for b in tr]; e=subprocess.run([O+'ed'],input=f'{len(use)}\n'+'\n'.join(q2[y] for y in use)+f'\n{len(P)} 1500\n'+'\n'.join(f'{ix[a]} {ix[b]}' for a,b in P)+'\n',capture_output=True,text=True,check=True).stdout.split(); qv={k:-10*math.log10(max(.5,int(d))/max(len(q2[k[0]]),len(q2[k[1]]))) for k,d in zip(P,e)}
    def good(c):
        if None in c: return sum(max(qv[y,t] for t in tr)>33 for y in c if y)
        a=(qv[c[0],tr[0]],qv[c[1],tr[1]]); b=(qv[c[0],tr[1]],qv[c[1],tr[0]]); return sum(z>33 for z in(a if sum(a)>=sum(b) else b))
    n+=2
    for k,c in call.items(): g=good(c); T[k]+=g; per[r][k]=g
    for K in(63,41,31): st=S0[K,r]; T[K,'stored']+=sum(float(st[z])>33 for z in('QV_1','QV_2')); same[K]+=sorted(filter(None,call[K,'mask']))==sorted((st['pred_1'],st['pred_2'])); per[r][K,'stored']=sum(float(st[z])>33 for z in('QV_1','QV_2'))
print('haplotypes',n)
for K in(63,41,31): print(K,'bases: stored calls',T[K,'stored'],'| nodes only with the mask',T[K,'mask'],'| nodes only without the mask',T[K,'keep'],'| same pair as stored',same[K],'of',n//2)
for K in(41,31):
    lose=[r for r in per if per[r][K,'mask']<per[r][63,'mask']]; ls=[r for r in per if per[r][K,'stored']<per[r][63,'stored']]
    print(K,'regions that lose against 63 with the mask',len(lose),'of these repaired without the mask',sum(per[r][K,'keep']>=per[r][63,'mask'] for r in lose),'| stored calls that lose',len(ls),'of these right again without the mask',sum(per[r][K,'keep']>=per[r][63,'stored'] for r in ls),[(gene[r],per[r][63,'mask'],per[r][K,'mask'],per[r][K,'keep']) for r in lose][:20])
    print('   without the mask: regions better than with it',sum(per[r][K,'keep']>per[r][K,'mask'] for r in per),'worse',sum(per[r][K,'keep']<per[r][K,'mask'] for r in per))
print(63,'without the mask: better',sum(per[r][63,'keep']>per[r][63,'mask'] for r in per),'worse',sum(per[r][63,'keep']<per[r][63,'mask'] for r in per))
