# own direct count: reads of a person that hold the exact 63 bases of each kept syncmer of the true pair, against the count that SYNG stored (dump). 40 random sample-regions of exactreads.tsv, fixed seed
import csv,collections,gzip,tarfile,io,glob,os,random,statistics as st,sys
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9); M='/moosefs/guarracino/impg-paper'; D=M+'/genotype-human-new/dump'; N='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/'; O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader/'
RC=bytes.maketrans(b'ACGTN',b'TGCAN')
def iv(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def job(a):
    r,s,tr=a; c=r.split('_')[0]; g=M+'/genotype-human-new/cmrg-new/graphs/impgd/'+r+'/g.gfa'; seg={}; seqs={}
    for l in open(g,'rb'):
        f=l.rstrip(b'\n').split(b'\t')
        if f[0]==b'S': seg[f[1]]=f[2].upper()
        elif f[0]==b'P':
            try: k=iv(f[1].decode())
            except ValueError: continue
            seqs[k]=b''.join(seg[x[:-1]] if x[-1:]==b'+' else seg[x[:-1]].translate(RC)[::-1] for x in f[2].split(b','))
    p=glob.glob(f'{D}/pos/cmrg-hgsvc/{c}.*.tar.gz')[0]; walks={}
    with tarfile.open(p) as T:
        for m in T:
            if m.name.endswith(r+'.tsv'):
                for l in io.TextIOWrapper(T.extractfile(m)):
                    if l[0]=='W': f=l.rstrip('\n').split('\t'); walks[f[1],int(f[2]),int(f[3])]=[tuple(map(int,x.split(':'))) for x in f[5].split(',')]
    cnt={}; masked=set()
    with tarfile.open(f'{D}/cmrg-hgsvc/{c}.{s}.tar.gz') as T:
        for m in T:
            if m.name.endswith(r+'.tsv'):
                for l in io.TextIOWrapper(T.extractfile(m)):
                    if l[0]=='N': f=l.split('\t'); cnt[int(f[1])]=int(f[2]); (masked.add(int(f[1])) if f[3][0]=='1' else None)
    def near(z,d):   # the interval of the same sequence with the largest overlap
        o=[(min(z[2],k[2])-max(z[1],k[1]),k) for k in d if k[0]==z[0]]; return max(o)[1] if o and max(o)[0]>0 else None
    copies=collections.Counter(); mer={}; amb=0
    for t in tr:
        z=iv(t); w=near(z,walks)
        if w is None: return r,s,None
        for n,x in walks[w]:
            copies[abs(n)]+=1
            if abs(n) in mer: continue
            for k,q in seqs.items():
                if k[0]==w[0] and k[1]<=x and x+63<=k[2]: mer[abs(n)]=q[x-k[1]:x-k[1]+63]; break
    v=[n for n in copies if n not in masked and n in mer]; e=st.median(cnt.get(n,0)/copies[n] for n in v); want=collections.defaultdict(list)
    for n in v:
        want[mer[n]].append(n); y=mer[n].translate(RC)[::-1]
        if y!=mer[n]: want[y].append(n)
    seen=set(); mine=collections.Counter(); files=0; reads=0
    for l0 in open(f'{M}/genotype-human-cross/cmrg-hgsvc/out/tux07/run/syng/{c}/{s}.reads.list'):
        b=os.path.basename(l0.strip())
        if not b.startswith(r+'.'): continue
        files+=1; name=None
        for l in gzip.open(f'{M}/genotype-human-cross/cmrg-hgsvc/recruit/{s}/{b}'):
            if l[:1]==b'>': name=l; continue
            y=l.strip().upper()
            if (name,y) in seen: continue
            seen.add((name,y)); reads+=1; hit=set()
            for i in range(len(y)-62):
                for n in want.get(y[i:i+63],()): hit.add(n)
            mine.update(hit)
    lo=[n for n in v if cnt.get(n,0)/copies[n]<.5*e]; ot=[n for n in v if cnt.get(n,0)/copies[n]>=.5*e]; f=lambda L:(len(L),sum(cnt.get(n,0) for n in L),sum(mine[n] for n in L),sum(copies[n]*e for n in L),sum(cnt.get(n,0)!=mine[n] for n in L))
    return r,s,e,f(lo),f(ot),files,reads
if __name__=='__main__':
    T={}
    for x in csv.DictReader(open(O+'qv.tsv'),delimiter='\t'):
        if x['test']=='cmrg-hgsvc' and x['program']=='SYNG' and x['status']=='ok': T[x['region'],x['sample']]=(x['true_1'],x['true_2'])
    K=[tuple(l.split('\t')[:2]) for l in open(N+'exactreads.tsv')]; random.seed(20261227); K=random.sample(K,40); S=[[0]*5,[0]*5]
    with ProcessPoolExecutor(4) as x:
        for y in x.map(job,[(r,s,T[r,s]) for r,s in K]):
            if y[2] is None: print('no walk',y[:2]); continue
            for i in(0,1):
                for j in range(5): S[i][j]+=y[3+i][j]
    for n,z in zip(('under half of the expected','other'),S): print(n,'syncmers',z[0],'SYNG',z[1],'own count',z[2],'expected',round(z[3]),'SYNG/expected',round(z[1]/z[3],3),'own/expected',round(z[2]/z[3],3),'syncmers with another count',z[4])
