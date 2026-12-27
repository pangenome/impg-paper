# what separates the wrong call from the true haplotype, against what separates the true haplotype from all other panel sequences at the same distance (1 to 20 edits), CMRG regions under 50 kb, cmrg-hgsvc (63 people in the panel)
import csv,collections,glob,gzip,sys,math
sys.path.insert(0,'pylib'); import edlib,re
from concurrent.futures import ProcessPoolExecutor
exec(open('where.py').read().split("t=sys.argv[1]")[0])
G='/moosefs/guarracino/impg-paper/genotype-human-cross/cmrg-hgsvc/cosigt-run/results/bedtools/getfasta'
def rd(p):
    n=None; d={}
    for l in gzip.open(p,'rt'):
        if l[0]=='>': n=l[1:].split()[0]; d[n]=[]
        else: d[n].append(l.strip().upper())
    return {k:''.join(v) for k,v in d.items()}
def kind(q,t,K=20):
    r=edlib.align(q,t,mode='NW',task='path',k=K)
    if r['editDistance']<1: return None if r['editDistance']<0 else ('exact',0,0,())
    i=0; snp=ind=run=0; pos=[]; hp=True; j=0
    for n,o in re.findall(r'(\d+)([=XID])',r['cigar']):
        n=int(n)
        if o=='X': snp+=n; pos.append(j)
        if o in 'ID':
            ind+=n; pos.append(j); s=q[i:i+n] if o=='I' else t[j:j+n]
            # indel in a tandem repeat or homopolymer: the inserted or deleted bases repeat next to it
            w=(q[i+n:i+2*n],q[max(0,i-n):i]) if o=='I' else (t[j+n:j+2*n],t[max(0,j-n):j]); hp&=s in w
        i+=n if o in '=XI' else 0; j+=n if o in '=XD' else 0
    c='SNP only' if not ind else ('tandem indel only' if hp else 'other indel only') if not snp else 'SNP and indel'
    return c,snp,ind,tuple(min(p,len(t)-p) for p in pos)
def orient(d):
    c=str.maketrans('ACGT','TGCA'); g=next(v for k,v in d.items() if k.startswith('grch38#')); K={g[i:i+31] for i in range(len(g)-30)}; o={}
    for n,v in d.items():
        r=v.translate(c)[::-1]; o[n]=r if sum(r[i:i+31] in K for i in range(0,len(r)-30,20))>sum(v[i:i+31] in K for i in range(0,len(v)-30,20)) else v
    return o
def pair(d,t,p,q):
    # which called sequence goes with which true one: the assignment whose edit distances give the reported QVs (QV_1 belongs to the first call)
    s=lambda n:n.split('(')[0]
    if any(s(n) not in d for n in (*t,*p)): return None
    Q=lambda a,b:(lambda r:-10*math.log10(max(.5,r['editDistance'])/r_len(r)))(edlib.align(d[s(a)],d[s(b)],mode='NW',task='path'))
    r_len=lambda r:sum(int(n) for n in re.findall(r'\d+',r['cigar']))
    x=(Q(p[0],t[0]),Q(p[1],t[1])); y=(Q(p[0],t[1]),Q(p[1],t[0])); w=[max(abs(a-b) for a,b in zip(v,q)) for v in(x,y)]
    if min(w)>.05: return 'bad'
    return t if w[0]<=w[1] else t[::-1]
def region(a):
    r,rows=a; f=glob.glob(f"{G}/{r.split('_')[0]}/{r}/*.fasta.gz"); d=orient(rd(f[0])); s=lambda n:n.split('(')[0]; o=collections.Counter(); base=collections.Counter(); B={}
    miss=0
    U=[]
    for m,t,p,q in rows:
        t2=pair(d,t,p,q)
        if t2 is None or t2=='bad': o[m,'not in the FASTA' if t2 is None else 'QV not reproduced']+=2; continue
        U+=[(m,a,b) for a,b in zip(t2,p)]; o[m,'crossed']+=t2!=t
    for m,true,pred in U:
        x=kind(d[s(pred)],d[s(true)]); o[m,x[0] if x else 'over 20 edits']+=1
        if x and x[3]: o[m,'within 300 bp of an end']+=min(x[3])<300; o[m,'near']+=1
    for true in {s(x) for y in rows for x in y[1]}:
        if true not in d: continue
        for v in set(d.values()):
            x=kind(v,d[true]); base[x[0] if x else 'over 20 edits']+=1
            if x and x[3]: base['within 300 bp of an end']+=min(x[3])<300; base['near']+=1
    return r,o,base
if __name__=='__main__':
    F={r['region']:float(r['length']) for r in csv.DictReader(open('feat.hgsvc.cmrg.tsv'),delimiter='\t')}; R=collections.defaultdict(list); done=set()
    for f in sorted(glob.glob(D+'cmrg-hgsvc.*.score.tsv'))+['un64/cmrg-hgsvc.syng.score.tsv']:
        for r in csv.DictReader(open(f),delimiter='\t'):
            n=nm(r['method']); n='SYNG corrected' if f.startswith('un64') and n else n
            if not n or F[r['region']]>=50000 or r['status']!='ok' or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
            if (n,r['sample'],r['region']) in done: continue
            done.add((n,r['sample'],r['region'])); R[r['region']].append((n,(r['true_1'],r['true_2']),(r['pred_1'],r['pred_2']),(float(r['QV_1']),float(r['QV_2']))))
    T=collections.defaultdict(collections.Counter); BB=collections.Counter(); per=open('edits.tsv','w'); print('region','method','class','n',sep='\t',file=per)
    with ProcessPoolExecutor(48) as p:
        for r,o,b in p.map(region,R.items(),chunksize=1):
            for (m,c),v in o.items(): T[m][c]+=v; print(r,m,c,v,sep='\t',file=per)
            for c,v in b.items(): BB[c]+=v; print(r,'panel',c,v,sep='\t',file=per)
    C=['SNP only','tandem indel only','other indel only','SNP and indel']
    for m,v in [('all panel sequences',BB),*T.items()]:
        n=sum(v[c] for c in C); print(f"{m}: exact {v['exact']}, over 20 edits {v['over 20 edits']}, 1-20 edits {n}: "+', '.join(f"{c} {v[c]} ({100*v[c]/n:.1f}%)" for c in C)+f", closest edit within 300 bp of an end {100*v['within 300 bp of an end']/max(1,v['near']):.1f}%, not in FASTA {v['not in the FASTA']}, QV not reproduced {v['QV not reproduced']}, crossed {v['crossed']}")
