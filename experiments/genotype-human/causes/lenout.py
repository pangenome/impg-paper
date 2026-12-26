# panel sequences much longer or shorter than the others of their region: how many, are they in COSIGT's graphs, and how many wrong calls name them
import csv,collections,glob,sys,gzip,os,statistics as st
exec(open('where.py').read().split("t=sys.argv[1]")[0]); t,al0=sys.argv[1:3]; M='/moosefs/guarracino/impg-paper/genotype-human-new/'
G=M+{'cmrg-hgsvc':'cmrg-new','cmrg-new':'cmrg-new','cmrg-hprc':'cmrg-hprc','sv-hprc':'sv-new','sv-new':'sv-new'}[t]+'/graphs'
ln=lambda n:(lambda x:int(x[1])-int(x[0]))(n.split('(')[0].rsplit(':',1)[1].split('-'))
L={}; med={}; dif=collections.Counter()
from concurrent.futures import ProcessPoolExecutor
def names(r): return r,{l[1:].split()[0] for l in open(f'{G}/impgd/{r}/paths.fa') if l[0]=='>'}
for r,a in ProcessPoolExecutor(24).map(names,[r for r in os.listdir(G+'/impgd') if os.path.exists(f'{G}/impgd/{r}/paths.fa')]):
    f=f'{G}/cosigt/{r}/{r}.fasta.gz.fai'; b={l.split('\t',1)[0] for l in open(f)} if os.path.exists(f) else set(); dif['regions without a COSIGT list']+=not b
    m=st.median(ln(x) for x in a); med[r]=m; k=lambda n:n.split('(')[0].rsplit(':',1)[0]; bb=collections.Counter(k(x) for x in b if ':' in x)
    for x in a: L[r,x]=(ln(x)/m,k(x) in bb); dif['impg sequences']+=1; dif['not in COSIGT']+=k(x) not in bb
    dif['COSIGT sequences']+=sum(bb.values())
print(t,dict(dif)); big={k:v for k,v in L.items() if v[0]>2 or v[0]<.5}; print('sequences over 2x or under half of the median',len(big),'in',len({r for r,_ in big}),'regions, in COSIGT',sum(v[1] for v in big.values()))
C=collections.defaultdict(collections.Counter); W=collections.Counter(); done=set(); X=collections.Counter()
for g in T[t]:
    for f in sorted(glob.glob(g)):
        for r in csv.DictReader(open(f),delimiter='\t'):
            n=nm(r['method']); k=(n,r['sample'],r['region'])
            if not n or r['sample'] in rel.get(t,()) or k in done or r['status']!='ok': continue
            done.add(k)
            for i in '12':
                if r['QV_'+i] in('','NA') or r['pred_'+i] in('','NA'): continue
                bad=float(r['QV_'+i])<=33; q=ln(r['pred_'+i])/med[r['region']]; c='over 2x' if q>2 else 'under half' if q<.5 else '1.2-2x' if q>1.2 else '0.5-0.8x' if q<.8 else 'within 20%'
                C[n][c,bad]+=1
                if bad and c in('over 2x','under half'): X[n,r['gene'],r['pred_'+i].split('(')[0]]+=1
for n,c in C.items(): print(n,{k:f"{c[k,True]} wrong of {c[k,True]+c[k,False]}" for k in('over 2x','1.2-2x','within 20%','0.5-0.8x','under half')})
for k,v in X.most_common(12): print(v,*k,'in COSIGT' if any(kk[1]==k[2] and vv[1] for kk,vv in L.items()) else 'NOT in COSIGT')
