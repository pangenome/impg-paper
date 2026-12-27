# One table for the nine tests: the tables of 99-sv-tables.py and 107-new-tables.py on lambda01, plus the SYNG runs of the impg branch 5fac78a. no_call counts sample-regions. HG00514 is out of the HGSVC tests (119-without-hg00514.sh).
# Classes of the COSIGT paper (its Fig. 2b and 2c), counted here from the score files: haplotypes with QV up to 17, 17 to 23, 23 to 33 (above 33: high_qv), and for new people sample-regions
# with a QVfrac (called QVs / QVs of the best pair, 2 decimals) up to 0.2, 0.4, 0.6, 0.8 (above 0.8: qvfrac_over_0.8). NA: published calls. Method best.pair: the two panel sequences closest to the true ones (106-new-best.py).
# Usage: ssh lambda01 python3 -I - < 111-tests-table.py > tables/tests.accuracy.tsv
import csv, re, sys
from concurrent.futures import ProcessPoolExecutor
D='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'
F=[('cmrg-hprc',38,'cmrg-hprc'),('cmrg-hgsvc',63,'cmrg-hgsvc'),('sv-hgsvc',63,'sv-hgsvc'),('sv-hprc',38,'sv-hprc'),('cmrg-1X',38,'new/cmrg-1X'),('cmrg-2X',38,'new/cmrg-2X'),('cmrg-5X',38,'new/cmrg-5X'),('cmrg-new',0,'new/cmrg-new'),('sv-new',0,'new/sv-new'),('cmrg-hgsvc',63,'new/un64/cmrg-hgsvc'),('sv-hgsvc',63,'new/un64/sv-hgsvc'),('cmrg-new',0,'new/unassigned/tables')]
H='test people method sample_regions haplotypes no_call high_qv high_qv_percent best_high_qv qvfrac_over_0.8 qvfrac_percent median_qv_lost'.split()
HQ=['qv_to_17','qv_17_23','qv_23_33']; HF=['qvfrac_to_0.2','qvfrac_0.2_0.4','qvfrac_0.4_0.6','qvfrac_0.6_0.8']
REL={'cmrg-new':{'HG01891','HG03453'},'sv-new':{'HG00731','HG00732','HG01890','HG03452'}}   # relatives in the panel
def files(t,f,un):   # score files of one test, each with the programs that it holds (a file has NO_CALL rows for the others)
    if un: return [(f'{f.rsplit("/",1)[0]}/{t}.syng.score.tsv',['impg.syng'])]
    P={'cosigt':'cosigt','fastga':'impg.fastga','wfmash':'impg.wfmash','syng':'impg.syng'}; one={'cmrg-hprc':'r38.score.tsv','sv-hgsvc':'sv.complete.score.tsv'}.get(t)
    return ([(one,P.values())] if one else [(f'{f}.{x}.score.tsv',[m]) for x,m in P.items()])+[(f'{f}.loc.{v}.score.tsv',['locityper-'+v.split('--')[0]]) for v in ('1.2.0--ha6fb395_0','1.8.2--hd612981_0')]
def name(m):
    if m=='cosigt.fair': return 'cosigt'
    x=re.fullmatch(r'graph\.(?:r38|sv|x)\.(fastga|wfmash)|loc\.([\d.]+)--\w+|(syng)\.(?:r38|sv|x)',m)
    return x and ('impg.'+(x[1] or x[3]) if x[1] or x[3] else 'locityper-'+x[2])
def classes(job):
    t,f,un=job; B={}; C={}
    if t in REL:
        for r in csv.DictReader(open(f'{D}new/{t}.best.tsv'),delimiter='\t'):
            if r['status']=='ok': B.setdefault((r['sample'],r['region']),[]).append(float(r['QV_best']))
        for rel in (set(),REL[t]):
            q=[x for k,v in B.items() if k[0] not in rel for x in v]; h=[sum(a<x<=b for x in q) for a,b in ((-1e9,17),(17,23),(23,33),(33,1e9))]
            C['best.pair',bool(rel)]=dict(zip(HQ+['hi'],h),n=len(q)//2,no=0,top=0,people=len({k[0] for k in B}-rel))
    for p,own in files(t,f,un):
        for r in csv.DictReader(open(D+p),delimiter='\t'):
            m=name(r['method'])
            if m not in own or r['status'].startswith('truth_') or r['status']=='not_in_published_table': continue
            q=(float(r['QV_1']),float(r['QV_2'])) if r['status']=='ok' else None
            if q is None and not r['status'].startswith('NO_CALL'): raise SystemExit(f'{p}: {r["status"]}')
            for rel in (set(),REL[t]) if t in REL else (set(),):
                if r['sample'] in rel: continue
                c=C.setdefault((m,bool(rel) or t not in REL),dict(n=0,no=0,hi=0,top=0,**{h:0 for h in HQ+HF})); c['n']+=1
                if q is None: c['no']+=1
                for x in q or (): c['hi' if x>33 else HQ[2] if x>23 else HQ[1] if x>17 else HQ[0]]+=1
                if B:
                    y=round(sum(q or (0,))/sum(B[r['sample'],r['region']]),2); c['top' if y>.8 else HF[3] if y>.6 else HF[2] if y>.4 else HF[1] if y>.2 else HF[0]]+=1
    return C
if __name__=='__main__':
    un=lambda f: '/' in f and 'un' in f.split('/')[-2]
    with ProcessPoolExecutor(12) as ex: CL=list(ex.map(classes,[(t,f,un(f)) for t,_,f in F]))
    print(*H,*HQ,*HF,sep='\t'); seen=set()
    for (t,n,f),C in zip(F,CL):
        rows=list(csv.DictReader(open(D+f+('.tsv' if f.endswith('tables') else '.tables.tsv')),delimiter='\t')); few=min(int(r.get('people') or 0) for r in rows)
        for r in rows:
            if un(f) and r['method']!='impg.syng': continue
            c=C.get((r['method'],t not in REL or int(r['people'])==few))
            if (c is None)!=r['method'].endswith('.published'): raise SystemExit(f'{t} {r["method"]}: no score file, or a published row with one')
            if c:   # the tables of lambda01 and this count agree
                a=(c['n'],c['no'],c['hi'],str(c['top'])); b=(int(r['sample_regions']),int(r['no_call']),int(r['high_qv']),r.get('qvfrac_over_0.8','0'))
                if a!=b or c['hi']+sum(c[h] for h in HQ)+2*c['no']!=int(r['haplotypes']) or (t in REL and c['top']+sum(c[h] for h in HF)!=c['n']): raise SystemExit(f'{t} {r["method"]}: {a} against {b}, {c}')
                r.update({h:c[h] for h in HQ+(HF if t in REL else [])})
            r['test']=t; r.setdefault('people',n); r['method']+='.5fac78a' if un(f) else ''
            k=(t,str(r['people']),r['method']); assert k not in seen,k; seen.add(k); print(*[r[h] if r.get(h) not in (None,'') else 'NA' for h in H+HQ+HF],sep='\t')
        for (m,few),c in C.items():   # the limit of the panel, with the same sample-regions as the programs
            if m!='best.pair' or un(f): continue
            r=next(r for r in rows if int(r['people'])==c['people']); n=int(r['haplotypes'])
            if 2*c['n']!=n or c['hi']!=int(r['best_high_qv']) or c['hi']+sum(c[h] for h in HQ)!=n: raise SystemExit(f'{t} best pair: {c} against {r}')
            seen.add((t,c['people'],m)); print(t,c['people'],m,c['n'],n,0,c['hi'],f"{100*c['hi']/n:.2f}",c['hi'],*['NA']*3,*[c[h] for h in HQ],*['NA']*4,sep='\t')
    print(f'{len(seen)} rows, classes counted from the score files',file=sys.stderr)
