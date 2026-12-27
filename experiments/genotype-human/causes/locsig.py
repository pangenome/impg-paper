# where Locityper 1.8.2 is ahead of impg (FastGA, wfmash, SYNG at 30X), how many haplotypes (QV > 33) it keeps with read alignments only and with read depth only (120-locityper-signals.sh), by cause of the wrong impg call (mx.*.tsv, classes of mxsum.py)
# ahead = haplotypes that Locityper has right and impg not, behind = the reverse, over the 12,324 scored sample-regions of 38 people
import csv,collections,glob
csv.field_size_limit(10**9); exec(open('where.py').read().split("t=sys.argv[1]")[0]); TS=['cmrg-1X','cmrg-2X','cmrg-5X','cmrg-hprc']; C={}
for f in glob.glob('mx.*.tsv'):
    al=f.split('.')[1]
    for l in open(f):
        x=l.rstrip('\n').split('\t')
        if al=='SYNG': C[al,'cmrg-hprc',x[1],x[0]]=x[3]
        else: C[al,x[0],x[2],x[1]]=x[3]
def rd(f,pick):
    o={}
    for r in csv.DictReader(open(f),delimiter='\t'):
        if pick(r['method']) and not r['status'].startswith('truth_') and r['true_1'] not in('','NA'): o[r['sample'],r['region']]=sum(r[k] not in('','NA') and float(r[k])>33 for k in('QV_1','QV_2'))
    return o
from concurrent.futures import ProcessPoolExecutor
print('coverage','impg','Locityper run','ahead, all','of which the mask hides the true pair','of which another cause','behind','net',sep='\t')
def one(t):
    I={}; out=[]
    for g in T[t]:
        for f in sorted(glob.glob(g)):
            for n in('FastGA','wfmash','SYNG'): 
                if n not in I or not I[n]: I[n]=rd(f,lambda m:nm(m)==n)
    L={'default weights':rd((D if t=='cmrg-hprc' else D+'new/')+f'{t}.loc.1.8.2--hd612981_0.score.tsv',lambda m:m.startswith('loc.1.8.2'))}
    for k,s in(('alignments only','-0.999'),('depth only','0.999')): L[k]=rd(D+f'new/signals/{t}.loc.skew{s}.score.tsv',lambda m:True)
    for n in('FastGA','wfmash','SYNG'):
        if n=='SYNG' and t!='cmrg-hprc': continue
        for k,v in L.items():
            assert len(I[n])==len(v)==12324 and I[n].keys()==v.keys(),(t,n,k,len(I[n]),len(v))
            a=collections.Counter(); b=0
            for x in v:
                d=v[x]-I[n][x]; b+=max(0,-d)
                if d>0: a[{'masked':'m'}.get(C.get((n,t)+x),'o')]+=d
            out.append('\t'.join([{'cmrg-hprc':'30X'}.get(t,t[5:]),n,k,f"{a['m']+a['o']:,}",f"{a['m']:,}",f"{a['o']:,}",f'{b:,}',f"{a['m']+a['o']-b:+,}"]))
    return out
with ProcessPoolExecutor(4) as x: print('\n'.join(y for o in x.map(one,TS) for y in o))
