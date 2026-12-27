# what the read depth repairs in Locityper 1.8.2: length of the called pair minus length of the true pair, in the sample-regions where the default weights have more good haplotypes than alignments only (repaired), and the reverse (spoiled)
import csv,collections,statistics as st
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9); D='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'
def ln(n): a,b=n.rsplit(':',1)[1].split('-'); return int(b)-int(a)
def rd(f,p):
    o={}
    for r in csv.DictReader(open(f),delimiter='\t'):
        if r['method'].startswith(p) and not r['status'].startswith('truth_') and r['pred_1'] and r['pred_2']: o[r['sample'],r['region']]=(sum(r[k] not in('','NA') and float(r[k])>33 for k in('QV_1','QV_2')),ln(r['pred_1'])+ln(r['pred_2'])-ln(r['true_1'])-ln(r['true_2']),r['pred_1']==r['pred_2'],{r['pred_1'],r['pred_2']}=={r['true_1'],r['true_2']})
    return o
def one(t):
    a=rd((D if t=='cmrg-hprc' else D+'new/')+f'{t}.loc.1.8.2--hd612981_0.score.tsv','loc.1.8.2'); b=rd(D+f'new/signals/{t}.loc.skew-0.999.score.tsv','loc.skew-0.999'); K=a.keys()&b.keys(); out=[]
    for n,ks,w in(('repaired by the depth, call of alignments only',[k for k in K if a[k][0]>b[k][0]],b),('spoiled by the depth, call of the default',[k for k in K if a[k][0]<b[k][0]],a),('all, call of alignments only',list(K),b),('all, call of the default',list(K),a)):
        d=[w[k][1] for k in ks]; c=collections.Counter('longer' if x>100 else 'shorter' if x<-100 else 'within 100 bases' for x in d); q=sorted(d)
        out.append('\t'.join(map(str,[{'cmrg-hprc':'30X'}.get(t,t[5:]),n,len(ks),c['longer'],c['within 100 bases'],c['shorter'],q[len(q)//4],q[len(q)//2],q[3*len(q)//4],sum(w[k][2] for k in ks)])))
    return out
print('coverage','sample-regions','count','called pair longer by more than 100 bases','within 100 bases','shorter by more than 100 bases','lower quartile, bases','median, bases','upper quartile, bases','same haplotype called twice',sep='\t')
with ProcessPoolExecutor(4) as x: print('\n'.join(y for o in x.map(one,['cmrg-1X','cmrg-2X','cmrg-5X','cmrg-hprc']) for y in o))
