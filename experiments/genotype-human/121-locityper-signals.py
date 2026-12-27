# Haplotypes with QV > 33 of Locityper with the default weights, with read alignments only and with read depth only (120-locityper-signals.sh), by region length
# Usage: ssh lambda01 python3 -I - < 121-locityper-signals.py > causes/results/locityper-signals.txt
import csv,collections
D='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'; V='loc.1.8.2--hd612981_0'
C=[('all',0,1e9),('under 12 kb',0,12e3),('12 to 50 kb',12e3,50e3),('50 kb or more',50e3,1e9)]
print('test','run',*[f'{c[0]}: good, haplotypes, percent' for c in C],'own pair called','people with more and with fewer good haplotypes than with the default weights',sep='\t')
for t in ('cmrg-1X','cmrg-2X','cmrg-5X','cmrg-hprc'):
    for name,m,f in (('default',V,('' if t=='cmrg-hprc' else 'new/')+f'{t}.{V}'),('alignments only','loc.skew-0.999',f'new/signals/{t}.loc.skew-0.999'),('depth only','loc.skew0.999',f'new/signals/{t}.loc.skew0.999')):
        n=collections.Counter(); g=collections.Counter(); own=seen=0; per=collections.Counter()
        for r in csv.DictReader(open(D+f+'.score.tsv'),delimiter='\t'):
            if r['method']!=m or r['status'].startswith('truth_'): continue
            seen+=1; s,e=map(int,r['region'].split('_')[-2:]); q=sum(r[x] not in ('','NA') and float(r[x])>33 for x in ('QV_1','QV_2'))
            per[r['sample']]+=q; own+=sorted((r['pred_1'],r['pred_2']))==sorted((r['true_1'],r['true_2']))
            for k,a,b in C:
                if a<=e-s<b: n[k]+=2; g[k]+=q
        if name=='default': base=per
        assert len(per)==38 and seen==12324 and n['all']==24648,(t,m,seen,n)
        print(t,name,*[f'{g[c[0]]:,} of {n[c[0]]:,} ({100*g[c[0]]/n[c[0]]:.2f}%)' for c in C],own,f'{sum(per[s]>base[s] for s in base)} and {sum(per[s]<base[s] for s in base)}',sep='\t',flush=True)
