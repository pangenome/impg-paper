# One table for the nine tests: the tables of 99-sv-tables.py and 107-new-tables.py on lambda01, plus the SYNG runs of the impg branch 5fac78a. no_call counts sample-regions. HG00514 is out of the HGSVC tests (119-without-hg00514.sh).
# Usage: ssh lambda01 python3 -I - < 111-tests-table.py > tables/tests.accuracy.tsv
import csv
D='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'
F=[('cmrg-hprc',38,'cmrg-hprc'),('cmrg-hgsvc',63,'cmrg-hgsvc'),('sv-hgsvc',63,'sv-hgsvc'),('sv-hprc',38,'sv-hprc'),('cmrg-1X',38,'new/cmrg-1X'),('cmrg-2X',38,'new/cmrg-2X'),('cmrg-5X',38,'new/cmrg-5X'),('cmrg-new',0,'new/cmrg-new'),('sv-new',0,'new/sv-new'),('cmrg-hgsvc',63,'new/un64/cmrg-hgsvc'),('sv-hgsvc',63,'new/un64/sv-hgsvc'),('cmrg-new',0,'new/unassigned/tables')]
H='test people method sample_regions haplotypes no_call high_qv high_qv_percent best_high_qv qvfrac_over_0.8 qvfrac_percent median_qv_lost'.split(); print(*H,sep='\t'); seen=set()
for t,n,f in F:
    un='un' in f.split('/')[-2] if '/' in f else False
    for r in csv.DictReader(open(D+f+('.tsv' if f.endswith('tables') else '.tables.tsv')),delimiter='\t'):
        if un and r['method']!='impg.syng': continue
        r['test']=t; r.setdefault('people',n); r['method']+='.5fac78a' if un else ''
        k=(t,str(r['people']),r['method']); assert k not in seen,k; seen.add(k); print(*[r.get(h) or 'NA' for h in H],sep='\t')
