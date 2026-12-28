# The other programs in the sample-regions where SYNG is wrong and its reads miss, and as control where SYNG is right in the same regions. whyreads_others.py JOBS   cmrg-hprc also has Locityper with read alignments only and with read depth only (120-locityper-signals.sh, --skew -0.999 and 0.999).   output: others.pkl (test, region, person -> haplotypes with QV over 33 per program), table on the screen
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor
exec(open(W0+'/where.py').read().split("t=sys.argv[1]")[0].split("import csv,collections,glob,sys")[1])   # score files T and program names nm of where.py
def rd(a):
    t,f=a; o={}
    for r in csv.DictReader(open(f),delimiter='\t'):
        n=nm(r['method'])
        if n in(None,'SYNG') or r['sample'] in OUT or r['true_1'] in('','NA') or r['true_2'] in('','NA') or 'did not finish' in r['status']: continue
        o.setdefault((t,n,r['sample'],r['region']),sum(r['status']=='ok' and r[k] not in('','NA') and float(r[k])>33 for k in('QV_1','QV_2')))
    return o
if __name__=='__main__':
    Q={}
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for o in x.map(rd,[(t,f) for t in TESTS for g in T[t] for f in sorted(glob.glob(g))]): [Q.setdefault(k,v) for k,v in o.items()]
    for n,k in(('Locityper, alignments only','-0.999'),('Locityper, read depth only','0.999')):
        for r in csv.DictReader(open(D+f'new/signals/cmrg-hprc.loc.skew{k}.score.tsv'),delimiter='\t'):
            if not r['status'].startswith('truth_') and r['true_1'] not in('','NA'): Q['cmrg-hprc',n,r['sample'],r['region']]=sum(r[c] not in('','NA') and float(r[c])>33 for c in('QV_1','QV_2'))
    pickle.dump(Q,open(W+'/others.pkl','wb')); print('test\tsample_regions\tn\tprogram\tboth_haplotypes_good\tgood_haplotypes\tno_row')
    for t in TESTS:
        J=sets(t); wrong={k[0] for k,v in J.items() if v[4].startswith('missing')}
        for g,ks in(('SYNG wrong, reads missing',[k for k,v in J.items() if v[4].startswith('missing')]),('SYNG right, same regions',[k for k,v in J.items() if k[0] in wrong and not v[3]])):
            for p in('Locityper','COSIGT','FastGA','wfmash')+(('Locityper, alignments only','Locityper, read depth only') if t=='cmrg-hprc' else ()):
                h=[Q.get((t,p,s,r)) for r,s in ks]; print(t,g,len(ks),p,sum(x==2 for x in h),sum(x or 0 for x in h),sum(x is None for x in h),sep='\t')
