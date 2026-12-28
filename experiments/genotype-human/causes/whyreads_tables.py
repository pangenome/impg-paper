# Compact tables of the split of the missing reads, from sum.TEST.pkl (whyreads_sum.py). whyreads_tables.py DIR   output in DIR, six tables:
# whyreads.split.tsv (shares in % of the missing reads, they add up to 100, 'pooled' = all the missing reads together, 'mean' = every sample-region weighs the same, so that a few long regions do not decide, 'pooled without REGION' = without the region that holds most of the missing reads (SV) or most of the reads that were not recruited (CMRG)),
# whyreads.calls.tsv (largest cause of every sample-region), whyreads.context.tsv (sequence context of the missing reads, in %), whyreads.regions.tsv (the split of every region: class 'reads missing', low and deciding syncmers, gene names of where.tsv),
# whyreads.counts.tsv (calls of SYNG and of the FastGA graph scored again with other counts, from align, control and graph.TEST.pkl) and whyreads.repaired.tsv (which wrong calls become right with them, by region and by largest cause)
from whyreads_common import *; from whyreads_sum import CA,CTX,grp
G=[('person_lacks_the_63_bases',['the person lacks it']),('no_reads',['no reads']),('not_recruited',['not recruited']),('scattered_errors',['subs','indel','clip_short','clip_bad','clip_unknown']),('half_of_the_reads_agree_on_another_base',['agree','on the other haplotype']),('a_fifth_of_the_reads_share_another_base',['shared']),('other_number_of_repeat_copies',['clip_copies']),('DNA_fragment_ends_there',['adapter']),('end_that_fits_nowhere',['clip_good']),('unclear',['unclear'])]
RAW=[('substitutions',['subs']),('insertions_deletions',['indel']),('clipped_end_shifted_by_1_to_5_bases',['clip_short']),('clipped_end_with_bad_bases',['clip_bad']),('clipped_end_without_quality',['clip_unknown'])]
assert sorted(sum((b for a,b in G),[]))==sorted(CA)
TOP={'cmrg':'chr21_43034066_43189189','sv':'chr22_15326560_15928214'}   # CBS, POTEH
CO=[('align','SYNG',['reads with the exact 63 bases, as SYNG','best alignment of every read, any number of differences','best alignment of every read, up to 9 differences','exact bases plus the reads placed there with differences','exact bases plus the reads that are not placed there','exact bases filled up to the expected reads']),('control','SYNG',['-','-','-','control: as many reads as are missing, added to other syncmers of the true pair drawn at random','exact bases plus the reads that the recruitment did not take']),('graph','FastGA graph',['only reads without a difference','best alignment of every read','best and supplementary alignments','hits as in the benchmark, counted here','counts stored by the benchmark'])]   # order of WAYS and WAYG
def counts(d):   # right: both haplotypes with QV over 33, new people: as many as the best pair of the panel
    with open(d+'/whyreads.counts.tsv','w') as w:
        w.write('test\tsample_regions\tn\tprogram\treads_counted\ttrue_pair_first\tcalled_pair_first\tright\n')
        for t in TESTS:
            best=collections.defaultdict(list)
            if t in OWN: [best[r['region'],r['sample']].append(float(r['QV_best'])) for r in csv.DictReader(open(f'{W0}/{t}.best.tsv'),delimiter='\t') if r['status']=='ok']
            for f,p,ways in CO:
                if not os.path.exists(f'{W}/{f}.{t}.pkl'): log('no',f,'of',t); continue
                R=[x for x in pickle.load(open(f'{W}/{f}.{t}.pkl','rb')) if x['status']=='ok']
                for g in('wrong, reads missing','wrong, other cause','right'):
                    z=[x for x in R if grp(x['cls'],x['bad'])==g]
                    for i,y in enumerate(ways):
                        if all(x['first'][i][0] is None for x in z): continue   # not computed in this test
                        w.write('\t'.join(map(str,[t,g,len(z),p,y,sum(bool(x['tie'][i][1]) for x in z),sum(bool(x['tie'][i][0]) for x in z),sum(x['qv'][i] is not None and sum(v>33 for v in x['qv'][i])>=(sum(v>33 for v in best[x['r'],x['s']]) if t in OWN else 2) for x in z)]))+'\n')
def repaired(d):   # wrong sample-regions of the class that become right with other counts, by region and by the largest cause of their missing reads
    ok=lambda q:q is not None and min(q)>33; NM={'chr21_43034066_43189189':'CBS','chr22_15326560_15928214':'POTEH','chr18_77249848_77278080':'GALR1'}; w=open(d+'/whyreads.repaired.tsv','w'); w.write('test\tby\tgroup\tsample_regions\tas_SYNG_counts\twith_the_reads_that_were_not_recruited\tas_many_reads_as_are_missing_on_other_syncmers\tfilled_up\tbest_alignment_of_every_read\n')
    for t in TESTS[:4]:
        A,C,S=({(x['r'],x['s']):x for x in pickle.load(open(f'{W}/{f}.{t}.pkl','rb')) if x['status']=='ok'} for f in('align','control','sum')); c=collections.defaultdict(lambda:np.zeros(6,int))
        for k,x in A.items():
            if not x['cls'].startswith('missing'): continue
            big=max((sum(S[k]['Xd'][CA.index(b)] for b in c_),a) for a,c_ in G)[1] if S[k]['nlowdec'] else 'no low and deciding syncmer'; v=np.array([1,ok(x['qv'][0]),ok(C[k]['qv'][4]),ok(C[k]['qv'][3]),ok(x['qv'][5]),ok(x['qv'][1])],int)
            for g in(('all','all'),('region',NM.get(k[0],'other regions')),('largest cause',big)): c[g]+=v
        [w.write('\t'.join(map(str,(t,*g,*v)))+'\n') for g,v in sorted(c.items())]
if __name__=='__main__':
    d=sys.argv[1]; os.makedirs(d,exist_ok=True); A=open(d+'/whyreads.split.tsv','w'); B=open(d+'/whyreads.calls.tsv','w'); C=open(d+'/whyreads.context.tsv','w'); C.write('\t'.join(['test','sample_regions','syncmers','weight','n_sample_regions',*(c.replace(' ','_') for c in CTX)])+'\n'); A.write('\t'.join(['test','sample_regions','syncmers','weight','n_sample_regions','n_low_syncmers','missing_reads','missing_by_chance',*(a for a,b in G),'sum',*('errors_'+a for a,b in RAW),'placed_of_expected','exact_of_expected','up_to_4_differences_of_expected','up_to_9_differences_of_expected'])+'\n'); B.write('\t'.join(['test','sample_regions','n_sample_regions',*(a for a,b in G),'no_deciding_low_syncmer'])+'\n')
    for t in TESTS:
        if not os.path.exists(f'{W}/sum.{t}.pkl'): log('no sum of',t); continue
        R=[x for x in pickle.load(open(f'{W}/sum.{t}.pkl','rb')) if x['status']=='ok']
        for g in('wrong, reads missing','wrong, other cause','right'):
            z=[x for x in R if grp(x['cls'],x['bad'])==g]; top=TOP[t.split('-')[0]]
            for nm,e in(('low and deciding','d'),('all low','')):
                for wn,z_ in(('pooled',z),(f'pooled without {top}',[x for x in z if x['r']!=top])):
                    q=lambda c:sum(x[c] for x in z_); X=q('X'+e); T=X.sum(); f=lambda b:100*sum(X[CA.index(c)] for c in b)/T; A.write('\t'.join(map(str,[t,g,nm,wn,len(z_),q('nlow'+('dec' if e else '')),round(T),round(q('chance'+e)),*(f'{f(b):.1f}' for a,b in G),f'{sum(f(b) for a,b in G):.1f}',*(f'{f(b):.1f}' for a,b in RAW),*(f'{y/q("P"+e):.3f}' for y in(q('S'+e),q('Xe'+e),q('Xe'+e)+q('le4'+e),q('Xe'+e)+q('le9'+e)))]))+'\n'); Z=q('XC'+e).sum(0); C.write('\t'.join(map(str,[t,g,nm,wn,len(z_),*(f'{100*y/Z.sum():.1f}' for y in Z)]))+'\n')
                y=[x['X'+e]/x['X'+e].sum() for x in z if x['X'+e].sum()>0]; Y=np.mean(y,0); f=lambda b:100*sum(Y[CA.index(c)] for c in b); v=[x for x in z if x['nlow'+('dec' if e else '')]>0]; r=lambda *c:np.mean([sum(x[k+e] for k in c)/x['P'+e] for x in v]); A.write('\t'.join(map(str,[t,g,nm,'mean',len(y),'-','-','-',*(f'{f(b):.1f}' for a,b in G),f'{sum(f(b) for a,b in G):.1f}',*(f'{f(b):.1f}' for a,b in RAW),*(f'{x:.3f}' for x in(r('S'),r('Xe'),r('Xe','le4'),r('Xe','le9')))]))+'\n')
            c=collections.Counter(int(np.argmax([sum(x['Xd'][CA.index(y)] for y in b) for a,b in G])) if x['Xd'].sum()>0 else -1 for x in z); B.write('\t'.join(map(str,[t,g,len(z),*(c[i] for i in range(len(G))),c[-1]]))+'\n')
    gene={r['region']:r['gene'] for r in csv.DictReader(open(W+'/where.tsv'),delimiter='\t')}
    with open(d+'/whyreads.regions.tsv','w') as w:
        w.write('\t'.join(['test','region','gene','sample_regions','wrong_reads_missing','low_syncmers','missing_reads',*(a for a,b in G),'in_tandem_repeats'])+'\n')
        for t in TESTS:
            if not os.path.exists(f'{W}/sum.{t}.pkl'): continue
            Z=collections.defaultdict(list); [Z[x['r']].append(x) for x in pickle.load(open(f'{W}/sum.{t}.pkl','rb')) if x['status']=='ok']; o=[]
            for r,v in Z.items():
                z=[x for x in v if x['cls'].startswith('missing')]; X=sum((x['Xd'] for x in z),np.zeros(len(CA))); T=X.sum()
                if z: o.append((-T,'\t'.join(map(str,[t,r,gene[r],len(v),len(z),sum(x['nlowdec'] for x in z),round(T),*(f"{100*sum(X[CA.index(c)] for c in b)/max(T,1e-9):.1f}" for a,b in G),f"{100*sum(x['XCd'][:,0].sum() for x in z)/max(T,1e-9):.1f}"]))))
            [w.write(l+'\n') for _,l in sorted(o)]
    A.close(); B.close(); C.close(); counts(d); repaired(d); log('tables in',d)
