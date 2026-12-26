# wrong against right sample-regions: part of the expected reads on what tells the true haplotypes apart from the most similar other haplotype (near.*.tsv)
import collections,statistics as st
done={tuple(l.split()[:2]) for l in open('go-near.log') if l.split()[0] in('FastGA','wfmash','SYNG')}; S=collections.defaultdict(list)
for al,p in done:
    for l in open(f'near.{al}.{p}.tsv'):
        x=l.rstrip('\n').split('\t'); t,bad,k,v=(p,x[2],x[3],x[4:]) if al=='SYNG' else (x[0],x[3],x[4],x[5:])
        w='wrong' if bad=='True' else 'right'; r=float(v[0])/float(v[1]) if v and float(v[1])>0 else None
        for c in(w,f'{w}, masked') if k=='masked' and w=='wrong' else (w,f'{w}, called = true') if k=='same' and w=='right' else (w,): S[al,t,c].append(r)
print('program\ttest\tcalls\tn\tno_contrast\tmedian\tunder_0.5\tpct\tq10\tq90')
for k,v in sorted(S.items()):
    a=[x for x in v if x is not None]; q=st.quantiles(a,n=10) if len(a)>9 else [0]*9
    if a: print(*k,len(v),len(v)-len(a),f'{st.median(a):.2f}',sum(x<.5 for x in a),f'{100*sum(x<.5 for x in a)/len(a):.1f}',f'{q[0]:.2f}',f'{q[-1]:.2f}',sep='\t')
