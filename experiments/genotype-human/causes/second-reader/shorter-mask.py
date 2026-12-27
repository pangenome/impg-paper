# share of syncmers left out of the cosine per region and length, from the logs of 117-mask-length.sh, against the change of good haplotypes
import csv,collections,glob,re,statistics as st
import numpy as np
from scipy.stats import mannwhitneyu,spearmanr,rankdata,wilcoxon
csv.field_size_limit(10**9); M='/moosefs/guarracino/impg-paper/genotype-human-syng-length/'
N=collections.defaultdict(dict); dup=0
for K in(63,41,31):
    for m in('keep','mask'):
        for f in sorted(glob.glob(f'{M}mask/{K}/chr*.{m}.log')):
            for l in open(f):
                if 'syncmer node weight' not in l: continue
                x=re.search(r'\] \S*?#?(chr\w+):(\d+)-(\d+): syncmer node weight sqrt-idf over (\d+) candidates, (\d+) nodes, (\d+) on every',l); r='_'.join(x.group(1,2,3)); dup+=(K,m) in N[r]; N[r][K,m]=tuple(int(y) for y in x.group(4,5,6))
print('regions',len(N),'complete',sum(len(v)==6 for v in N.values()),'read twice',dup)
D={}; gene={}
for K in(63,41,31):
    d=collections.defaultdict(list)
    for r in csv.DictReader(open(f'{M}{K}.score.tsv'),delimiter='\t'):
        if r['method']=='syng.x' and not r['status'].startswith('truth_'): d[r['region']].append(sum(float(r[q])>33 for q in('QV_1','QV_2'))); gene[r['region']]=r['gene']
    D[K]=d
R=sorted(D[63]); print('regions in the scores',len(R),'missing in the logs',[r for r in R if len(N.get(r,{}))<6])
sh=lambda r,K:1-N[r][K,'mask'][1]/N[r][K,'keep'][1]
for K in(63,41,31): s=[sh(r,K) for r in R]; print(K,'left out, median of the regions',f'{100*st.median(s):.2f}% mean {100*st.mean(s):.2f}%','of all syncmers',f"{100*sum(N[r][K,'keep'][1]-N[r][K,'mask'][1] for r in R)/sum(N[r][K,'keep'][1] for r in R):.2f}%",'candidates differ between keep and mask',sum(N[r][K,'mask'][0]!=N[r][K,'keep'][0] for r in R))
for K in(41,31):
    d={r:sum(D[K][r])-sum(D[63][r]) for r in R}; inc={r:sh(r,K)-sh(r,63) for r in R}; g={'down':[r for r in R if d[r]<0],'same':[r for r in R if d[r]==0],'up':[r for r in R if d[r]>0]}
    print('==',K,{k:(len(v),sum(d[r] for r in v),f'increase median {100*st.median(inc[r] for r in v):.2f} points, share at 63 median {100*st.median(sh(r,63) for r in v):.2f}%') for k,v in g.items()})
    def au(a,b,f): x=[f(r) for r in a]; y=[f(r) for r in b]; u=mannwhitneyu(x,y,alternative='two-sided'); return f'rank {u.statistic/(len(x)*len(y)):.3f} p {u.pvalue:.4f}'
    print('   increase: down against same',au(g['down'],g['same'],inc.get),'| up against same',au(g['up'],g['same'],inc.get),'| down against up',au(g['down'],g['up'],inc.get),'| changed (down or up) against same',au(g['down']+g['up'],g['same'],inc.get))
    print('   share at 63: down against same',au(g['down'],g['same'],lambda r:sh(r,63)),'| up against same',au(g['up'],g['same'],lambda r:sh(r,63)),'| down against up',au(g['down'],g['up'],lambda r:sh(r,63)))
    print('   share at',K,': down against same',au(g['down'],g['same'],lambda r:sh(r,K)),'| down against up',au(g['down'],g['up'],lambda r:sh(r,K)))
    L={r:int(r.split('_')[2])-int(r.split('_')[1]) for r in R}; print('   region length: down against same',au(g['down'],g['same'],L.get),'medians',st.median(L[r] for r in g['down']),st.median(L[r] for r in g['same']),'| good haplotypes at 63 of 10: down',st.mean(sum(D[63][r])/len(D[63][r])/2 for r in g['down']),'same',st.mean(sum(D[63][r])/len(D[63][r])/2 for r in g['same']))
    print('   Spearman of the change (all regions) with the increase',[round(float(x),4) for x in spearmanr([d[r] for r in R],[inc[r] for r in R])],'with the share at 63',[round(float(x),4) for x in spearmanr([d[r] for r in R],[sh(r,63) for r in R])],'increase with length',[round(float(x),4) for x in spearmanr([inc[r] for r in R],[L[r] for r in R])])
    # partial Spearman of loss with increase, given length and share at 63
    X=np.column_stack([rankdata([inc[r] for r in R]),rankdata([L[r] for r in R]),rankdata([sh(r,63) for r in R])]); y=rankdata([d[r] for r in R]); 
    def res(v,Z): Z=np.column_stack([np.ones(len(v)),Z]); return v-Z@np.linalg.lstsq(Z,v,rcond=None)[0]
    from scipy.stats import pearsonr
    print('   partial (rank) correlation of the change with the increase given length',[round(float(x),4) for x in pearsonr(res(X[:,0],X[:,1:2]),res(y,X[:,1:2]))],'given length and share at 63',[round(float(x),4) for x in pearsonr(res(X[:,0],X[:,1:]),res(y,X[:,1:]))])
    # stratified: only regions where 63 had all haplotypes right
    al=[r for r in R if sum(D[63][r])==2*len(D[63][r])]; a=[r for r in al if d[r]<0]; b=[r for r in al if d[r]==0]; print('   only regions all right with 63:',len(al),'down',len(a),'same',len(b),au(a,b,inc.get))
    q=sorted(R,key=inc.get); n=len(q)//4; print('   quarters of the increase: change of haplotypes',[(f'{100*inc[x[0]]:.1f} to {100*inc[x[-1]]:.1f}',sum(d[r] for r in x),'down',sum(d[r]<0 for r in x),'up',sum(d[r]>0 for r in x)) for x in(q[:n],q[n:2*n],q[2*n:3*n],q[3*n:])])
