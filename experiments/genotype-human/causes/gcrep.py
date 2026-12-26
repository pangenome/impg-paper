# is the loss of SYNG in regions with repeats and GC a chance result? region is the unit. Rank correlation, permutation of the class label, and a linear model with length; FastGA and COSIGT as contrast
import csv,collections,glob,sys
import numpy as np
from scipy import stats
src=open('where.py').read().split("t=sys.argv[1]")[0]; exec(src)
F={x:{r['region']:r for r in csv.DictReader(open(f'feat.{x}.tsv'),delimiter='\t')} for x in('hgsvc.cmrg','hprc.sv')}; rng=np.random.default_rng(1)
def rates(t):
    S=collections.defaultdict(collections.Counter); N=collections.Counter(); done=set()
    for g in T[t]:
        for f in sorted(glob.glob(g)):
            for r in csv.DictReader(open(f),delimiter='\t'):
                n=nm(r['method']); k=(n,r['sample'],r['region'])
                if not n or k in done or r['sample'] in rel.get(t,()) or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
                done.add(k); S[n][r['region']]+=sum(r['QV_'+i] not in('','NA') and float(r['QV_'+i])>33 for i in '12') if r['status']=='ok' else 0
                if n=='COSIGT': N[r['region']]+=2
    return S,N
for t in sys.argv[1:]:
    S,N=rates(t); f=F['hprc.sv' if t[:2]=='sv' else 'hgsvc.cmrg']; R=sorted(N); n=np.array([N[r] for r in R]); X={k:np.array([float(f[r][k]) for r in R]) for k in('repeated31','gc_max500','length','len_sd')}
    both=(X['repeated31']>=.01)&(X['gc_max500']>=.7); Z=np.c_[np.ones(len(R)),[stats.zscore(v) for v in (stats.rankdata(X['repeated31']),stats.rankdata(X['gc_max500']),np.log10(X['length']),stats.rankdata(X['len_sd']))]] if 0 else np.column_stack([np.ones(len(R))]+[stats.zscore(v) for v in (stats.rankdata(X['repeated31']),stats.rankdata(X['gc_max500']),np.log10(X['length']))])
    print('##',t,'regions',len(R),'with both',both.sum())
    for m in('SYNG','FastGA','wfmash','COSIGT'):
        d=np.array([S['Locityper'][r]-S[m][r] for r in R])/n; s=lambda k:stats.spearmanr(X[k],d); D=d[both].mean()-d[~both].mean(); P=[(lambda b:d[b].mean()-d[~b].mean())(rng.permutation(both)) for _ in range(10000)]
        nz=np.sort(d*n)[::-1]; b,res,_,_=np.linalg.lstsq(Z,d,rcond=None); df=len(R)-Z.shape[1]; se=np.sqrt(np.diag(np.linalg.inv(Z.T@Z))*((d-Z@b)**2).sum()/df); p=2*stats.t.sf(abs(b/se),df)
        print(f"{m} behind Locityper: with both {100*d[both].mean():.2f}% of the haplotypes, others {100*d[~both].mean():.2f}%, permutation p {np.mean(np.abs(P)>=abs(D)):.4f} | Spearman repeats {s('repeated31')[0]:.2f} (p {s('repeated31')[1]:.1g}), GC {s('gc_max500')[0]:.2f} ({s('gc_max500')[1]:.1g}), length {s('length')[0]:.2f} ({s('length')[1]:.1g}) | together, points per sd: repeats {100*b[1]:.2f} (p {p[1]:.1g}), GC {100*b[2]:.2f} ({p[2]:.1g}), length {100*b[3]:.2f} ({p[3]:.1g}) | without the 10 worst regions: both {100*np.mean([x for x,y,z in zip(d,both,d*n) if y and z<nz[9]]):.2f}% others {100*np.mean([x for x,y,z in zip(d,both,d*n) if not y and z<nz[9]]):.2f}%")
