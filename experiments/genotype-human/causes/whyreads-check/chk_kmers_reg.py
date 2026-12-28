# Shares of the missing reads from the k-mers, region by region, then summed with the missing reads of every region as weight (POTEH has few k-mers of its own, so a plain sum gives it too little weight). chk_kmers_reg.py
# exact lost = exact 63 bases in the whole read set that the recruitment did not take. in no read = 1 - share of the expected reads in the whole read set at 0 bases (at most). People: also the shares per sample-region at 21 bases.
from chk_common import *
NAME={'chr21_43034066_43189189':'CBS','chr22_15326560_15928214':'POTEH'}; R=[o for f in sorted(os.listdir(O+'/kmers')) if f.endswith('.pkl') for o in pickle.load(open(f'{O}/kmers/{f}','rb'))]
for t in P4:
    for g in('reads missing','right'):
        A=collections.defaultdict(lambda:np.zeros(11)); 
        for o in R:
            if o['t']!=t or o['g']!=g: continue
            m=o['low']&o['dec']
            if not m.any(): continue
            e=o['e']*o['k']; h=m&np.isfinite(o['F']).all(0)&np.isfinite(o['R']).all(0); v=np.zeros(11); v[0]=(e-o['N'])[m].sum(); v[1]=e[h].sum()
            for i,(k,j) in enumerate((('F',0),('F',1),('F',4),('R',0),('R',1),('R',4))): v[2+i]=(e*np.nan_to_num(o[k][j]))[h].sum()
            v[8]=m.sum(); v[9]=e[m].sum(); v[10]=1; A[o['r']]+=v
        S=collections.defaultdict(lambda:np.zeros(6)); M=sum(v[0] for v in A.values()); no=0
        for r,v in A.items():
            if v[1]<=0 or v[2]<=0 or v[5]<=0: no+=v[0]; continue
            f=v[2:8]/v[1]; z=lambda a,b:min(1.,a*(a/b)**2.1) if b>0 else min(1.,a); w0=max(z(f[0],f[1]),f[2]); r0=min(w0,max(z(f[3],f[4]),f[5])); d=max(1e-9,1-f[5]); x=v[0]*np.array([(1-w0)/d,(w0-r0)/d,(r0-f[5])/d,max(0,f[2]-f[5])/d,1,0]); x[5]=v[8]
            for k in('all',NAME.get(r,'other regions')): S[k]+=x
        for k,x in sorted(S.items()): print(f'{t} {g} | {k}: missing {x[4]:.0f} ({100*x[4]/M:.1f}% of all) | in no read at most {100*x[0]/x[4]:.1f}%, not recruited {100*x[1]/x[4]:.1f}%, recruited with differences {100*x[2]/x[4]:.1f}% | exact 63 bases in the whole read set but not recruited {100*x[3]/x[4]:.1f}%'+(f' | of all the not recruited {100*x[1]/S["all"][1]:.1f}%, of all the exact ones not recruited {100*x[3]/max(1e-9,S["all"][3]):.1f}%' if k!='all' else f' | regions {len(A)}, missing in regions without own k-mers {100*no/M:.1f}%'))
# copies: the best pair of the panel has a syncmer more often than the person (new people)
for t in('cmrg-new','sv-new'):
    for g in('reads missing','right'):
        a=np.zeros(4); n=top=0
        for o in R:
            if o['t']!=t or o['g']!=g: continue
            m=o['low']&o['dec']
            if not m.any(): continue
            M=(o['e']*o['k']-o['N'])[m]; c=np.maximum(0,o['c63'][m]); x=np.minimum(M,o['e']*np.maximum(0,o['k'][m]-c)); a+=[M.sum(),x.sum(),M[c==0].sum(),0]; n+=1; top+=x.sum()>.5*M.sum()
        print(f'{t} {g}: sample-regions with low and deciding syncmers {n}, missing {a[0]:.0f}, on copies that the person\'s own two sequences do not have {100*a[1]/a[0]:.1f}%, on syncmers that they do not have at all {100*a[2]/a[0]:.1f}%, first cause in {top} ({100*top/n:.1f}%)')
