# How many of the k-mers that only the region has does the BAM of Locityper hold, against the recruited reads of impg and the whole read set (test cmrg-hprc)? chk_locbam_sum.py
from chk_common import *
KS=((21,0,7),(63,18,19)); A=collections.defaultdict(lambda:np.zeros((2,3)))
for s in sorted(f[:-4] for f in os.listdir(O+'/base/cmrg-hprc')):
    I=pickle.load(open(f'{O}/scan/{s}.pkl','rb')); n=sum(len(v['q']) for v in I.values()); g=lambda f,c:np.fromfile(f'{O}/scan/{s}.{f}',np.int32).reshape(n,19,c); H_,W,B,R,C=g('asm.hprc',1)[:,:,0],g('whole',5),g('locbam',5),g('recruited',1)[:,:,0],g('copies',1)[:,:,0]; own=(H_>0)&(H_==C)&(W[:,:,0]>=0)&(B[:,:,0]>=0); w,b=W.sum(2),B.sum(2)
    for (t,r),v in I.items():
        if t!='cmrg-hprc': continue
        z=slice(v['first'],v['first']+len(v['q'])); k='reads missing' if v['bad'] and v['cls'] else 'other cause' if v['bad'] else 'right'; CB=' only CBS' if r=='chr21_43034066_43189189' else ' other regions'
        for nm,m in(('low and deciding',v['low']&v['dec']),('low',v['low']),('other syncmers',~v['low'])):
            for i,(K,a,e) in enumerate(KS):
                q=own[z][:,a:e]&m[:,None]
                for x in('',CB): A[k,nm+x][i]+=[w[z][:,a:e][q].sum(),R[z][:,a:e][q].sum(),b[z][:,a:e][q].sum()]
for (k,nm),v in sorted(A.items()): print(f'cmrg-hprc {k} | {nm}: '+' | '.join(f'own k-mers of {K} bases in the whole read set {x[0]:.0f}, recruited {100*x[1]/max(1,x[0]):.1f}%, in the BAM of Locityper {100*x[2]/max(1,x[0]):.1f}%, of the not recruited ones {100*max(0,x[2]-x[1])/max(1,x[0]-x[1]):.1f}%' for (K,_,_),x in zip(KS,v)))
