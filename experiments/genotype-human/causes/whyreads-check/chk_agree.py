# Reads that agree on another base, with and without POTEH and CBS (upper limit: also reads of other copies and all the errors at such a position count). From chk_align.py
from chk_common import *
NAME={'chr21_43034066_43189189':'CBS','chr22_15326560_15928214':'POTEH'}
for t in P4:
    D=collections.defaultdict(lambda:np.zeros(6))
    for f in glob.glob(f'{O}/align/{t}/*.pkl'):
        for r,a in pickle.load(open(f,'rb')).items():
            if a['status']!='ok': continue
            L=a['low']; d=L[5]>0; k,N=L[0][d],L[1][d]; e=a['e']; m=(e*k-N).clip(0).sum(); g=a['g']; v=np.array([1,d.sum(),m,min(a['agree'][0],m),min(a['agree'][1],m),(e*k).sum()])
            D[g,'all']+=v; D[g,NAME.get(r,'other regions')]+=v
    for (g,n),v in sorted(D.items()): print(t,g,n,f'sample-regions {v[0]:.0f}, low and deciding syncmers {v[1]:.0f}, missing {v[2]:.0f} | at most on another base: half of the reads agree {100*v[3]/max(v[2],1):.1f}%, a fifth to a half {100*v[4]/max(v[2],1):.1f}%')
