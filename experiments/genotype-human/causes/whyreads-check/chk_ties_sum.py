# Pairs with the same best score: how many, how many of them are right, and right calls when the pair is drawn at random among them instead of the order of impg. Needs chk_score.py, chk_graph.py and chk_qv.py. chk_ties_sum.py
from chk_common import *; from chk_qv import pairqv,TIED
QV={}
def q(t,r):
    k=(T[t][0],T[t][5],r)
    if k not in QV: QV[k]=pickle.load(open(f'{O}/qv/{k[0]}.{k[1]}.{r}.pkl','rb'))
    return QV[k]
TOT=collections.defaultdict(lambda:np.zeros(8))
for t in P4:
    for suf in('','.graph'):
        D=collections.defaultdict(list)
        for o in pickle.load(open(f'{O}/score/{t}{suf}.pkl','rb')):
            if o['status']!='ok': continue
            for w,(n,v) in o.get('tie',{}).items():
                if w not in TIED: continue
                v=[h for h in v[:40] if None not in h]
                if not v: continue
                g=[min(pairqv(q(t,o['r']),h,o['own']))>33 for h in v]; h=o['first'].get(w); f=h is not None and None not in h and min(pairqv(q(t,o['r']),h,o['own']))>33; D[o['g'],w].append((n,np.mean(g),f))
        for (g,w),v in sorted(D.items()):
            a=np.array(v,float); z=np.array([len(a),np.median(a[:,0]),(a[:,0]>1).sum(),a[:,2].sum(),a[:,1].sum(),(a[:,1]==1).sum(),((a[:,1]>0)&(a[:,1]<1)).sum(),(a[:,1]==0).sum()]); TOT[g,w]+=z; TOT[g,w][1]=0
            print(f'{t} | {g} | {w}: {len(a)} sample-regions, tied pairs median {z[1]:.0f} mean {a[:,0].mean():.0f}, more than one in {z[2]:.0f} | right with the order of impg {z[3]:.0f}, with a tied pair at random {z[4]:.0f} | all tied pairs right {z[5]:.0f}, some {z[6]:.0f}, none {z[7]:.0f}')
print('== all four tests')
for (g,w),z in sorted(TOT.items()): print(f'{g} | {w}: {z[0]:.0f} sample-regions, more than one tied pair in {z[2]:.0f} | right with the order of impg {z[3]:.0f}, with a tied pair at random {z[4]:.0f} | all tied pairs right {z[5]:.0f}, some {z[6]:.0f}, none {z[7]:.0f}')
