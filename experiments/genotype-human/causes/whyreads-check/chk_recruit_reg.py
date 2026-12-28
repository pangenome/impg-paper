# Wrong calls that become right with the counts of the whole read set (chk_recruit.py) and with the fill to the expected reads (chk_score.py), in CBS, POTEH and the other regions. chk_recruit_reg.py
from chk_common import *; from chk_qv import pairqv
NAME={'chr21_43034066_43189189':'CBS','chr22_15326560_15928214':'POTEH'}; QV={}; TOT=collections.Counter()
def q(t,r):
    k=(T[t][0],T[t][5],r)
    if k not in QV: QV[k]=pickle.load(open(f'{O}/qv/{k[0]}.{k[1]}.{r}.pkl','rb'))
    return QV[k]
def good(o,w): h=o['first'].get(w); return h is not None and None not in h and min(pairqv(q(o['t'],o['r']),h,o['own']))>33
for t in P4:
    A=collections.defaultdict(collections.Counter)
    for suf,w in(('.readset','exact'),('.readset','read set'),('','fill')):
        for o in pickle.load(open(f'{O}/score/{t}{suf}.pkl','rb')):
            if o['g']!='reads missing' : continue
            k=NAME.get(o['r'],'other regions'); A[k][w,'n']+=1; A[k][w]+=o['status']=='ok' and good(o,w)
            if suf and w=='read set' and 'add' in o: A[k]['low']+=o['add'][1]; A[k]['still']+=o['add'][2]
    for k,a in A.items(): print(f'{t} | {k}: {a["exact","n"]} sample-regions, right with the counts of SYNG {a["exact"]}, with the counts of the whole read set {a["read set"]}, with the fill to the expected reads {a["fill"]} | low syncmers {a["low"]}, still under half with the counts of the whole read set {a["still"]} ({100*a["still"]/max(1,a["low"]):.1f}%)')
