# Tables of chk_score.py, chk_graph.py and chk_mask_all.py: calls with both haplotypes over QV 33 on every set of counts. chk_score_sum.py [score|graph|every]
from chk_common import *; from chk_qv import pairqv
Q=pickle.load(open(O+'/others.pkl','rb')); how=sys.argv[1]; QV={}
def q(t,r):
    k=(T[t][0],T[t][5],r)
    if k not in QV: f=f'{O}/qv/{k[0]}.{k[1]}.{r}.pkl'; QV[k]=pickle.load(open(f,'rb')) if os.path.exists(f) else {}
    return QV[k]
def good(o,w): h=o['first'].get(w); return h is not None and None not in h and min(pairqv(q(o['t'],o['r']),h,o['own']))>33
tot=collections.Counter()
for t in P4:
    f=f"{O}/score/{t}{'' if how=='score' else '.'+how}.pkl"
    if not os.path.exists(f): continue
    R=[o for o in pickle.load(open(f,'rb')) if o['status']=='ok']
    for g in sorted({o['g'] for o in R}):
        v=[o for o in R if o['g']==g]; ways=[w for w in ('exact','fill','other','errors','absent','explained','explained, no weight','mask impgd','random impgd','mask impgw','random impgw','mask cosigt','random cosigt','aligned exact','aligned 9','aligned all','graph exact','graph 9','graph all','graph stored','cosigt exact','cosigt 9','cosigt all','read set') if any(w in o['first'] for o in v)]; line=[]
        for w in ways: z=[o for o in v if w in o['first']]; n=sum(good(o,w) for o in z); line.append(f'{w} {n}'+(f' of {len(z)}' if len(z)<len(v) else '')); tot[g,w]+=n; tot[g,w,'n']+=len(z)
        fg=lambda p:sum((Q.get((t,p,o['s'],o['r'])) or (0,))[0]==2 for o in v); print(f'{t} | {g} | {len(v)} | both haplotypes over QV 33: '+', '.join(line)+f' | benchmark: FastGA {fg("FastGA")}, wfmash {fg("wfmash")}, COSIGT {fg("COSIGT")}, Locityper {fg("Locityper")}')
        if how=='score':
            d=[[o['decoy'][i][1] for o in v if 'decoy' in o] for i in range(6)]; n=[np.mean([o['decoy'][i][2] for o in v if 'decoy' in o]) for i in range(6)]; m=len(d[0]); print(f'    the filled pair is first: true pair {sum(o["fill_ref"] for o in v if "fill_ref" in o)} of {len(v)} with {np.mean([o["fill_n"][0] for o in v if "fill_n" in o]):.0f} reads added on average | wrong pairs of the panel drawn at random {np.mean([sum(x) for x in d[:5]]):.0f} ({", ".join(str(sum(x)) for x in d[:5])}) of {m} with {np.mean(n[:5]):.0f} reads | best scored pair of two other sequences {sum(d[5])} with {n[5]:.0f} reads'); tot[g,'fill first']+=sum(o["fill_ref"] for o in v if "fill_ref" in o); tot[g,'decoy first']+=np.mean([sum(x) for x in d[:5]]); tot[g,'close decoy first']+=sum(d[5]); tot[g,'N']+=m
            # does a wrong pair need fewer or more reads than the true one?
            a=np.array([[o['fill_n'][0],*(x[2] for x in o['decoy'])] for o in v if 'decoy' in o]); print(f'    reads to add, median: true pair {np.median(a[:,0]):.0f}, random wrong pairs {np.median(a[:,1:6]):.0f}, best scored other pair {np.median(a[:,6]):.0f} | the true pair needs fewer than a random wrong pair in {100*np.mean(a[:,:1]<a[:,1:6]):.1f}%, fewer than the best scored other pair in {100*np.mean(a[:,0]<a[:,6]):.1f}%')
            for gr in('impgd','impgw','cosigt'):
                b=np.array([o['masked'][gr] for o in v if gr in o.get('masked',{})]).reshape(-1,8); s=b.sum(0); z=[o['msize'][gr] for o in v if gr in o.get('msize',{})]
                if len(b): print(f'    mask of {gr}: {len(b)} sample-regions, low and deciding syncmers {s[0]:.0f}, on masked nodes {100*s[1]/max(1,s[0]):.1f}% (bases {100*s[2]/max(1,s[0]):.1f}%), other deciding syncmers {s[3]:.0f}, on masked nodes {100*s[4]/max(1,s[3]):.1f}% (bases {100*s[5]/max(1,s[3]):.1f}%), deciding syncmers that stay: counted/expected {s[6]/max(1e-9,s[7]):.2f} | mask over all syncmers of the panel {100*sum(x[1] for x in z)/max(1,sum(x[0] for x in z)):.1f}%')
        if how in('score','every'):
            for w,p in(('mask impgd','FastGA'),('mask impgw','wfmash'),('mask cosigt','COSIGT'),('explained','Locityper')):
                z=[o for o in v if w in o['first']]
                if z: b=[(Q.get((t,p,o['s'],o['r'])) or (0,))[0]==2 for o in z]; a=[good(o,w) for o in z]; print(f'    {w}: {len(z)} sample-regions, SYNG scored so right {sum(a)}, {p} right {sum(b)}, both {sum(x and y for x,y in zip(a,b))}')
        if how=='graph': z=[o for o in v if o['first'].get('graph stored')]; same=sum(sorted(o['first']['graph stored'])==sorted(x.split('(')[0] for x in Q[t,'FastGA',o['s'],o['r']][1]) for o in z if (t,'FastGA',o['s'],o['r']) in Q); print(f'    pair with the stored node counts equal to the pair of FastGA in the benchmark {same} of {len(z)}, exact reads give the same pair as all reads {sum(o["first"].get("graph exact")==o["first"].get("graph all") for o in z)}, benchmark right on these {sum((Q.get((t,"FastGA",o["s"],o["r"])) or (0,))[0]==2 for o in z)}, exact reads right {sum(good(o,"graph exact") for o in z)}, all reads right {sum(good(o,"graph all") for o in z)}, stored {sum(good(o,"graph stored") for o in z)}'); tot[g,'bench']+=sum((Q.get((t,"FastGA",o["s"],o["r"])) or (0,))[0]==2 for o in z)
print({' '.join(map(str,k)):round(v) for k,v in tot.items()})
