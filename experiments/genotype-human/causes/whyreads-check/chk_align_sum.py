# Summary of chk_align.py. chk_align_sum.py [TEST,...]
from chk_common import *
ts=sys.argv[1].split(',') if len(sys.argv)>1 else P4; rg=np.random.default_rng(5); SETS=('low and deciding','low','other','tandem repeat','not a tandem repeat')
for t in ts:
    R=[(f.split('/')[-1].split('.')[0],r,o) for f in glob.glob(f'{O}/align/{t}/*.pkl') for r,o in pickle.load(open(f,'rb')).items()]; ok=[x for x in R if x[2]['status']=='ok']
    a=np.array([o['orient'] for _,_,o in ok]).sum(0); print(f'== {t}: sample-regions {len(R)}, with alignments {len(ok)} | reads {sum(o["reads"] for _,_,o in ok)}, in both files of recruited reads {sum(o["twice"] for _,_,o in ok)}, same bases as in the direction of the sequencer {a[0]}, turned {a[1]}, not in the BAM of the region {a[2]}')
    for g in('wrong','right'):
        v=[(s,r,o) for s,r,o in ok if o['g']==g]
        if not v: continue
        # reads over the low and deciding syncmers against the expected ones: E = e x copies, placed and spanning reads against the median of the other syncmers of the same sample-region
        tot=np.zeros(10); tr=np.zeros(10); cons=np.zeros(2); ad=np.zeros((3,4)); half=np.zeros(10); mis=0.; mpl=0.
        for s,r,o in v:
            k,N,S,X,F,d,U=o['low']; z=d>0
            if not z.any() or not o['P']: continue
            E=o['e']*k; w=np.array([E,N,S/o['P']*o['e'],X/max(o['PX'],1e-9)*o['e'],F/max(o['PF'],1e-9)*o['e'],np.maximum(0,E-S/o['P']*o['e']),E-N,np.ones(len(k)),U/max(o['PU'],1e-9)*o['e'],np.maximum(0,E-U/max(o['PU'],1e-9)*o['e'])]); tot+=w[:,z].sum(1); tr+=w[:,z&o['tr']].sum(1); hf=z&(S<.5*o['P']*k); half+=w[:,hf].sum(1); cons+=o['agree']
        ot=np.zeros(5)
        for s,r,o in v:
            if o['P']: k,N,S,X,F,d,U=o['oth']; ot+=np.array([k*o['e'],N,S/o['P']*o['e'],X/max(o['PX'],1e-9)*o['e'],F/max(o['PF'],1e-9)*o['e']])
        for s,r,o in v: ad+=np.array([list(map(float,x)) for x in o['adapter']])
        if tot[0]: print(f'{t} {g} ({len(v)}): low and deciding syncmers {int(tot[7])}, expected {tot[0]:.0f}, counted by SYNG {tot[1]/tot[0]:.3f}, placed {tot[2]/tot[0]:.3f}, placed with the clipped ends {tot[8]/tot[0]:.3f}, exact {tot[3]/tot[0]:.3f}, spanning DNA fragments {tot[4]/tot[0]:.3f} | share of the missing reads that no recruited read covers {100*tot[5]/tot[6]:.1f}%, with the clipped ends {100*tot[9]/tot[6]:.1f}% (each syncmer at most the expected) | tandem repeats: placed {tr[2]/tr[0]:.3f} of {tr[0]:.0f}, no recruited read {100*tr[5]/max(1,tr[6]):.1f}% | under half placed: {int(half[7])} syncmers, placed {half[2]/max(1,half[0]):.3f}, fragments {half[4]/max(1,half[0]):.3f} | other syncmers placed {ot[2]/ot[0]:.3f}, fragments {ot[4]/ot[0]:.3f} | on another base: half of the reads {100*cons[0]/tot[6]:.1f}%, a fifth to a half {100*cons[1]/tot[6]:.1f}% of the missing reads at most')
        H=sum(o['sub'] for _,_,o in v); Q=sum(o['qual'] for _,_,o in v); I=np.sum([o['ins'] for _,_,o in v],0); D_=np.sum([o['dele'] for _,_,o in v],0)
        for u,nme in enumerate(SETS):
            c,m=H[u,0],H[u,1]; q,w=Q[u]; hi=slice(26,63); lo=slice(0,13); print(f'   {nme}: aligned bases {c.sum()}, substitutions per 1,000 {1000*m.sum()/max(1,c.sum()):.2f}, first half {1000*m[0].sum()/max(1,c[0].sum()):.2f}, second {1000*m[1].sum()/max(1,c[1].sum()):.2f}, forward {1000*m[:,0].sum()/max(1,c[:,0].sum()):.2f}, reverse {1000*m[:,1].sum()/max(1,c[:,1].sum()):.2f} | insertions {1000*I[u]/max(1,c.sum()):.3f}, deletions {1000*D_[u]/max(1,c.sum()):.3f} | quality up to 12 {100*q[lo].sum()/max(1,q[:63].sum()):.2f}% of the bases, substitutions per 1,000 at quality over 25 {1000*w[hi].sum()/max(1,q[hi].sum()):.2f}')
        # people with more substitutions over the low and deciding syncmers
        pp=collections.defaultdict(lambda:np.zeros((2,2)))
        for s,r,o in v: pp[s]+=np.array([[o['sub'][u,1].sum(),o['sub'][u,0].sum()] for u in(0,2)])
        z=[(x[0,0]/x[0,1]>x[1,0]/x[1,1]) for x in pp.values() if x[0,1]>0]; print(f'   people with more substitutions over low and deciding than over other syncmers {sum(z)} of {len(z)}')
        for u,nme in enumerate(SETS[:3]): print(f'   adapter, {nme}: reads whose length covers a syncmer {ad[u,0]:.0f}, with 12 bases of adapter {100*ad[u,1]/max(1,ad[u,0]):.2f}%, syncmers that these reads miss because the DNA fragment ends {ad[u,2]:.0f}'+(f' = {100*ad[u,2]/tot[6]:.1f}% of the missing reads' if u==0 and tot[6] else ''))
        # strand: places with errors in at least a fourth of the reads
        M=np.concatenate([o['strand'] for _,_,o in v]); n=M[:,:2]; er=n-M[:,2:4]; z=er.sum(1)>=.25*n.sum(1)
        for nme,y in(('low and deciding',z&(M[:,5]>0)),('low',z&(M[:,4]>0)),('other',z&(M[:,4]==0))):
            a,b=n[y],er[y]
            if not len(a): continue
            d=np.abs(b[:,0]/a[:,0]-b[:,1]/a[:,1])>=.5; x=rg.hypergeometric(a[:,0].astype(int),a[:,1].astype(int),b.sum(1).astype(int)); c=np.abs(x/a[:,0]-(b.sum(1)-x)/a[:,1])>=.5; print(f'   strand, {nme} syncmers with errors in at least a fourth of the reads {len(a)}: the strands differ by half or more at {100*d.mean():.1f}%, with random strands {100*c.mean():.1f}% | exact reads of all reads, forward {1-b[:,0].sum()/a[:,0].sum():.3f}, reverse {1-b[:,1].sum()/a[:,1].sum():.3f}')
        gp=M[:,6]>=10; gm=M[:,6]<=-10; y=M[:,5]>0
        if (y&(gp|gm)).any(): f=lambda c,q:M[c,2+q].sum()/max(1,n[c,q].sum()); print(f'   exact reads over low and deciding syncmers with 10 more G than C or the reverse: reads of the G-rich strand {(M[y&gp,2].sum()+M[y&gm,3].sum())/(n[y&gp,0].sum()+n[y&gm,1].sum()):.3f}, of the C-rich strand {(M[y&gp,3].sum()+M[y&gm,2].sum())/(n[y&gp,1].sum()+n[y&gm,0].sum()):.3f}')
    x=np.array([o['adapter_all'] for _,_,o in ok]).sum(0); print(f'   all recruited reads with 12 bases of adapter {100*x[0]/x[1]:.2f}%')
